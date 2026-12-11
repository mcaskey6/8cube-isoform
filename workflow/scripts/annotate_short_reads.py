"""Cell calling, ambient RNA removal and cell-type annotation of one short-read library.

Run by the Snakemake rule `annotate_short_reads`; every path, threshold and plate-specific value
comes from the rule (snakemake.input / params / output). Steps:

1. Cell QC on the barcode x gene counts (`kb count --workflow=nac`): UMI and gene cutoffs,
   Scrublet doublet scores (per tissue), mitochondrial fraction.
2. Strain of each nucleus in multiplexed wells, from the klue strain counts: a 2-component
   Gaussian mixture per strain pair on the fraction of strain-specific UMIs from the first strain.
3. Initial cell-type labels: a CellTypist model trained per tissue on annotated reference nuclei,
   with both datasets PFlog-normalized (scclr).
4. CellSweep removes ambient RNA, using the tissue's near-empty barcodes as the ambient profile;
   cells that were mostly ambient are dropped.
5. Final labels: label transfer again, on the denoised counts.

Writes one h5ad per tissue (X = denoised counts, layers["raw"] = original counts) and the QC
figures and tables used to choose the thresholds.
"""
import os
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import anndata as ad
import cellsweep
import celltypist
import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scclr
import scipy.sparse as sp
from sklearn.mixture import GaussianMixture
from wompywompy.wompwomp import plot_alluvial

EMPTY_LABEL = "Empty Droplet"

# Short cell-type names that fit in the alluvial plot's boxes; other labels are shown as they are
SHORT_LABELS = {
    "proximal tubule epithelial cell": "PT", "loop of Henle thick ascending limb epithelial cell": "TAL",
    "loop of Henle thin ascending limb epithelial cell": "tAL", "loop of Henle thin descending limb epithelial cell": "tDL",
    "distal convoluted tubule epithelial cell": "DCT", "connecting tubule epithelial cell": "CNT",
    "collecting duct principal cell": "PC", "collecting duct alpha-intercalated cell": "IC-A",
    "collecting duct beta-intercalated cell": "IC-B", "endothelial cell": "Endo", "fibroblast": "Fib",
    "interstitial myofibroblast": "MyoFib", "smooth muscle cell": "SMC", "podocyte": "Podo", "macrophage": "Mac",
    "adipocyte": "Adipo", "Ncam1+ epithelial cell": "Ncam1+", "Megf11+ epithelial cell": "Megf11+",
    "low quality": "Low Q", "type IIb myonucleus": "IIb", "type IIa myonucleus": "IIa", "type IIx myonucleus": "IIx",
    "type I myonucleus": "I", "myotendinous junction myonucleus": "MTJ", "neuromuscular junction myonucleus": "NMJ",
    "fibro/adipogenic progenitor cell": "FAP", "skeletal muscle satellite cell": "SatC", "tendon cell": "Tendon",
    "myelinating Schwann cell": "mSchw", "non-myelinating Schwann cell": "nmSchw", "lymphatic endothelial cell": "LEC",
}

# Columns of the saved h5ad files
KEEP_OBS = ["well", "tissue", "genotype", "strain", "sex", "replicate", "n_genes", "n_counts", "percent_mito",
            "doublet_score", "initial_label", "initial_prob", "cellsweep_label", "contamination_fraction",
            "final_label", "final_prob"]


# ---------- Loading and cell QC ----------

def load_counts(path: Path, plate: pd.DataFrame, tissues: dict) -> ad.AnnData:
    """Barcode x gene counts with each barcode's round-1 well metadata (last 8 bases of the barcode).
    Tissues are renamed from the plate's generic names ("Tissue 1") to `tissues` values, lower-cased."""
    adata = sc.read_h5ad(path)
    adata.layers.clear()  # X holds the total (mature + nascent + ambiguous) counts
    meta = plate.reindex(adata.obs_names.str[-8:])
    meta.index = adata.obs_names
    meta["tissue"] = meta["tissue"].map({k: v.lower() for k, v in tissues.items()})
    adata.obs = meta
    adata.obs["n_counts"] = np.asarray(adata.X.sum(axis=1)).ravel()
    adata.obs["n_genes"] = np.asarray((adata.X > 0).sum(axis=1)).ravel()
    mito = adata.var_names.str.startswith("mt-")
    with np.errstate(divide="ignore", invalid="ignore"):
        adata.obs["percent_mito"] = np.asarray(adata[:, mito].X.sum(axis=1)).ravel() / adata.obs["n_counts"]
    return adata


def knee_plot(umis: np.ndarray, cutoff: int, title: str, path: Path):
    """Barcodes ranked by UMI count (log-log), with the UMI cutoff and the number of barcodes above it."""
    ranked = np.sort(umis[umis > 0])[::-1]
    n_cells = int((ranked >= cutoff).sum())
    fig, ax = plt.subplots(figsize=(6, 5))
    ax.loglog(ranked, np.arange(1, len(ranked) + 1), linewidth=3, color="g")
    ax.axvline(cutoff, color="k", linewidth=1.5)
    ax.axhline(n_cells, color="k", linewidth=1.5)
    ax.set_xlabel("UMI counts")
    ax.set_ylabel("Barcodes (ranked)")
    ax.set_title(f"{title}: {n_cells:,} barcodes with >= {cutoff} UMIs")
    ax.grid(True, which="both", alpha=0.3)
    save(fig, path)


def save(fig, path: Path):
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


# ---------- Strains of multiplexed wells ----------

def assign_strains(adata: ad.AnnData, strain_dirs: list, pairs: list) -> pd.DataFrame:
    """Strain of each cell in a multiplexed well (genotype = a strain pair "A_B").

    For each pair, the fraction of strain-specific UMIs from the first strain, A / (A + B), is
    bimodal; a 2-component Gaussian mixture splits it, and the component with the higher mean is A.
    Cells with no strain-specific UMIs are "tie". Cells in single-mouse wells keep their genotype.
    Returns per-cell counts of each strain of the cell's pair, and the strain."""
    out = pd.DataFrame({"strain": adata.obs["genotype"].astype(str)}, index=adata.obs_names)
    for strain_dir, pair in zip(strain_dirs, pairs):
        cells = adata.obs_names[adata.obs["genotype"] == pair]
        if len(cells) == 0:
            continue
        first, second = pair.split("_")
        counts = sc.read_h5ad(Path(strain_dir) / "counts_unfiltered_modified" / "adata.h5ad")
        counts = counts[:, [first, second]].to_df().reindex(cells).fillna(0)
        total = counts.sum(axis=1)
        strain = pd.Series("tie", index=cells)
        has_counts = total > 0
        fraction = (counts[first] / total)[has_counts].to_numpy().reshape(-1, 1)
        gmm = GaussianMixture(n_components=2, random_state=42).fit(fraction)
        first_component = np.argmax(gmm.means_.ravel())
        strain[has_counts] = np.where(gmm.predict(fraction) == first_component, first, second)
        out.loc[cells, "strain"] = strain
        print(f"{pair}: {len(cells):,} cells; " + ", ".join(f"{k} {v:,}" for k, v in strain.value_counts().items()))
    return out


# ---------- Label transfer ----------

def load_reference(path: Path, plate: str, label_key: str, max_per_label: int, seed: int = 0):
    """Annotated reference nuclei of one plate, up to max_per_label per label (so abundant types
    don't dominate training), reading only those rows of X from the (large) h5ad.
    Returns the subsample and each label's fraction among all of the plate's nuclei."""
    backed = ad.read_h5ad(path, backed="r")
    obs, var = backed.obs, backed.var.copy()
    backed.file.close()

    rows = np.flatnonzero((obs["plate"] == plate).to_numpy())
    labels = obs[label_key].to_numpy()[rows]
    proportions = pd.Series(labels).value_counts(normalize=True)
    rng = np.random.default_rng(seed)
    keep = np.sort(np.concatenate([
        rng.choice(rows[labels == lab], min((labels == lab).sum(), max_per_label), replace=False)
        for lab in pd.unique(labels)
    ]))

    # X must be the counts that match obs (e.g. CellBender counts), not a raw layer of another order
    data, indices, indptr = [], [], [0]
    with h5py.File(path, "r") as h:
        g = h["X"]
        full_indptr = g["indptr"][:]
        for r in keep:
            start, end = full_indptr[r], full_indptr[r + 1]
            data.append(g["data"][start:end])
            indices.append(g["indices"][start:end])
            indptr.append(indptr[-1] + end - start)
    X = sp.csr_matrix((np.concatenate(data), np.concatenate(indices), np.array(indptr)),
                      shape=(len(keep), var.shape[0]))
    return ad.AnnData(X=X, obs=obs.iloc[keep].copy(), var=var), proportions


def pflog_features(adata: ad.AnnData, genes: pd.Index, features: pd.Index, alpha=None):
    """PFlog over `genes` (the genes shared with the reference), centered per cell, returned densely
    for `features` only. alpha=None chooses it from the data; the reference gets the query's alpha."""
    a = adata[:, genes].copy()
    if alpha is None:
        scclr.pp.pflog(a, target="auto")
    else:
        scclr.pp.pflog(a, alpha=alpha)
    cols = genes.get_indexer(features)
    X = a.layers["pflog"][:, cols].toarray() - a.obs["pflog_center"].to_numpy()[:, None]
    return X, a.uns["pflog"]["alpha"]


def transfer_labels(query: ad.AnnData, ref: ad.AnnData, label_key: str, threads: int) -> pd.DataFrame:
    """Train CellTypist on `ref` (features = its highly variable genes) and predict `query` (counts in X).
    Returns the predicted label and its probability per query cell."""
    genes = ref.var_names.intersection(query.var_names)
    features = ref.var_names[ref.var["highly_variable"]].intersection(query.var_names)
    X_query, alpha = pflog_features(query, genes, features)
    X_ref, _ = pflog_features(ref, genes, features, alpha=alpha)

    # check_expression=False: CellTypist otherwise requires 10k-normalized log1p input
    model = celltypist.train(X_ref, labels=ref.obs[label_key].astype(str).to_numpy(),
                             genes=features.to_numpy(), check_expression=False, n_jobs=threads)
    # Same steps as celltypist.annotate (which also insists on 10k/log1p input): scale, clip, classify
    X_scaled = model.scaler.transform(X_query)
    X_scaled[X_scaled > 10] = 10
    _, probs, labels = model.predict_labels_and_prob(X_scaled)
    print(f"{ref.n_obs:,} reference nuclei, {len(features):,} features, alpha={alpha:.3g}")
    return pd.DataFrame({"label": labels, "prob": probs.max(axis=1)}, index=query.obs_names)


def compare_proportions(obs: pd.DataFrame, label_col: str, prob_col: str, reference: pd.Series,
                        lib: str, ref_plate: str) -> pd.DataFrame:
    """Fraction of cells per label in this library vs the reference plate, with the median probability."""
    table = pd.DataFrame({lib: obs[label_col].value_counts(normalize=True),
                          f"reference {ref_plate}": reference}).fillna(0)
    table["median prob"] = obs.groupby(label_col, observed=True)[prob_col].median()
    table.index.name = "label"
    return table.sort_values(f"reference {ref_plate}", ascending=False).round(3)


# ---------- Ambient RNA removal ----------

def run_cellsweep(cells: ad.AnnData, empties: ad.AnnData, threads: int, **em_kwargs) -> ad.AnnData:
    """Denoise `cells` (counts in X, labels in obs["initial_label"]) with CellSweep, estimating the
    ambient RNA from `empties`. Returns the cells with X = denoised counts, layers["raw"] = input
    counts, and obs columns cellsweep_label (CellSweep's cell type) and contamination_fraction."""
    combined = ad.AnnData(
        X=sp.vstack([sp.csr_matrix(cells.X), sp.csr_matrix(empties.X)]).tocsr(),
        obs=pd.DataFrame({
            "celltype": np.concatenate([cells.obs["initial_label"].astype(str).to_numpy(),
                                        np.full(empties.n_obs, EMPTY_LABEL)]),
            "is_empty": np.concatenate([np.zeros(cells.n_obs, bool), np.ones(empties.n_obs, bool)]),
        }, index=np.concatenate([cells.obs_names, empties.obs_names])),
        var=pd.DataFrame(index=cells.var_names),
    )
    denoised = cellsweep.denoise_count_matrix(combined, threads=threads, verbose=1, **em_kwargs)

    # z_hat is a 1-based index into uns["celltype_names"]
    names = np.asarray(denoised.uns["celltype_names"])
    denoised.obs["cellsweep_label"] = names[denoised.obs["z_hat"].to_numpy() - 1]
    denoised.obs = cells.obs.join(denoised.obs[["contamination_fraction", "cellsweep_label"]])
    denoised.var = cells.var.copy()
    denoised.uns = {}
    return denoised


def contamination_histogram(obs: pd.DataFrame, cutoff: float, title: str, path: Path):
    kept = (obs["contamination_fraction"] < cutoff).sum()
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.hist(obs["contamination_fraction"], bins=100, color="grey")
    ax.axvline(cutoff, color="k", linewidth=1.5)
    ax.set_xlabel("Contamination fraction (CellSweep)")
    ax.set_ylabel("Cells")
    ax.set_title(f"{title}: {kept:,} of {len(obs):,} cells below {cutoff}")
    save(fig, path)


def plot_relabelling(obs: pd.DataFrame, title: str, path: Path):
    """Alluvial plot of each cell's label at the three stages, flows colored by the initial label."""
    stages = {"initial_label": "Initial", "cellsweep_label": "CellSweep", "final_label": "Final"}
    df = obs[list(stages)].astype(str).replace(SHORT_LABELS).rename(columns=stages)
    fig, ax = plot_alluvial(
        df=df,
        graphing_columns=list(stages.values()),
        sorting_algorithm="tsp",
        optimize_column_order=False,                     # keep Initial -> CellSweep -> Final
        match_colors=True,
        coloring_algorithm="advanced",
        coloring_algorithm_advanced_option="leiden",
        alluvium_column="Initial", color_alluvium=True,  # color flows by the initial label
        alluvial_alpha=0.6, alluvial_edge_width=0,       # no outline around each flow
        include_labels_in_boxes=True, min_text=6, drop_if_min=True, default_text_size=11,
        box_width=0.25, box_line_width=0.5,
        save_height=10, save_width=7,                    # figsize = (save_height, save_width)
    )
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.set_yticks([])
    ax.set_title(f"{title}: cell-type labels before and after CellSweep (n = {len(obs):,})")
    save(fig, path)


def label_confidence(obs: pd.DataFrame, title: str, path: Path, min_cells: int = 30) -> pd.DataFrame:
    """CellTypist probability of each cell's label before and after CellSweep, per cell type: stacked
    bars of the fraction of cells with probability < 0.5, 0.5-0.9 and >= 0.9 (left bar: initial label,
    right bar: final label; each probability belongs to the label the cell had at that stage).
    Cell types with fewer than min_cells cells at either stage are left out. Returns a summary table."""
    stages = {"initial": ("initial_label", "initial_prob"), "final": ("final_label", "final_prob")}
    long = pd.concat([
        pd.DataFrame({"cell type": obs[label].astype(str).to_numpy(), "prob": obs[prob].to_numpy(), "stage": stage})
        for stage, (label, prob) in stages.items()
    ])
    sizes = long.groupby(["cell type", "stage"]).size().unstack(fill_value=0)
    types = sizes.index[(sizes >= min_cells).all(axis=1)]
    types = sizes.loc[types, "initial"].sort_values(ascending=False).index
    long = long[long["cell type"].isin(types)]

    bin_names = ["< 0.5", "0.5 - 0.9", ">= 0.9"]
    bin_colors = ["#c8553d", "#f2c57c", "#2a6f97"]
    long["bin"] = pd.cut(long["prob"], [0, 0.5, 0.9, 1.0001], labels=bin_names, right=False)
    fractions = (long.groupby(["cell type", "stage"], observed=True)["bin"].value_counts(normalize=True)
                 .unstack("bin").reindex(columns=bin_names, fill_value=0))

    fig, ax = plt.subplots(figsize=(max(6, 0.75 * len(types)), 4.5))
    x = np.arange(len(types))
    for k, stage in enumerate(stages):
        f = fractions.xs(stage, level="stage").reindex(types)
        bottom = np.zeros(len(types))
        for name, color in zip(bin_names, bin_colors):
            ax.bar(x + (k - 0.5) * 0.4, f[name], width=0.38, bottom=bottom, color=color,
                   edgecolor="white", linewidth=0.5, label=name if k == 0 else None)
            bottom += f[name].to_numpy()
    ax.set_xticks(x)
    ax.set_xticklabels([SHORT_LABELS.get(t, t) for t in types], rotation=45, ha="right")
    ax.set_ylabel("Fraction of cells")
    ax.set_title(f"{title}: label probability per cell type (left bar: before CellSweep, right: after)")
    ax.legend(title="probability", frameon=False, bbox_to_anchor=(1.01, 1), loc="upper left")
    ax.spines[["top", "right"]].set_visible(False)
    save(fig, path)

    summary = long.groupby(["cell type", "stage"])["prob"].agg(
        cells="size", median="median", below_0_5=lambda p: (p < 0.5).mean()).unstack("stage")
    summary = summary.reindex(types).round(3)
    summary = summary[[(stat, stage) for stat in ["cells", "median", "below_0_5"] for stage in stages]]
    summary.columns = [f"{stat} {stage}" for stat, stage in summary.columns]
    return summary


# ---------- Main ----------

def main(snakemake):
    # Send everything (including CellTypist/CellSweep logging and warnings) to the rule's log
    log = open(snakemake.log[0], "w")
    os.dup2(log.fileno(), sys.stdout.fileno())
    os.dup2(log.fileno(), sys.stderr.fileno())

    inp, par, out = snakemake.input, snakemake.params, snakemake.output
    threads = snakemake.threads
    lib = snakemake.wildcards.lib
    tissues = par.tissues                      # plate tissue name -> reference name
    qc_dir = Path(out.qc)
    qc_dir.mkdir(parents=True, exist_ok=True)

    plate = pd.read_csv(inp.plate, sep="\t", index_col="barcode")
    raw = load_counts(Path(inp.counts) / "counts_unfiltered_modified" / "adata.h5ad", plate, tissues)
    print(f"{lib}: {raw.n_obs:,} barcodes")

    for name in tissues.values():
        tissue = name.lower()
        knee_plot(raw.obs["n_counts"].to_numpy()[raw.obs["tissue"] == tissue], par.min_cell_umis,
                  f"{lib} {tissue}", qc_dir / f"knee_{tissue}.png")

    # Cell calling
    adata = raw[(raw.obs["n_counts"] >= par.min_cell_umis) & (raw.obs["n_genes"] >= par.min_cell_genes)
                & raw.obs["tissue"].notna()].copy()
    print(f">= {par.min_cell_umis} UMIs and >= {par.min_cell_genes} genes: {adata.n_obs:,} cells")
    sc.pp.scrublet(adata, batch_key="tissue")
    fig = sc.pl.scrublet_score_distribution(adata, return_fig=True, show=False)
    save(fig, qc_dir / "scrublet_scores.png")
    adata = adata[adata.obs["percent_mito"] < par.max_mito_fraction].copy()
    print(f"mitochondrial fraction < {par.max_mito_fraction}: {adata.n_obs:,} cells")
    adata = adata[adata.obs["doublet_score"] <= par.max_doublet_score].copy()
    print(f"doublet score <= {par.max_doublet_score}: {adata.n_obs:,} cells")
    sc.pl.violin(adata, ["n_genes", "n_counts", "percent_mito"], groupby="tissue", multi_panel=True, show=False)
    save(plt.gcf(), qc_dir / "qc_violin.png")

    adata.obs = adata.obs.join(assign_strains(adata, inp.strains, par.strain_pairs))

    raw_tissue = raw.obs["tissue"].to_numpy()
    raw_umis = raw.obs["n_counts"].to_numpy()
    for (name, reference_path), h5ad_path in zip(zip(tissues.values(), inp.references), out.h5ads):
        tissue = name.lower()
        print(f"\n---------- {tissue} ----------")
        cells = adata[adata.obs["tissue"] == tissue].copy()
        ref, ref_proportions = load_reference(Path(reference_path), par.ref_plate, par.label_key,
                                              par.max_ref_per_label)

        initial = transfer_labels(cells, ref, par.label_key, threads)
        cells.obs["initial_label"], cells.obs["initial_prob"] = initial["label"], initial["prob"]
        compare_proportions(cells.obs, "initial_label", "initial_prob", ref_proportions, lib, par.ref_plate) \
            .to_csv(qc_dir / f"proportions_initial_{tissue}.tsv", sep="\t")

        # Barcodes with 1 to max_empty_umis - 1 UMIs from the tissue's wells hold only ambient RNA
        empty = (raw_tissue == tissue) & (raw_umis > 0) & (raw_umis < par.max_empty_umis)
        print(f"{cells.n_obs:,} cells, {empty.sum():,} empty barcodes ({int(raw_umis[empty].sum()):,} UMIs)")
        clean = run_cellsweep(cells, raw[empty], threads, max_iter=par.cellsweep_max_iter)
        contamination_histogram(clean.obs, par.max_contamination, f"{lib} {tissue}",
                                qc_dir / f"contamination_{tissue}.png")
        clean = clean[clean.obs["contamination_fraction"] < par.max_contamination].copy()
        print(f"contamination fraction < {par.max_contamination}: {clean.n_obs:,} cells")

        final = transfer_labels(clean, ref, par.label_key, threads)
        clean.obs["final_label"], clean.obs["final_prob"] = final["label"], final["prob"]
        compare_proportions(clean.obs, "final_label", "final_prob", ref_proportions, lib, par.ref_plate) \
            .to_csv(qc_dir / f"proportions_final_{tissue}.tsv", sep="\t")
        print(f"final label = initial label: {(clean.obs['final_label'] == clean.obs['initial_label']).mean():.1%}")
        plot_relabelling(clean.obs, f"{lib} {tissue}", qc_dir / f"alluvial_{tissue}.png")
        label_confidence(clean.obs, f"{lib} {tissue}", qc_dir / f"label_confidence_{tissue}.png") \
            .to_csv(qc_dir / f"label_confidence_{tissue}.tsv", sep="\t")

        clean.obs = clean.obs[KEEP_OBS]
        clean.write_h5ad(h5ad_path)
        del ref, cells, clean


if __name__ == "__main__":
    main(snakemake)  # noqa: F821 (provided by Snakemake's script directive)
