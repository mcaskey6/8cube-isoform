"""Annotated cell x isoform matrices of one NovaSeq sublibrary, one file per tissue.

Called by the annotate_isoforms rule (Snakemake script directive): inputs, params and outputs
come from the rule. The sublibrary's short-read isoform matrix covers every possible barcode,
most of them empty. The lab's annotated nuclei of the same sublibrary (matched on the
BC3+BC2+BC1 barcode) are kept, with the lab's cell annotations as obs, and split by tissue.
"""
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.io
from anndata.io import read_elem
from scipy import stats


def read_isoforms(isoform_dir: Path, t2g: Path, gene_names: Path, classification: Path):
    """Barcode x isoform UMI counts, barcodes and isoform annotations (gene, SQANTI3 category)."""
    counts = scipy.io.mmread(isoform_dir / "matrix.mtx").tocsr().astype(np.float32)
    barcodes = pd.read_csv(isoform_dir / "barcodes.txt", header=None)[0]
    transcripts = pd.read_csv(isoform_dir / "transcripts.txt", header=None)[0]

    genes = pd.read_csv(t2g, sep="\t", header=None, usecols=[0, 1],
                        names=["transcript", "gene_id"]).set_index("transcript")
    # Gene names come from the annotation: SQANTI3 drops them from the isoform GTF
    names = pd.read_csv(gene_names, sep="\t", index_col="gene_id")["gene_name"]
    genes["gene_name"] = genes.gene_id.map(names)
    classes = pd.read_csv(classification, sep="\t", index_col="isoform",
                          usecols=["isoform", "structural_category", "associated_transcript"])
    var = genes.reindex(transcripts).join(classes)
    # Reference transcripts added back by SQANTI3 rescue aren't in the FLAIR classification
    rescued = var.structural_category.isna()
    var.loc[rescued, "structural_category"] = "rescued_reference"
    var.loc[rescued, "associated_transcript"] = var.index[rescued]
    var.index.name = None
    return counts, barcodes, var.fillna("").astype(str)  # novel genes have no name


def lab_cells(path: Path, plate: str, subpool: str) -> pd.DataFrame:
    """The lab's annotations of one subpool, read without loading the (very large) count matrix."""
    with h5py.File(path, "r") as f:
        obs = read_elem(f["obs"])
    return obs[(obs["plate"] == plate) & (obs["subpool"] == subpool)].copy()


def main(snakemake):
    log = open(snakemake.log[0], "w")
    inp, par, out = snakemake.input, snakemake.params, snakemake.output
    lib = snakemake.wildcards.lib
    subpool = lib.replace("Sublibrary_", "Subpool_")

    counts, barcodes, var = read_isoforms(Path(inp.counts) / "isoforms", Path(inp.t2g),
                                          Path(inp.gene_names), Path(inp.classification))
    row = pd.Series(np.arange(len(barcodes)), index=barcodes.values)
    print(f"{lib}: {counts.shape[0]:,} barcodes x {counts.shape[1]:,} isoforms", file=log)

    for reference, output in zip(inp.references, out.h5ads):
        obs = lab_cells(Path(reference), par.ref_plate, subpool)
        found = obs["bc"].isin(row.index)
        obs = obs[found]
        x = counts[row[obs["bc"]].to_numpy()]
        cells = ad.AnnData(X=x, obs=obs, var=var)
        cells.write_h5ad(output, compression="gzip")

        umis = np.asarray(x.sum(axis=1)).ravel()
        rho = stats.spearmanr(umis, obs["total_counts_raw"].to_numpy())[0]
        print(f"{Path(output).name}: {len(obs):,} annotated cells "
              f"({(~found).sum():,} barcodes not in the matrix); median isoform UMIs per cell "
              f"{np.median(umis):.0f}; Spearman with the lab's total_counts_raw {rho:.3f}",
              file=log, flush=True)
    log.close()


if __name__ == "__main__":
    main(snakemake)  # noqa: F821 (provided by Snakemake's script directive)
