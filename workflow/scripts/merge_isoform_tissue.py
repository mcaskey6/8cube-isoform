"""Join one tissue's annotated isoform matrices of all sublibraries into a single h5ad.

Called by the merge_isoform_tissue rule (Snakemake script directive). The files are concatenated
on disk, so the combined matrix is never held in memory at once.
"""
import anndata as ad
from anndata.experimental import concat_on_disk


def main(snakemake):
    with open(snakemake.log[0], "w") as log:
        # Every input has the same isoforms and isoform annotations (var) and, within a tissue,
        # the same obs columns; merge="same" keeps the var columns (dropped by default)
        concat_on_disk(list(snakemake.input), snakemake.output[0], join="inner", merge="same")
        merged = ad.read_h5ad(snakemake.output[0], backed="r")
        print(f"{merged.n_obs:,} cells x {merged.n_vars:,} isoforms", file=log)
        print(merged.obs["subpool"].value_counts(sort=False).to_string(), file=log)
        merged.file.close()


if __name__ == "__main__":
    main(snakemake)  # noqa: F821 (provided by Snakemake's script directive)
