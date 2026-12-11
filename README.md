# 8cube isoform analysis

A Snakemake workflow for single-nucleus isoform analysis of the IGVF **8-cube** mouse dataset. It combines Oxford Nanopore long reads and Illumina short reads from the same Parse Biosciences (SPLiT-seq) libraries to build an isoform-level transcriptome on a C57BL/6 telomere-to-telomere (T2T) genome, then quantifies those isoforms in each cell.

## Background and data

The 8-cube dataset profiles eight tissues from each of the eight Collaborative Cross founder strains with single-nucleus RNA-seq, as part of the [IGVF consortium](https://igvf.org/):

> Rebboah E, Weber R, *et al.* Systematic cell-type resolved transcriptomes of 8 tissues in 8 lab and wild-derived mouse strains capture global and local expression variation. *Cell Genomics* 6(4) (2026). <https://doi.org/10.1016/j.xgen.2025.101108>

- **Short reads (Illumina):** public on the [IGVF Data Portal](https://data.igvf.org/). The paper's Table S2 links the raw FASTQ measurement set for every experiment and subpool. For example, experiment `igvf_010` (kidney, gastrocnemius) subpool 2 is [IGVFDS4866EOBI](https://data.igvf.org/measurement-sets/IGVFDS4866EOBI/).
- **Long reads (Nanopore):** not yet published. A subset was used in the lr-kallisto paper:

  > Loving RK, Sullivan DK, Reese F, Rebboah E, *et al.* Long-read sequencing transcriptome quantification with lr-kallisto. *PLoS Computational Biology* (2025). <https://doi.org/10.1371/journal.pcbi.1013692>

The barcode extraction steps follow the lr-kallisto example notebook in [pachterlab/LSRRSRLFKOTWMWMP_2024](https://github.com/pachterlab/LSRRSRLFKOTWMWMP_2024).

## What the workflow does

1. **Reference:** downloads the C57BL/6 T2T genome ([GCA_056825265.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_056825265.1/), chr1–19, X, Y, MT) and lifts the GENCODE vM39 (GRCm39) annotation onto it with Liftoff. Liftoff leaves the reading frame (phase) of coding features blank, so a small script recomputes it from the CDS coordinates.
2. **Nanopore barcode extraction:** builds a splitcode config from the [seqspec](https://github.com/pachterlab/seqspec) in `workflow/configs/` and extracts barcodes, UMI and cDNA from both read orientations, with the cDNA in the same orientation as the mRNA. Barcodes are corrected against the Parse onlists. Two read sets come out of this step:
   - **all reads**, with the oligo-dT and random-hexamer round-1 barcodes of the same well merged, used for quantification;
   - **oligo-dT-primed reads only**, used to build the transcriptome. Random-hexamer priming starts anywhere in the RNA, so those reads don't mark real transcript ends.

   Each nanopore FASTQ is processed separately; sublibraries are never merged.
3. **Short-read splice junctions:** aligns the Illumina R1 (cDNA) reads with STAR to collect splice junctions.
4. **Transcriptome:** aligns the oligo-dT nanopore cDNA to the genome and builds isoforms with FLAIR 3, using the STAR junctions and the lifted-over annotation.
5. **Isoform QC and filtering:** [SQANTI3](https://github.com/ConesaLab/SQANTI3) classifies each FLAIR isoform against the annotation (full or incomplete match, novel combination of known splice sites, novel splice sites, intronic, intergenic, ...) and checks it for short-read junction support, internal priming and reverse-transcription artifacts. Its rules filter removes likely artifacts, and its rescue step adds back reference transcripts for genes whose isoforms were all filtered out, so their reads still have a target during quantification.
6. **Quantification:** builds a k=63 kallisto index from the filtered, rescued isoforms and pseudoaligns each sample's reads with lr-kallisto (`kb count --long`). Barcodes with fewer than 100 UMIs (configurable) are dropped, and the rest are quantified per transcript (`kallisto quant-tcc`), giving a cell × isoform count matrix. The same steps also run with a development version of lr-kallisto (the `lr-kallisto_update` branch of kallisto, built from source at the commit set in `LR_KALLISTO_COMMIT`), so the two versions can be compared.
7. **Short-read isoform quantification:** following [Booeshaghi *et al.*, *Nature* (2021)](https://doi.org/10.1038/s41586-021-03969-3), the short reads of the NextSeq library made from the same nuclei as the nanopore library (`010_13A`, set in `NEXT_LIBS`) are pseudoaligned to the same isoform transcriptome (`kb count -x SPLIT-SEQ --tcc`), so the long- and short-read matrices can be joined on cell barcode. The NovaSeq sublibraries (other nuclei from the same mice and wells, with many more reads) are quantified the same way, one matrix per sublibrary from all of its runs and lanes. Short reads are usually compatible with several isoforms, so isoform counts come only from equivalence classes that contain a single isoform; reads compatible with several isoforms aren't assigned. For the NovaSeq sublibraries, the nuclei the lab annotated are then kept (matched on sublibrary and cell barcode), with the lab's cell annotations, and joined into one cell × isoform file per tissue.
8. **Short-read gene counts:** for clustering and cell QC, the same NextSeq reads are also counted per gene against the lifted-over GENCODE annotation, including unspliced (intronic) reads, which make up much of the RNA in nuclei (`kb count --workflow=nac --sum=total`, the settings of the lab's 8-cube gene matrices).
9. **Strain counts for multiplexed wells:** each round-1 well in columns 9–12 holds nuclei from two mice of different strains. The same NextSeq reads are pseudoaligned against [klue](https://github.com/pachterlab/klue) indexes of k-mers that differ between the two strains of a pair (one index per strain pair, built by the lab). This gives, per cell barcode, the number of UMIs specific to each strain. The output is counts only: strains aren't assigned to cells. Use the matrix for the pair that is in the cell's well.
10. **Short-read cell calling and annotation:** from the gene counts of step 8, cells are called per library:
    - Cells need enough UMIs and genes, a low mitochondrial fraction and a low [Scrublet](https://github.com/swolock/scrublet) doublet score.
    - Nuclei in multiplexed wells get a strain from the step-9 counts, using a two-component Gaussian mixture per strain pair, as in the lab's 8-cube pipeline.
    - Cell types are transferred from the lab's annotated 8-cube nuclei of the same plate: a [CellTypist](https://github.com/Teichlab/celltypist) model per tissue, with both datasets normalized with [scclr](https://github.com/cleartools/scclr)'s PFlog.
    - Ambient RNA is removed with [CellSweep](https://github.com/pachterlab/cellsweep), using near-empty barcodes from the same tissue's wells, and cells that were mostly ambient RNA are dropped.
    - Labels are then transferred again on the cleaned counts.

    The output is one h5ad per tissue with the cleaned counts, the original counts, and the labels before and after cleaning. The QC plots and tables used to choose the thresholds are saved next to them. All thresholds are constants at the top of the Snakefile.

All cell barcodes in the workflow's outputs are the round-3, round-2 and round-1 barcodes concatenated (BC3 BC2 BC1, 8 bp each). The last 8 bases identify the round-1 well, and therefore the mouse(s), tissue and strain(s): `workflow/configs/plate_metadata.tsv` gives, for each round-1 barcode, its well, tissue (`Tissue 1` for the single-mouse wells in columns 1–8, `Tissue 2` for the multiplexed wells in columns 9–12, so the table applies to any 8-cube plate), genotype (the strain pair, e.g. `B6J_NODJ`, for multiplexed wells), sex and replicate.

## Repository layout

```
8cube_isoform/
├── environment.yaml          # environment for running Snakemake itself
├── workflow/
│   ├── Snakefile
│   ├── envs/                 # one conda environment per tool, used per rule
│   ├── scripts/              # helper scripts (CDS phase fix, barcode UMI filter, short-read annotation)
│   └── configs/
│       ├── nanopore-seqspec.yaml   # read structure of the nanopore libraries
│       ├── config-correct.txt      # splitcode barcode correction
│       ├── config-mergeRT.txt      # splitcode oligo-dT/random-hexamer merge
│       ├── config-RT-polyT.txt     # splitcode selection of oligo-dT-primed reads
│       ├── plate_metadata.tsv      # round-1 barcode -> well, tissue, genotype, sex, replicate
│       └── onlists/                # Parse barcode onlists, plus the per-round onlist and
│                                   #   hexamer-to-oligo-dT replacement used by kb for short reads
├── resources/                # created by the workflow: genome, annotation, gene-level kallisto
│                             #   index (kallisto_nac/), gene ID -> name
│                             #   table (genome/gene_names.tsv), STAR index, SQANTI3 QC of the annotation
├── results/                  # created by the workflow
│   ├── splitcode/<sample>/   # corrected cDNA, UMI and barcode FASTQs (all reads and polyT)
│   ├── star/                 # SJ.out.tab and STAR logs
│   ├── flair/                # aligned BAM and flair.isoforms.{gtf,bed,fa}
│   ├── sqanti3/              # isoform classification, QC/filter reports, filtered
│   │                         #   and rescued GTFs
│   ├── kallisto/             # long reads: index and, per sample, count matrices:
│   │                         #   counts_unfiltered/  all barcodes (equivalence classes)
│   │                         #   counts_filtered/    barcodes above the UMI cutoff
│   │                         #   quant/              cell x isoform matrix (matrix.abundance.mtx)
│   ├── lr_kallisto/          # long reads, development lr-kallisto: same layout as kallisto/
│   ├── kallisto_short/       # short reads: k=31 index and, per NextSeq library or NovaSeq
│   │                         #   sublibrary (<lib>/):
│   │                         #   counts_unfiltered_modified/  all barcodes (equivalence classes)
│   │                         #   isoforms/  barcode x isoform matrix from single-isoform
│   │                         #              equivalence classes (all barcodes, no UMI cutoff)
│   ├── kallisto_genes/<lib>/ # short reads: barcode x gene counts (all barcodes), spliced +
│   │                         #   unspliced: counts_unfiltered_modified/cells_x_genes.total.mtx
│   ├── strain_counts/        # per NextSeq library and strain pair (<lib>/<pair>/): barcode x
│   │                         #   strain UMI counts (counts_unfiltered_modified/cells_x_genes.*)
│   ├── short_read_annotation/<lib>/  # <tissue>.h5ad: called cells, cleaned counts, strain and
│   │                                 #   cell-type labels; qc/: knee, Scrublet, QC violin,
│   │                                 #   contamination, alluvial and label-confidence plots,
│   │                                 #   label proportions
│   └── isoform_annotated/    # {kidney,gastrocnemius}.h5ad: the lab's annotated NovaSeq nuclei
│                             #   x isoform UMI counts (single-isoform classes), all sublibraries;
│                             #   obs = the lab's cell annotations, var = gene and SQANTI3 class
├── logs/                     # one log per rule
└── test/                     # small test dataset and launcher (not tracked)
```

## Running the workflow

### Setup

Create the Snakemake environment once. Each rule's tools are installed automatically from `workflow/envs/`.

```bash
conda config --set channel_priority strict   # recommended by bioconda and Snakemake
conda env create -f environment.yaml
conda activate 8cube-isoform
```

Strict channel priority makes conda take each package from the first channel that has it (conda-forge, then bioconda), instead of mixing builds from both, which can produce environments that fail or solve differently on another machine. It changes your global conda configuration (`~/.condarc`).

### Inputs

The input location is set at the top of `workflow/Snakefile` (`RUN_DIR`), or at run time with `--config run_dir=...`. The workflow expects one 8-cube experiment directory laid out as on the lab server:

```
<run_dir>/
├── nanopore/*.fastq.gz                 # one sample per file
├── nova*/Sublibrary_<n>_S<m>_L<lane>_R{1,2}_001.fastq.gz
│                                       # Illumina NovaSeq reads: R1 of lane 1 for junctions,
│                                       #   all lanes for isoform quantification
└── nextseq/<lib>_R{1,2}.fastq.gz       # Illumina reads of the nanopore library's nuclei, quantified
                                        #   per cell (only the libraries in NEXT_LIBS are used)
```

Only lane 1 of the NovaSeq reads is used for junctions, to keep the STAR runtime manageable.

### Run

Run from the repository root; Snakemake finds `workflow/Snakefile` on its own, and loads its default settings (conda environments, cores, memory limit) from `workflow/profiles/default/config.yaml`.

```bash
snakemake
```

Useful options:
- `-n` shows the planned jobs without running anything.
- `--cores N` and `--resources mem_mb=N` override the profile's CPU and memory limits.
- `--config run_dir=/path/to/igvf_0XX` points the workflow at a different experiment.
- `--config klue_ref_dir=/path/` points to the strain-pair klue indexes (`<pair>.idx`; default the lab's `/home/8cube/parse_pipeline/klue_ref/`).
- `--config lab_ref_dir=/path/` points to the annotated reference nuclei used for cell-type labels (`<Tissue>_annotated.h5ad`; default the lab's `annotated_tissues/`).
- `--config min_umis=N` sets the UMI cutoff for barcodes kept for long-read isoform quantification (default 100).
- `--rerun-incomplete` resumes cleanly after an interruption.

The full run takes a long time (about a day for one experiment; the reference steps alone take several hours the first time).

### Resources

The reference steps are the heaviest: Liftoff uses about 50 GB of RAM on the full GENCODE annotation, and the STAR index about 32 GB. They are built once in `resources/` and reused by later runs, as is SQANTI3's QC of the annotation.

Each memory-heavy rule declares how much it needs (`resources: mem_mb=...` in the Snakefile), and Snakemake only starts jobs while their total stays under the budget in `workflow/profiles/default/config.yaml` (100 GB by default). **Before running on another machine, set that budget to about 80% of its RAM** (or your allocation on a shared server), and lower `cores` if needed. The workflow needs at least 60 GB for Liftoff.

These limits control scheduling only: they stop Snakemake from starting jobs that wouldn't fit, but don't cap a job that uses more than it declared. For a hard cap on a shared server, also run Snakemake under a memory-limited scope, e.g. `systemd-run --user --scope -p MemoryMax=100G snakemake`.
