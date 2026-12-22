# Tnc-cKO-P0-cortex-scRNAseq
Code and analysis workflows for single-cell RNA-seq of the P0 mouse dorsal cortex following *Tnc* conditional knockout.

<br>

## Overview
This repository contains the analysis code accompanying the study:

**A Single-Cell Transcriptomic Dataset of the Neonatal Mouse Dorsal Cortex Following Tenascin-C Deletion**

The dataset comprises single-cell RNA-sequencing data from the dorsal cortex of postnatal day 0 (P0) mice, including 3 control (Ctrl) and 3 *Tnc* conditional knockout (KO) samples.

<br>

## Repository Structure
```text
Tnc-cKO-P0-cortex-scRNAseq/
├── Bash/
│   ├── CellRanger/
│   │   ├── Ctrl-1_CellRanger.sh
│   │   ├── Ctrl-2_CellRanger.sh
│   │   ├── Ctrl-3_CellRanger.sh
│   │   ├── KO-1_CellRanger.sh
│   │   ├── KO-2_CellRanger.sh
│   │   └── KO-3_CellRanger.sh
│   └── velocyto/
│       ├── Ctrl-1_velocyto.sh
│       ├── Ctrl-2_velocyto.sh
│       ├── Ctrl-3_velocyto.sh
│       ├── KO-1_velocyto.sh
│       ├── KO-2_velocyto.sh
│       └── KO-3_velocyto.sh
├── R/
│   ├── 01_Integration.R
│   ├── 02_QC.R
│   ├── 03_Annotation.R
│   ├── 04_Pseudobulk_PCA.R
│   ├── 05_Cell_type_FindMarkers.R
│   └── 06_Single_cell_violin.R
├── Python/
│   ├── 01_RNA-velocity.py
│   └── 02_Velocity-QC.py
├── LICENSE
└── README.md
```

<br>

## Analysis workflow

- `Bash/CellRanger/`: run Cell Ranger for each of the six samples. The scripts are configured as SLURM jobs and use a local mouse reference.
- `Bash/velocyto/`: generate spliced and unspliced counts from each Cell Ranger output with velocyto.
- `R/01_Integration.R`: read the six 10x count matrices, perform QC and integration, and save `TNC.qs2`.
- `R/02_QC.R`: generate QC figures from `TNC.qs2`.
- `R/03_Annotation.R`: annotate the integrated object and save the updated `TNC.qs2`.
- `R/04_Pseudobulk_PCA.R`: sum RNA counts by sample and perform PCA on TMM-normalized log CPM values.
- `R/05_Cell_type_FindMarkers.R`: compare KO and Ctrl cells within each cell type using Seurat's Wilcoxon test, and save tables and figures.
- `R/06_Single_cell_violin.R`: plot normalized *Tnc* expression and summarize expression by sample.
- `Python/01_RNA-velocity.py`: combine the six loom files with Seurat-derived metadata and embeddings, and calculate stochastic RNA velocity.
- `Python/02_Velocity-QC.py`: read the velocity object, fit the dynamical model, and generate QC metrics and figures.

The R scripts use the current working directory for paths. For example, when run from the repository root, integration expects 10x matrices in `data/Ctrl1/` through `data/Ctrl3/` and `data/KO1/` through `data/KO3/`; later scripts expect `TNC.qs2` in the root and write figures and tables under `output/standard_pipeline/`. The annotation script updates `TNC.qs2` in place. The cell-type marker script also expects `data/gencode.vM33.primary_assembly.annotation.gtf.gz` (the download URL is recorded in the script).

The Python scripts resolve paths relative to the `Python/` directory. The first script expects loom files at `Python/data/<sample>/<sample>.loom` and three Seurat-derived files in `Python/input/`: `TNC_umap_metadata.csv`, `TNC_harmony_coords.csv`, and `TNC_pca_coords.csv`. It writes `Python/output/velocity.h5ad`, which is the input to the second script; tables and figures are written under `Python/output/`. These inputs and generated outputs are not included in the repository. Prepare the metadata and embeddings separately, with cell barcodes matching the loom files, before running the velocity analysis.

<br>

## Data availability
Raw sequencing data and the processed Seurat object are available from Science Data Bank:

**[A Single-Cell Transcriptomic Dataset of the Neonatal Mouse Dorsal Cortex Following Tenascin-C Deletion](https://doi.org/10.57760/sciencedb.013su)**

<br>

## Reproducibility
The scripts in this repository reflect the analysis workflow used for the associated study.
Paths to large input datasets and computing environments may need to be adjusted before execution on another system. The Bash scripts also require suitable SLURM settings, Cell Ranger, velocyto, and reference files. The R scripts use Seurat, qs2, Harmony, BiocParallel, tidyverse and other packages listed in the scripts; the downstream analyses also use edgeR and ggrastr. The Python scripts use Scanpy, scVelo, AnnData, NumPy, pandas, and Matplotlib. Package versions are not pinned in this repository. Parameters affecting the reported analyses are retained in the corresponding scripts.

<br>

## License
The code in this repository is released under the MIT License.
The sequencing and processed datasets are distributed separately through Science Data Bank and are not covered by the software license of this repository.
