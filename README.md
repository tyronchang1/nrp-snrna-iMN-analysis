# nrp-snrna-iMN-analysis

snRNA-seq analysis of WT induced motor neurons (iMNs), with Harmony-based integration against public spinal-cord / motor-neuron reference datasets and MNN-based label transfer.

## Datasets

- **MGI WT iMN** — in-house snRNA-seq (this study).
- **Yadav et al. 2023** ([PMID 36731429](https://pubmed.ncbi.nlm.nih.gov/36731429/)) — reference for cell type / subtype labels.
- **Zelic et al. 2021** ([PMID 33979622](https://pubmed.ncbi.nlm.nih.gov/33979622/), GSE287257) — public spinal-cord snRNA-seq.

## Scripts

| Script | Purpose |
| --- | --- |
| `01_WT_iMN_snRNA_seq_analysis.R` | WT iMN-only pipeline: normalization, in-house SVD-based PCA (RSpectra), UMAP, clustering (Louvain, resolution 0.2), marker discovery, metadata cleanup. |
| `02_all-WT-iMN-public-data-harmony-integrated-05312026_revised.R` | Merges MGI WT + Yadav + Zelic, in-house PCA, Harmony batch correction over `orig.ident`, UMAP / clustering, then MNN-based weighted label transfer of Yadav `cell_types` / `cell_subtypes` onto Zelic and MGI cells (with cluster-majority fallback for unmatched cells). |
| `Zelic_data_scripts/01_scDoubletFinder_seurat_public_GSE287257_12122025.R` | Loads GSE287257 10x h5 outputs, merges 4 samples (29/32/35/37 control), runs `scDblFinder` per `orig.ident`. |
| `Zelic_data_scripts/02_Cellfiltering_seurat_public_GSE287257_111225.R` | QC filtering on the Zelic object: `percent.mt < 10`, `200 < nFeature_RNA < 10000`, `nCount_RNA > 500`, singlets only; saves `.h5Seurat`. |

## QC thresholds (Zelic)

- `< 10%` mitochondrial reads
- `200 < nFeature_RNA < 10000`
- `nCount_RNA > 500`
- scDblFinder singlets only

## Environment

See `sessionInfo.txt` (top-level) and `Zelic_data_scripts/sessionInfo.txt` for exact R / Bioconductor versions.

Key packages: `Seurat`, `SeuratDisk`, `harmony`, `scDblFinder`, `DoubletFinder`, `SoupX`, `DropletUtils`, `glmGamPoi`, `RSpectra`, `FNN`, `AUCell`, `miloR`, `presto`, `future`.

## Notes

- Paths in scripts are absolute and point at the lab scratch filesystem (`/scratch/rmlab/...`); update before running elsewhere.
- PCA is computed in-house via `RSpectra::svds` on the scaled HVG matrix to avoid Seurat/IRLBA version conflicts.
- `02_*` retains 80 PCs / Harmony dims for downstream clustering and UMAP.
