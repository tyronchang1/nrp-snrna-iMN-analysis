library(ggplot2)
library(SeuratDisk)
library(multtest)
library(presto)
# library(metap)
# library(singleCellTK)
library(dplyr)
library(readxl)
# library(writexl)
library(scales)
library(AUCell)
library(miloR)
library(glmGamPoi) # speeds up SCTranform
library(future)
library(Seurat)
library(harmony)
library(tidyr)
# library(miloR)
library(SingleCellExperiment)
library(patchwork)
library(ggrepel)



plan("multisession", workers = 4)
options(future.globals.maxSize = 30000 * 1024^2, future.seed = TRUE)

wt_seu <- readRDS("/scratch/rmlab/rmlab_shared3/tyron/Rscriptv2/iMN/WT_iMN_snRNA_seq_analysis/all_WT_iMN_no_harmony_050826.rds")
DefaultAssay(wt_seu)

# Rename assays if necessary

DefaultAssay(wt_seu) <-"RNA"
# View(wt_seu@meta.data)


Layers(wt_seu[["RNA"]])
wt_seu[["RNA"]]$scale.data <- NULL
wt_seu[["RNA"]]$data <- NULL

wt_seu[["RNA"]] <- JoinLayers(wt_seu[["RNA"]])#join the layers again
Layers(wt_seu[["RNA"]])#check layers



wt_seu[["RNA"]] <- split(wt_seu[["RNA"]],
                                   f = wt_seu$orig.ident)
# length(wt_seu@assays$RNA@layers)#6 layers

wt_seu <- NormalizeData(wt_seu, normalization.method = "LogNormalize", scale.factor = 1e4)
wt_seu <- FindVariableFeatures(wt_seu, nfeatures = 2000)


#scale the data
wt_seu <- ScaleData(wt_seu, features = VariableFeatures(wt_seu), verbose = FALSE)


Layers(wt_seu)#check layers
#####Conduct SVD in house!######

library(Matrix)
library(RSpectra)
library(Seurat)
set.seed("123")
# 0) Start from validated scaled matrix on HVGs
var_genes <- VariableFeatures(wt_seu)
sc <- GetAssayData(wt_seu, layer = "scale.data")[var_genes, , drop = FALSE]

# 1) Center cells explicitly (belt-and-suspenders)

X <- t(as.matrix(sc))             # cells x genes
X <- scale(X, center = TRUE, scale = FALSE)   # center columns (genes), no re-scaling

# 2) Compute top k singular vectors robustly
k <- min(80, ncol(X) - 1, nrow(X) - 1)
sv  <- RSpectra::svds(X, k = k)   # sv$u: cells x k, sv$v: genes x k, sv$d: length k

# 3) Build Seurat-style outputs
emb   <- sv$u %*% diag(sv$d)                 # cells x k (PC scores)
load  <- sv$v                                 # genes x k (PC loadings)
sdev  <- sv$d / sqrt(nrow(X) - 1)             # PCA standard deviations

# 4) Name matrices
rownames(emb)  <- colnames(sc)
colnames(emb)  <- paste0("PC_", seq_len(ncol(emb)))
rownames(load) <- rownames(sc)
colnames(load) <- paste0("PC_", seq_len(ncol(load)))

# 5) Install clean PCA into Seurat
wt_seu@reductions$pca <- NULL
wt_seu[["pca"]] <- CreateDimReducObject(
  embeddings = emb,
  loadings   = load,
  stdev      = sdev,
  key        = "PC_",
  assay      = "RNA"
)

# 6) Sanity checks
range(Embeddings(wt_seu, "pca"))   # should be modest (roughly tens, not 1e+200)
summary(Stdev(wt_seu, "pca"))             # first few ~ 1–5
ElbowPlot(wt_seu, ndims = ncol(emb)) + theme_bw()

sdev <- Stdev(wt_seu, "pca")
var_explained <- sdev^2 / sum(sdev^2)
cumve <- cumsum(var_explained)

# quick view
data.frame(PC = seq_along(sdev),
           SD = sdev,
           Var = round(var_explained, 4),
           CumVar = round(cumve, 4))[1:30, ]

# choose PCs: first index where cumulative variance exceeds 0.9 (or use knee)
k <- which(cumve >= 0.90)[1]
k <- max(10, min(k, 40))  # keep a sensible range
k

DefaultLayer(wt_seu[["RNA"]]) <- "scale.data"




# Get PCA embeddings as input
pca_mat <- Embeddings(wt_seu, "pca")


###Keep 80 PCs first for merging the public dataset
wt_seu<- RunUMAP(
  wt_seu,
  reduction      = "pca",        # use your Harmony embedding
  reduction.name = "umap.pca",   # name of the new UMAP reduction
  dims           = 1:80,             # or 1:40, depending on your elbow plot
  umap.method    = "uwot",           # R-native implementation
  metric         = "cosine"          # works well after Harmony
)

Reductions(wt_seu)#Should only have pca 




# UMAP visualization visualization 
DimPlot(wt_seu, reduction = "umap.map",
        group.by = "group",cols=c( "blue", "red","orange"),label = TRUE)


#visualization 


#determine cluster resolution
wt_seu_clusters <- FindNeighbors(wt_seu, reduction = "pca", dims = 1:80)


##USE Louivan algorithim to avoid having too many clusters
### Can try Leiden later
wt_seu_clusters <- FindClusters(
  wt_seu_clusters,
  resolution = c(0.2, 0.3,0.4, 0.5,0.55, 0.6, 0.8)
)


DefaultAssay(wt_seu_clusters) <- "RNA"

wt_seu_clusters[["RNA"]] <- JoinLayers(
  wt_seu_clusters[["RNA"]]
)

library(dplyr)
library(tibble)


###USE resolution 0.2
DimPlot(wt_seu, reduction = "umap.pca",
        group.by = "group",cols=c( "blue", "red","orange"),label = TRUE)
DimPlot(wt_seu, reduction = "umap.pca",
        group.by = "sample",label = TRUE)
DimPlot(wt_seu_clusters, reduction = "umap.pca",
        group.by = "RNA_snn_res.0.2",,label = FALSE)
DimPlot(wt_seu_clusters, reduction = "umap.pca",
        group.by = "cell_subtypes",,label = FALSE)

Idents(wt_seu_clusters) <- wt_seu_clusters$RNA_snn_res.0.2

# Find all markers for each cluster
markers <- FindAllMarkers(
  wt_seu_clusters,
  only.pos = TRUE,
  min.pct = 0.30,
  logfc.threshold = 0.25
)

# Identify the top 30 genes for each cluster
top30_highest_fc <- markers %>%
  filter(
    p_val_adj < 0.05,
    pct.1 > 0.30
  ) %>%
  group_by(cluster) %>%
  arrange(desc(avg_log2FC), .by_group = TRUE) %>%
  slice_head(n = 30) %>%
  ungroup()

View(top30_highest_fc)

# saveRDS(wt_seu_clusters,"/scratch/rmlab/rmlab_shared3/tyron/Rscriptv2/WT_iMN_snRNA_seq_analysis/all_WT_iMN_no_harmony_050826.rds")
wt_seu_clusters <- readRDS("/scratch/rmlab/rmlab_shared3/tyron/Rscriptv2/iMN/WT_iMN_snRNA_seq_analysis/all_WT_iMN_no_harmony_050826.rds")





#-----------------------------------------------

# Modify metadata for the seurat object 05082026

#-----------------------------------------------
#### this is done with 10000 variable genes
wt_seu_clusters[["RNA"]] <- JoinLayers(wt_seu_clusters[["RNA"]])

# put the fastqsample id in the meta data
extract_sample_metadata <- function(identity_vec) {
  
  patterns <- c(
    "SR008444_Giwon_TechD_Chip1_Pool2_070225",
    "SR008444_Giwon_TechD_Chip1_Pool3_070225",
    "SR008593_Giwon_Pool1_July16",
    "SR008251_CatBoBChip1Pool1-ocm"
  )
  
  matched <- sapply(patterns, function(p) startsWith(identity_vec, p))
  # matched is a matrix: rows = identity_vec, cols = patterns
  
  fastq_id <- apply(matched, 1, function(row) {
    hit <- which(row)
    if (length(hit) == 0) NA_character_ else patterns[hit[1]]
  })
  
  data.frame(fastq_id = fastq_id, stringsAsFactors = FALSE)
}

wt_seu_clusters@meta.data$fastqsample_id <- extract_sample_metadata(rownames(wt_seu_clusters@meta.data))$fastq_id



# check NAs
sum(is.na(wt_seu_clusters@meta.data$fastqsample_id))
table(wt_seu_clusters@meta.data$fastqsample_id, useNA = "ifany")

Idents(wt_seu_clusters) <- wt_seu_clusters$RNA_snn_res.0.2

cols_to_remove <- c("RNA_snn_res.0.3", "RNA_snn_res.0.5",
                    "RNA_snn_res.0.6","RNA_snn_res.0.8","seurat_clusters",
                    "top_level_annotation"
                    )

wt_seu_clusters@meta.data <- wt_seu_clusters@meta.data[, 
                                                         !(colnames(wt_seu_clusters@meta.data) %in% cols_to_remove)
]

### rename columns
old_names <- c("motoneuron_flag","group","RNA_snn_res.0.2","subtype_annotation")
new_names <- c("cell_subtypes","study","cluster_id","group")

colnames(wt_seu_clusters@meta.data)[
  match(old_names, colnames(wt_seu_clusters@meta.data))
] <- new_names


target <- "group"

cols_new <- append(cols[-which(cols == target)], target, 
                   after = length(cols) - 2)

wt_seu_clusters@meta.data <- wt_seu_clusters@meta.data[, cols_new]


# saveRDS(wt_seu_clusters,"/scratch/rmlab/rmlab_shared3/tyron/Rscriptv2/iMN/WT_iMN_snRNA_seq_analysis/all_WT_iMN_no_harmony_050826.rds")

#save metadata
write.csv(wt_seu_clusters@meta.data, "/scratch/rmlab/rmlab_shared3/tyron/Rscriptv2/iMN/WT_iMN_snRNA_seq_analysis/wt_iMN_snRNA-seq_metadata_revised_05082026.csv", row.names = TRUE)


