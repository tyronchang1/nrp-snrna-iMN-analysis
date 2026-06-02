#### First merge everything 
library(tidyverse)
library(ggplot2)
library(Seurat)
library(SeuratDisk)
library(SoupX)
library(DoubletFinder)
library(DropletUtils)
library(Matrix)
library(scales)
library(glmGamPoi) # speeds up SCTranform
library(future)
library(harmony)
library(scDblFinder)
library(ggrepel)
library(AUCell)

#load all seurat objects

#yadav dataset:https://pubmed.ncbi.nlm.nih.gov/36731429/
yadav_seu <- readRDS("/scratch/rmlab/rmlab_shared3/tyron/Rscriptv2/Yadav /GSE190442/GSE190442(clean_RDS)/all_GSE190442_cleaned102125.rds")

#zelic dataset:https://pubmed.ncbi.nlm.nih.gov/33979622/
zelic_seu <- LoadH5Seurat("/scratch/rmlab/rmlab_shared3/tyron/Rscriptv2/Zelic/Filtered_Seurat_obj/02_AllSamples_GSE287257_Filtered111225.h5Seurat")

#our dataset
wt_seu <- readRDS("/scratch/rmlab/rmlab_shared3/tyron/Rscriptv2/Yadav /GSE190442/MGI_NRP_iMN(cleaned RDS)/03_all_WT_iMN_noiPSC_cleaned102125.rds")

#change DefaultAssay to RNA
DefaultAssay(yadav_seu) <- "RNA"
DefaultAssay(zelic_seu) <- "RNA"
DefaultAssay(wt_seu) <- "RNA"

# ### CHECK difference in columns of metadata, THEY MUST HAVE SAME COLNAMES====
setdiff(colnames(yadav_seu@meta.data),colnames(zelic_seu@meta.data))
setdiff(colnames(yadav_seu@meta.data),colnames(wt_seu@meta.data))
setdiff(colnames(zelic_seu@meta.data),colnames(wt_seu@meta.data))
View(wt_seu@meta.data)
View(yadav_seu@meta.data)
View(zelic_seu@meta.data)

#TO AVOID ERRORS, PUT VALUES IN THE Zelic dataset seurat object
zelic_seu$top_level_annotation <-"Spinalcord tissues"
zelic_seu$subtype_annotation <- "Spinalcord cells"
zelic_seu$sample <- zelic_seu$orig.ident
zelic_seu$group <- "Zelic"

##DOUBLE CHECK THE LAYERS
Layers(wt_seu[["RNA"]])
Layers(yadav_seu[["RNA"]])
Layers(zelic_seu[["RNA"]])


wt_seu[["RNA"]] <- JoinLayers(wt_seu[["RNA"]])

#MERGE ALL Seurat objects 2X
all_seu<- merge(x = yadav_seu, y = zelic_seu, merge.data = TRUE)

all_seu <- merge(x = all_seu, y = wt_seu, merge.data = TRUE)

Layers(all_seu[["RNA"]])
dim(all_seu[["RNA"]]$counts.1)#this is from public datasets
dim(all_seu[["RNA"]]$counts.2)#this is from wt_seu

DefaultAssay(all_seu)#should be RNA

#JOIN the layers
all_seu[["RNA"]] <- JoinLayers(all_seu[["RNA"]])

Layers(all_seu[["RNA"]])
# > Layers(all_seu_filtered[["RNA"]])
# [1] "counts" "data.1" "data"  
all_seu[["RNA"]]$data.1 <- NULL
all_seu[["RNA"]]$data <- NULL



# Now split layers by samples
all_seu[["RNA"]] <- split(all_seu[["RNA"]], 
                                   f = all_seu$orig.ident)



# all standard single cell/nuclei RNA-seq processing steps
all_seu<- NormalizeData(all_seu)
all_seu<- FindVariableFeatures(all_seu, nfeatures = 10000)# this is to ensure all of them to be merged (based on Gautier, et al2023)
all_seu <- ScaleData(all_seu, features = VariableFeatures(all_seu), verbose = TRUE)
Layers(all_seu[["RNA"]])


#####Write my own runPCA/SVD to avoid version conflicts####



library(Matrix)
library(RSpectra)
library(Seurat)

# 0) Start from validated scaled matrix on HVGs
var_genes <- VariableFeatures(all_seu)
sc <- GetAssayData(all_seu, layer = "scale.data")[var_genes, , drop = FALSE]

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
all_seu@reductions$pca <- NULL
all_seu[["pca"]] <- CreateDimReducObject(
  embeddings = emb,
  loadings   = load,
  stdev      = sdev,
  key        = "PC_",
  assay      = "RNA"
)

# 6) Sanity checks
range(Embeddings(all_seu, "pca"))          # should be modest (roughly tens, not 1e+200)
summary(Stdev(all_seu, "pca"))             # first few ~ 1–5
ElbowPlot(all_seu, ndims = ncol(emb)) + theme_bw()

#STANDARD DEVIATION
sdev <- Stdev(all_seu, "pca")
var_explained <- sdev^2 / sum(sdev^2)
cumve <- cumsum(var_explained)

# quick view
data.frame(PC = seq_along(sdev),
           SD = sdev,
           Var = round(var_explained, 4),
           CumVar = round(cumve, 4))[1:50, ]
Layers(all_seu[["RNA"]]) 
DefaultLayer(all_seu[["RNA"]]) #CHECK LAYERS
DefaultLayer(all_seu[["RNA"]]) <- "scale.data"


# Get PCA embeddings as input
pca_mat <- Embeddings(all_seu, "pca")

# Run harmony explicitly
harmony_embeddings <- RunHarmony(
  pca_mat,
  meta_data = all_seu@meta.data,
  vars_use = "orig.ident",   # batch variable
  do_pca = FALSE,
  verbose = TRUE
)

all_seu[["harmony"]] <- CreateDimReducObject(
  embeddings = harmony_embeddings,
  key = "harmony_",
  assay = "RNA"
)

Reductions(all_seu)#Should have pca and harmony

dim(Embeddings(all_seu, "harmony"))
range(Embeddings(all_seu, "harmony"))# make sure the range is not crazy!!!

all_seu <- RunUMAP(
  all_seu,
  reduction      = "harmony",        # use your Harmony embedding
  reduction.name = "umap.harmony",   # name of the new UMAP reduction
  dims           = 1:80,             # or 1:40, depending on your elbow plot
  umap.method    = "uwot",           # R-native implementation
  metric         = "cosine"          # works well after Harmony
)


# UMAP visualization
DimPlot(all_seu, reduction = "umap.harmony", group.by = "group", pt.size = 0.1,label = TRUE)

# NOW CLUSTERING
# check all resolutions, 0.2 gives the best result. I have also assessed with other metrics (e.g. silhouette scores)
all_seu_clusters <- FindNeighbors(all_seu, reduction = "harmony", dims = 1:80)
all_seu_clusters <- FindClusters(
  all_seu_clusters,
  resolution = c(0.2, 0.3,0.5,0.6,0.7, 0.8),
  graph.name = 'RNA_snn'
)

Idents(all_seu_clusters) <- all_seu_clusters$RNA_snn_res.0.2




#SAVE and reload RDS objects
# saveRDS(all_seu_clusters,"/scratch/rmlab/rmlab_shared3/tyron/Rscriptv2/iMN/NMF_motoneuron01052026/all-WT-iMN-public-data-harmony-integrated-04292026_revised.rds")
all_seu_clusters <- readRDS("/scratch/rmlab/rmlab_shared3/tyron/Rscriptv2/iMN/NMF_motoneuron01052026/all-WT-iMN-public-data-harmony-integrated-04292026_revised.rds")
#check column names
colnames(all_seu_clusters@meta.data)

View(all_seu_clusters@meta.data)

#### Anchor transferring!!!###

# 1.0 clean up metadata
###remove certain columns
cols_to_remove <- c("RNA_snn_res.0.3", "RNA_snn_res.0.5",
                    "RNA_snn_res.0.7","RNA_snn_res.0.8","seurat_clusters",
                    "sub6","sub6v2","sub6v3")

all_seu_clusters@meta.data <- all_seu_clusters@meta.data[, 
                                       !(colnames(all_seu_clusters@meta.data) %in% cols_to_remove)
]

### rename columns
old_names <- c("top_level_annotation", "subtype_annotation","group","RNA_snn_res.0.2")
new_names <- c("cell_types", "cell_subtypes","study","cluster_id")

colnames(all_seu_clusters@meta.data)[
  match(old_names, colnames(all_seu_clusters@meta.data))
] <- new_names

common_cols <- intersect(
  colnames(all_seu_clusters@meta.data),
  colnames(wt_seu@meta.data)
)

common_cols

all_seu_clusters@meta.data <- all_seu_clusters@meta.data[, common_cols]
wt_seu@meta.data          <- wt_seu@meta.data[, common_cols]
#join layers first
all_seu_clusters<- JoinLayers(all_seu_clusters)

### 2.0 Split objects into 3 subsets of datasets:MGI_WT, Yadav, Zelic

mgi_seu <- subset(all_seu_clusters, subset = study == "MGI_WT")
mgi_seu$cell_types <- NULL
mgi_seu$group <-mgi_seu$cell_subtypes
mgi_seu$cell_subtypes <- NULL

zelic_seu <- subset(all_seu_clusters, subset = study == "Zelic")
zelic_seu$cell_types <- NULL
zelic_seu$group <-"Zelic"
zelic_seu$cell_subtypes <- NULL


yadav_seu <- subset(all_seu_clusters, subset = study == "Yadav")
yadav_seu$group <-"Yadav"



library(FNN)
library(dplyr)

############################################################
# 1. Split Seurat object into Yadav, Zelic, and MGI
############################################################

mgi_seu <- subset(
  all_seu_clusters,
  subset = study == "MGI_WT"
)

zelic_seu <- subset(
  all_seu_clusters,
  subset = study == "Zelic"
)

yadav_seu <- subset(
  all_seu_clusters,
  subset = study == "Yadav"
)


############################################################
# 2. Keep original labels
# Existing group column is preserved
############################################################

mgi_seu$original_cell_types <- mgi_seu$cell_types
mgi_seu$original_cell_subtypes <- mgi_seu$cell_subtypes

zelic_seu$original_cell_types <- zelic_seu$cell_types
zelic_seu$original_cell_subtypes <- zelic_seu$cell_subtypes

yadav_seu$original_cell_types <- yadav_seu$cell_types
yadav_seu$original_cell_subtypes <- yadav_seu$cell_subtypes


############################################################
# 3. Check metadata columns
############################################################

colnames(yadav_seu@meta.data)

table(yadav_seu$cell_types, useNA = "ifany")
table(yadav_seu$cell_subtypes, useNA = "ifany")


############################################################
# 4. Extract Harmony embeddings
############################################################

yadav_harm <- Embeddings(all_seu_clusters, "harmony")[colnames(yadav_seu), ]
zelic_harm <- Embeddings(all_seu_clusters, "harmony")[colnames(zelic_seu), ]
mgi_harm <- Embeddings(all_seu_clusters, "harmony")[colnames(mgi_seu), ]


############################################################
# 5. Check embedding dimensions
############################################################

dim(yadav_harm)
dim(zelic_harm)
dim(mgi_harm)

ncol(yadav_harm) == ncol(zelic_harm)
ncol(yadav_harm) == ncol(mgi_harm)


############################################################
# 6. Function to identify true MNN anchors
############################################################

get_mnn_anchors <- function(ref_embed, query_embed, k = 11) {
  
  knn_q2r <- get.knnx(
    data = ref_embed,
    query = query_embed,
    k = k
  )
  
  knn_r2q <- get.knnx(
    data = query_embed,
    query = ref_embed,
    k = k
  )
  
  anchor_query <- c()
  anchor_ref <- c()
  anchor_dist <- c()
  
  for (q in seq_len(nrow(query_embed))) {
    
    ref_neighbors <- knn_q2r$nn.index[q, ]
    ref_distances <- knn_q2r$nn.dist[q, ]
    
    for (j in seq_along(ref_neighbors)) {
      
      r <- ref_neighbors[j]
      d <- ref_distances[j]
      
      query_neighbors_of_r <- knn_r2q$nn.index[r, ]
      
      if (q %in% query_neighbors_of_r) {
        anchor_query <- c(anchor_query, q)
        anchor_ref <- c(anchor_ref, r)
        anchor_dist <- c(anchor_dist, d)
      }
    }
  }
  
  anchors <- data.frame(
    query_index = anchor_query,
    ref_index = anchor_ref,
    distance = anchor_dist
  )
  
  return(anchors)
}


############################################################
# 7. Function for weighted label transfer using MNN anchors
############################################################

transfer_label_weighted_mnn <- function(
    meta_col,
    anchors,
    ref_seu,
    query_cells,
    ref_cells,
    sigma = 0.5
) {
  
  predicted_labels <- rep(NA, length(query_cells))
  names(predicted_labels) <- query_cells
  
  for (q in unique(anchors$query_index)) {
    
    anchors_q <- anchors[anchors$query_index == q, ]
    
    ref_indices <- anchors_q$ref_index
    distances <- anchors_q$distance
    
    ref_barcodes <- ref_cells[ref_indices]
    
    labels <- ref_seu@meta.data[ref_barcodes, meta_col]
    
    weights <- exp(-(distances^2) / sigma)
    
    vote_table <- data.frame(
      labels = labels,
      weights = weights
    )
    
    vote_table <- vote_table[!is.na(vote_table$labels), ]
    
    if (nrow(vote_table) > 0) {
      
      vote_scores <- aggregate(
        weights ~ labels,
        data = vote_table,
        FUN = sum
      )
      
      best_label <- vote_scores$labels[which.max(vote_scores$weights)]
      
      predicted_labels[q] <- as.character(best_label)
    }
  }
  
  return(predicted_labels)
}


############################################################
# 8. Find MNN anchors between Zelic and Yadav
############################################################

anchors_zelic <- get_mnn_anchors(
  ref_embed = yadav_harm,
  query_embed = zelic_harm,
  k = 11
)

nrow(anchors_zelic)
length(unique(anchors_zelic$query_index))
nrow(zelic_harm)


############################################################
# 9. Transfer Yadav cell_types to Zelic
############################################################

zelic_predicted_cell_types <- transfer_label_weighted_mnn(
  meta_col = "cell_types",
  anchors = anchors_zelic,
  ref_seu = yadav_seu,
  query_cells = rownames(zelic_harm),
  ref_cells = rownames(yadav_harm),
  sigma = 0.5
)

zelic_seu$predicted_cell_types <- zelic_predicted_cell_types[colnames(zelic_seu)]


############################################################
# 10. Transfer Yadav cell_subtypes to Zelic
############################################################

zelic_predicted_cell_subtypes <- transfer_label_weighted_mnn(
  meta_col = "cell_subtypes",
  anchors = anchors_zelic,
  ref_seu = yadav_seu,
  query_cells = rownames(zelic_harm),
  ref_cells = rownames(yadav_harm),
  sigma = 0.5
)

zelic_seu$predicted_cell_subtypes <- zelic_predicted_cell_subtypes[colnames(zelic_seu)]


############################################################
# 11. Find MNN anchors between MGI and Yadav
############################################################

anchors_mgi <- get_mnn_anchors(
  ref_embed = yadav_harm,
  query_embed = mgi_harm,
  k = 11
)

nrow(anchors_mgi)
length(unique(anchors_mgi$query_index))
nrow(mgi_harm)


############################################################
# 12. Transfer Yadav cell_types to MGI
############################################################

mgi_predicted_cell_types <- transfer_label_weighted_mnn(
  meta_col = "cell_types",
  anchors = anchors_mgi,
  ref_seu = yadav_seu,
  query_cells = rownames(mgi_harm),
  ref_cells = rownames(yadav_harm),
  sigma = 0.5
)

mgi_seu$predicted_cell_types <- mgi_predicted_cell_types[colnames(mgi_seu)]


############################################################
# 13. Transfer Yadav cell_subtypes to MGI
############################################################

mgi_predicted_cell_subtypes <- transfer_label_weighted_mnn(
  meta_col = "cell_subtypes",
  anchors = anchors_mgi,
  ref_seu = yadav_seu,
  query_cells = rownames(mgi_harm),
  ref_cells = rownames(yadav_harm),
  sigma = 0.5
)

mgi_seu$predicted_cell_subtypes <- mgi_predicted_cell_subtypes[colnames(mgi_seu)]


############################################################
# 14. Check transferred labels
############################################################

table(zelic_seu$predicted_cell_types, useNA = "ifany")
table(zelic_seu$predicted_cell_subtypes, useNA = "ifany")

table(mgi_seu$predicted_cell_types, useNA = "ifany")
table(mgi_seu$predicted_cell_subtypes, useNA = "ifany")


length(unique(anchors_zelic$query_index))
nrow(zelic_harm)
length(unique(anchors_mgi$query_index))
nrow(mgi_harm)

############################################################
# 15. Make readable anchor tables
############################################################

anchors_zelic_readable <- anchors_zelic %>%
  mutate(
    query_cell = rownames(zelic_harm)[query_index],
    yadav_cell = rownames(yadav_harm)[ref_index],
    yadav_cell_types = yadav_seu@meta.data[yadav_cell, "cell_types"],
    yadav_cell_subtypes = yadav_seu@meta.data[yadav_cell, "cell_subtypes"]
  )

anchors_mgi_readable <- anchors_mgi %>%
  mutate(
    query_cell = rownames(mgi_harm)[query_index],
    yadav_cell = rownames(yadav_harm)[ref_index],
    yadav_cell_types = yadav_seu@meta.data[yadav_cell, "cell_types"],
    yadav_cell_subtypes = yadav_seu@meta.data[yadav_cell, "cell_subtypes"]
  )

head(anchors_zelic_readable)
head(anchors_mgi_readable)


############################################################
# 16. Add predictions back to the original all_seu_clusters object
############################################################

all_seu_clusters$predicted_cell_types_mnn <- NA
all_seu_clusters$predicted_cell_subtypes_mnn <- NA

all_seu_clusters$predicted_cell_types_mnn[colnames(zelic_seu)] <- zelic_seu$predicted_cell_types
all_seu_clusters$predicted_cell_subtypes_mnn[colnames(zelic_seu)] <- zelic_seu$predicted_cell_subtypes

all_seu_clusters$predicted_cell_types_mnn[colnames(mgi_seu)] <- mgi_seu$predicted_cell_types
all_seu_clusters$predicted_cell_subtypes_mnn[colnames(mgi_seu)] <- mgi_seu$predicted_cell_subtypes

all_seu_clusters$predicted_cell_types_mnn[colnames(yadav_seu)] <- yadav_seu$cell_types
all_seu_clusters$predicted_cell_subtypes_mnn[colnames(yadav_seu)] <- yadav_seu$cell_subtypes


############################################################
# 16.5 Fill only NA cells using Yadav majority label
# Keep existing MNN labels unchanged
############################################################

yadav_cluster_type_lookup <- all_seu_clusters@meta.data %>%
  filter(study == "Yadav", !is.na(cell_types)) %>%
  group_by(cluster_id, cell_types) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(cluster_id) %>%
  slice_max(n, n = 1, with_ties = FALSE) %>%
  ungroup()

yadav_cluster_subtype_lookup <- all_seu_clusters@meta.data %>%
  filter(study == "Yadav", !is.na(cell_subtypes)) %>%
  group_by(cluster_id, cell_subtypes) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(cluster_id) %>%
  slice_max(n, n = 1, with_ties = FALSE) %>%
  ungroup()

type_lookup <- setNames(
  yadav_cluster_type_lookup$cell_types,
  yadav_cluster_type_lookup$cluster_id
)

subtype_lookup <- setNames(
  yadav_cluster_subtype_lookup$cell_subtypes,
  yadav_cluster_subtype_lookup$cluster_id
)

fill_type_cells <- all_seu_clusters$study %in% c("Zelic", "MGI_WT") &
  is.na(all_seu_clusters$predicted_cell_types_mnn)

fill_subtype_cells <- all_seu_clusters$study %in% c("Zelic", "MGI_WT") &
  is.na(all_seu_clusters$predicted_cell_subtypes_mnn)

all_seu_clusters$predicted_cell_types_mnn[fill_type_cells] <- ifelse(
  all_seu_clusters$cluster_id[fill_type_cells] %in% names(type_lookup),
  type_lookup[as.character(all_seu_clusters$cluster_id[fill_type_cells])],
  "Unknown"
)

all_seu_clusters$predicted_cell_subtypes_mnn[fill_subtype_cells] <- ifelse(
  all_seu_clusters$cluster_id[fill_subtype_cells] %in% names(subtype_lookup),
  subtype_lookup[as.character(all_seu_clusters$cluster_id[fill_subtype_cells])],
  "Unknown"
)


############################################################
# 17. Check final labels in full object
############################################################

table(all_seu_clusters$study, all_seu_clusters$predicted_cell_types_mnn, useNA = "ifany")
table(all_seu_clusters$study, all_seu_clusters$predicted_cell_subtypes_mnn, useNA = "ifany")

colnames(wt_seu_clusters@meta.data)
colnames(all_seu_clusters@meta.data)
all_seu_clusters$cell_subtypes <- all_seu_clusters$predicted_cell_subtypes_mnn
all_seu_clusters$cell_types <- all_seu_clusters$predicted_cell_types_mnn
all_seu_clusters$predicted_cell_subtypes_mnn <- NULL
all_seu_clusters$predicted_cell_types_mnn <- NULL

saveRDS(all_seu_clusters,"/scratch/rmlab/rmlab_shared3/tyron/Rscriptv2/iMN/NMF_motoneuron01052026/all-WT-iMN-public-data-harmony-integrated-04292026_revised.rds")

DimPlot(all_seu_clusters, group.by = "cell_types",label=TRUE)
capture.output(
  sessionInfo(),
  file = "/scratch/rmlab/rmlab_shared3/tyron/Rscriptv2/iMN/Trail/sessionInfo.txt"
)


