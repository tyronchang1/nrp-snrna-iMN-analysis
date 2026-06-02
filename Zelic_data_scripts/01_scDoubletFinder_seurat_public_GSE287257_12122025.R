### this script for doublet removal for Zelic et al dataset
# https://pubmed.ncbi.nlm.nih.gov/33979622/
getwd()
setwd("/scratch/rmlab/rmlab_shared3/tyron")

library(Seurat)
library(scDblFinder)
library(ggplot2)
library(SeuratDisk)
library(multtest)
library(presto)
library(metap)
# library(singleCellTK)
library(dplyr)
library(readxl)
# library(writexl)
library(scales)
library(AUCell)
library(miloR)
library(glmGamPoi) # speeds up SCTranform
library(future)
library(harmony)
library(tidyr)
library(SingleCellExperiment)
library(patchwork)
library(ggrepel)

h5_files <- c(
  sample29='/scratch/rmlab/rmlab_shared3/tyron/scRNA_Seq/DiffCheckMotor/GSE287257/GSM8742363_29_control_filtered_feature_bc_matrix.h5',
  sample32='/scratch/rmlab/rmlab_shared3/tyron/scRNA_Seq/DiffCheckMotor/GSE287257/GSM8742364_32_control_filtered_feature_bc_matrix.h5',
  sample35='/scratch/rmlab/rmlab_shared3/tyron/scRNA_Seq/DiffCheckMotor/GSE287257/GSM8742365_35_control_filtered_feature_bc_matrix.h5',
  sample37='/scratch/rmlab/rmlab_shared3/tyron/scRNA_Seq/DiffCheckMotor/GSE287257/GSM8742366_37_control_filtered_feature_bc_matrix.h5'
)

# Read and create objects
seurat_list <- lapply(seq_along(h5_files), function(i) {
  CreateSeuratObject(counts = Read10X_h5(h5_files[i]), project = as.character(i))
})

# Merge
seurat_merged <- merge(seurat_list[[1]], 
                       y = seurat_list[-1],
                       add.cell.ids = names(h5_files))
View(seurat_merged@meta.data)



####create a sample mapping dataframe
desired_order <- c("sample29", "sample32","sample35","sample37")
sample_mapping <- data.frame(
  orig_ident = factor(1:length(desired_order)),  # Create numeric mapping 1, 2, 3, ...
  sample_group = desired_order            # Custom names
)
View(sample_mapping)
View(all_seu_meta)
all_seu_meta <- seurat_merged@meta.data


all_seu_meta <- all_seu_meta %>%
  left_join(sample_mapping, by = c("orig.ident" = "orig_ident")) %>%
  mutate(sample_group = factor(sample_group, levels = desired_order)) 

all_seu_meta_p <-ggplot(all_seu_meta, aes(x=nCount_RNA,y=..density..)) + 
  geom_histogram(fill="white",color="black",bins=500) + 
  scale_x_continuous(breaks = seq(0, 60000, 2000), lim = c(0,60000)) + # lots of data goes past our set upper limit
  facet_wrap(~sample_group) +# do 1d graph, 2d graphs( facet_grid) occupies too much space
  geom_vline(aes(xintercept=500),color="red",lty="longdash") + # move this cutoff line where you see fit
  RotatedAxis() + #this will rotate the X-axis at angle at 45 degrees. An alternative method is theme see below.
  ggtitle('nCount_RNA')
all_seu_meta_p


select <- WhichCells(seurat_merged, expression = nCount_RNA > 500)### select the cells that have more than 500 counts
all_seu <- subset(seurat_merged, cells = select)

# Join all layers into one
all_seu <- JoinLayers(all_seu)

# Now convert to SingleCellExperiment
all_sce <- as.SingleCellExperiment(all_seu)



all_sce@colData #this is where all_seu@meta.data is
dim(all_sce)


set.seed(123)
all_sce <- scDblFinder(
  all_sce,
  samples = "orig.ident",
  clusters = TRUE,
  verbose = TRUE)

###examine the #s of doublets
db_table <- table(all_sce$scDblFinder.class, all_sce$orig.ident)#summarize how many doublets and singlets
db_table
percent_db <-db_table[2,]/colSums(db_table)*100
db_table <- rbind(db_table,percent_db)
percent_db
db_table
db_table[2,]
sum(db_table[2,])#total numbers of doublets is 2402 out of
total <- rowSums(db_table[1:2,])
total["doublet"] / sum(total) * 100 #7.255044 %doublets

logcounts(all_sce) <- assay(all_sce, "counts") # this is not actually log counts. 

###convert sce back to a seurat object
all_seu <- as.Seurat(all_sce)


saveRDS(all_seu,"/scratch/rmlab/rmlab_shared3/tyron/Rscriptv2/Zelic/01_GSE287257__all_doublet_filtered111225.rds")





