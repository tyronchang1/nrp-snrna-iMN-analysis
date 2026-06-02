rm(list=ls())
library(readxl)
library(Seurat)
library(ggplot2)
library(dplyr)
# library(SeuratData)
library(SeuratObject)
library(SeuratDisk)
library(scales)


all_seu <- readRDS("/scratch/rmlab/rmlab_shared3/tyron/Rscriptv2/iMN/Zelic/01_GSE287257__all_doublet_filtered111225.rds")
View(all_seu@meta.data)
all_seu[["percent.mt"]] <- PercentageFeatureSet(all_seu, pattern="^MT-")

all_seu_meta<- all_seu@meta.data
### Plot QC metrics ----
##Look at their relationship before filtering
#1---Number of genes vs. percent mitochondrial reads(divided by groups):
ggplot(all_seu_meta, aes(x=percent.mt, y=nFeature_RNA, color = orig.ident))+
  geom_point(size=0.01) + geom_vline(aes(xintercept=10),color="red",lty="longdash")+
  geom_hline(aes(yintercept = 200),color="black", lty="longdash")+
  facet_wrap(~orig.ident)+#you can also put ,nrow=1 
  # RotatedAxis()+
  scale_x_continuous(breaks = seq(0, 100, 10), lim = c(0, 100))+
  scale_y_continuous(breaks = seq(0, 10000, 2000), lim = c(0, 10000))+
  theme_bw() 

#2.1----Number of genes vs. percent mitochondrial reads divided by groups but also show you#UMI per gene (color = # UMIs):
ggplot(all_seu_meta, aes(x=percent.mt, y=nFeature_RNA, color = nCount_RNA))+
  geom_point(size = 0.75) + 
  geom_hline(aes(yintercept = 200),color="black", lty="longdash")+
  geom_vline(aes(xintercept = 10),color="black", lty="longdash")+
  facet_wrap(~orig.ident, nrow =1)+
  theme_get() +
  scale_colour_gradient(low = "gold", high = "red", limits=c(0, 4000), oob=squish)
#oob=squish will make all dots red if it is over 4000 UMI


#2.2----Number of counts vs. percent mitochondrial reads divided by groups but also show you#UMI per gene (color = # UMIs):
ggplot(all_seu_meta, aes(x = percent.mt, y = nCount_RNA, color = scDblFinder.class)) +
  geom_point(size = 0.75) +
  scale_y_continuous(breaks=seq(0,100000,5000),lim=c(0,100000))+
  geom_hline(aes(yintercept = 500), color = "black", lty = "longdash") +
  facet_wrap(~orig.ident, nrow = 1) +
  theme_minimal() +
  scale_color_manual(values = c("singlet" = "lightblue", "doublet" = "red"))
#oob=squish will make all dots red if it is over 4000 UMI


#3---#Number of genes vs. percent mitochondrial reads (color = doublet classification):
ggplot(all_seu_meta, aes(x=percent.mt, y=nFeature_RNA, color = scDblFinder.class))+
  geom_point(size = 0.75) + 
  facet_wrap(~orig.ident, ncol =3)+
  scale_x_continuous(breaks=seq(0,100,10),lim=c(0,100))+
  geom_vline(aes(xintercept=10),color="black",lty="longdash")+
  theme_bw()

#4--- Number of genes vs. numbncol = # Number of genes vs. number reads (color = mitochondrial reads):
ggplot(all_seu_meta, aes(x=nCount_RNA, y=nFeature_RNA, color = percent.mt))+
  geom_point(size = 0.75) + 
  facet_wrap(~orig.ident, ncol=3)+
  geom_vline(aes(xintercept=2000),color="blue",lty="longdash")+
  theme_bw() +
  theme(plot.title=element_text(size=10))+
  RotatedAxis()+
  # xlim(0,20000) +
  # ylim(0,4000) +
  scale_colour_gradient(low = "gold", high = "red", limits=c(0, 20), oob=squish)+
  ggtitle("nFeature vs nCounts")

#5--- Number of genes vs. number reads (color = doublet classification):
ggplot(all_seu_meta, aes(x=nCount_RNA, y=nFeature_RNA, color = scDblFinder.class))+
  geom_point(size = 0.75) + 
  facet_wrap(~orig.ident, ncol=3)+
  theme_bw() 
# xlim(0,20000) +
# ylim(0,4000) 
# 
# #Histograms with our desired thresholds shown from looking at all plots:
ggplot(all_seu_meta, aes(x=percent.mt,y=..density..)) + 
  geom_histogram(fill="white",color="black",bins=500) +
  scale_x_continuous(breaks = seq(0, 50, 5), lim = c(0, 50)) +
  facet_wrap(~orig.ident) +
  geom_vline(aes(xintercept=10),color="red",lty="longdash") + # move this cutoff line where you see fit
  RotatedAxis() +
  ggtitle('percent_mito')
# 
ggplot(all_seu_meta, aes(x=nFeature_RNA,y=..density..)) + 
  geom_histogram(fill="white",color="black",bins=500) +
  scale_x_continuous(breaks = seq(0, 4000, 250), lim = c(0, 4000)) +
  facet_wrap(~orig.ident) +
  geom_vline(aes(xintercept=250),color="red",lty="longdash") + # move this cutoff line where you see fit
  RotatedAxis() +
  ggtitle('nFeature_RNA')

ggplot(all_seu_meta, aes(x=nCount_RNA,y=..density..)) + 
  geom_histogram(fill="white",color="black",bins=500) +
  scale_x_continuous(breaks = seq(0, 20000, 2000), lim = c(0, 20000)) +
  facet_wrap(~orig.ident) +
  geom_vline(aes(xintercept=500),color="red",lty="longdash") + # move this cutoff line where you see fit
  RotatedAxis() +
  ggtitle('nCount_RNA')

# # Remake some xy plots with cutoffs:
# #Number of genes vs. percent mitochondrial reads (color = # UMIs):
ggplot(all_seu_meta, aes(x=percent.mt, y=nFeature_RNA, color = nCount_RNA))+
  geom_point(size = 0.75) +
  facet_wrap(~orig.ident, nrow =1)+
  theme_get() +
  scale_colour_gradient(low = "gold", high = "red", limits=c(0, 4000), oob=squish) +
  geom_hline(aes(yintercept=200),color="blue",lty="longdash") +
  geom_vline(aes(xintercept=10),color="blue",lty="longdash")
# 
# #Number of genes vs. percent mitochondrial reads (color = doublet classification):
ggplot(all_seu_meta, aes(x=percent.mt, y=nFeature_RNA, color = scDblFinder.class))+
  geom_point(size = 0.75) +
  facet_wrap(~orig.ident, nrow =1)+
  theme_get() +
  geom_hline(aes(yintercept=250),color="blue",lty="longdash") +
  geom_vline(aes(xintercept=10),color="blue",lty="longdash")

# # Number of genes vs. number reads (color = mitochondrial reads):
ggplot(all_seu_meta, aes(x=nCount_RNA, y=nFeature_RNA, color = percent.mt))+
  geom_point(size = 0.75) +
  facet_wrap(~orig.ident, nrow =1)+
  theme_get() +
  xlim(0,50000) +
  ylim(0,10000) +
  scale_colour_gradient(low = "gold", high = "red", limits=c(0, 20), oob=squish) +
  geom_hline(aes(yintercept=250),color="blue",lty="longdash") +
  geom_vline(aes(xintercept=1500),color="blue",lty="longdash")




#Established QC thresholds are:
##Keep cells with <10% mitochondrial reads
##Keep cells with >200 and <10000 genes detected
##Keep cells with >500 total reads
##Keep cells not called as doublets


##Filter out poor quality cells ----
#Identify cells passing each/every QC filter:
#Remember WhichCells keep all the cells as a list of characters
all_seu$complexity <- log10(all_seu$nFeature_RNA)/log10(all_seu$nCount_RNA)
all_seu_meta <- all_seu@meta.data
dim(all_seu_meta)#33108 cells
View(all_seu_meta)
keepMito <- WhichCells(all_seu, expression = percent.mt < 10) # cells passing mito filter#it will return a list of cells
length(keepMito)

keepGenes <- WhichCells(all_seu, expression = nFeature_RNA > 200&nFeature_RNA <10000) # cells passing gene filter
length(keepGenes) 

keepComplex <- WhichCells(all_seu, expression = complexity > 0.8) # a simple method to remove ambien RNA, as raw matrix is not provided here.
length(keepComplex)

keepUMI <- WhichCells(all_seu, expression = nCount_RNA >500) # cells passing UMI filter
length(keepUMI) 

keepDub <- WhichCells(all_seu, expression = scDblFinder.class == 'singlet') # cells passing UMI filter
length(keepDub) # how many cells pass this QC filter?30706

keep <- Reduce(intersect, list(keepMito, keepGenes, keepUMI, keepDub)) # cells passing all QC filters
length(keep) # how many cells pass this QC filter?30058


### Put them in a dataframe to summarize the results:
# df_summary <- data.frame(total_number_of_cells=nrow(all_seu_meta),Mito_filter=length(keepMito))

rm(keepMito, keepGenes, keepUMI, keepDub) # free up space
# Create new Seurat object with only cells passing all QC filters: ----
seuKeep <- subset(all_seu, 
                  cells = keep)

# How many cells in each sample now?
table(seuKeep$orig.ident)


### Look over QC plots to see which cells did or did not pass QC ----
# Number of genes vs. percent mitochondrial reads:
metaKeep <- seuKeep@meta.data
ggplot(all_seu_meta, aes(x = percent.mt, y = nFeature_RNA)) +
  geom_point(aes(color = 'all_seu_meta'), size = 0.75) +  # Points from all_seu_meta with a color label
  facet_wrap(~orig.ident, nrow = 1) +
  theme_bw() +
  geom_point(data = metaKeep, aes(x = percent.mt, y = nFeature_RNA, color = 'metaKeep'), size = 0.75) +  # Points from metaKeep
  geom_vline(aes(xintercept=10),color="black",lty="longdash")+
  scale_color_manual(values = c('all_seu_meta' = 'black', 'metaKeep' = 'red'))  # Manually set the colors for legend

ggplot(all_seu_meta, aes(x = percent.mt, y = nCount_RNA)) +
  geom_point(aes(color = 'all_seu_meta'), size = 0.75) +  # Points from all_seu_meta with a color label
  facet_wrap(~orig.ident, nrow = 1) +
  theme_bw() +
  geom_point(data = metaKeep, aes(x = percent.mt, y = nCount_RNA, color = 'metaKeep'), size = 0.75) +  # Points from metaKeep
  geom_hline(aes(yintercept=500),color="black",lty="longdash")+
  scale_color_manual(values = c('all_seu_meta' = 'grey', 'metaKeep' = 'red'))  # Manually set the colors for legend

ggplot(all_seu_meta, aes(x = nCount_RNA, y = nFeature_RNA)) +
  geom_point(aes(color = 'all_seu_meta'), size = 0.75) +  # Points from all_seu_meta with a color label
  facet_wrap(~orig.ident, nrow = 1) +
  theme_bw() +
  geom_point(data = metaKeep, aes(x = nCount_RNA, y = nFeature_RNA, color = 'metaKeep'), size = 0.75) +  # Points from metaKeep
  geom_hline(aes(yintercept=200),color="black",lty="longdash")+
  geom_vline(aes(xintercept=500),color="black",lty="longdash")+
  scale_color_manual(values = c('all_seu_meta' = 'grey', 'metaKeep' = 'red'))  # Manually set the colors for legend


## Save counts of cells passing QC from each sample ----
cts <- seuKeep@assays$RNA@counts
seuNew <- CreateSeuratObject(counts = cts, 
                             min.cells = 1) # include only genes expressed in at least one cell; THIS SUFFICES AS THE GENE FILTERING STEP FOR OUR DATA
seuNew # see how many genes/cells in new Seurat object:33993 features across 30058 samples within 1 assay 
View(seuNew@meta.data)

# Save Seurat object containing filtered cells: ----
seuNew[["RNA"]] <- as(object = seuNew[["RNA"]], Class = "Assay") # workaround at https://github.com/mojaveazure/seurat-disk/issues/27
# Manually add raw counts to the 'data' slot
table(seuNew$orig.ident)
# seuNew[["RNA"]]@data <- GetAssayData(seuNew, assay = "RNA", layer = "counts")
dir.create('/scratch/rmlab/rmlab_shared3/tyron/Rscriptv2/Zelic/Filtered_Seurat_obj')

SaveH5Seurat(seuNew, 
             filename = "/scratch/rmlab/rmlab_shared3/tyron/Rscriptv2/Zelic/Filtered_Seurat_obj/02_AllSamples_GSE287257_Filtered111225.h5Seurat", overwrite = TRUE)

capture.output(
  sessionInfo(),
  file = "/scratch/rmlab/rmlab_shared3/tyron/Rscriptv2/iMN/Trail/Zelic_data_scripts/sessionInfo.txt"
)



