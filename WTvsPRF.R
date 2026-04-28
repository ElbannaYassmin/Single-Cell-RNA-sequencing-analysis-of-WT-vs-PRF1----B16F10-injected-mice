---
  title: "scRNAseq WT vs PRF Lung/Bone"
author: "Yassmin Elbanna"
output: 
  pdf_document: 
  toc: yes
fig_caption: yes
number_sections: yes
editor_options: 
  chunk_output_type: inline
---
  devtools::install_version("Seurat", version = "4.3.0", repos = "http://cran.us.r-project.org")
library(Seurat)

#load RNA reads only
FeatureRNA.data <- Read10X(data.dir = "~/Documents/Documents/220811_scRNAseq/Manuscript graphs/Feature_RNA")
#load Barcode reads only
FeatureBarcodes.data <- Read10X(data.dir = "~/Documents/Documents/220811_scRNAseq/Manuscript graphs/Feature_barcodes")

# View amt genes and single cells
dim(FeatureRNA.data)
dim(FeatureBarcodes.data)


##check how many genes have at least one transcript in each cell
at_least_one <- apply(FeatureRNA.data, 2, function(x) sum(x>0))


hist(at_least_one, breaks = 100,
     main = "Distribution of detected genes",
     xlab = "Genes with at least one tag", col = c("#0099CC"))

hist(colSums(FeatureRNA.data),
     breaks = 100, main = "Expression sum per cell",
     xlab = "Sum expression", col = c("#0099CC"))

##remove HTO columns that sum to 0
FeatureBarcodes.data[,colSums(FeatureBarcodes.data[])>0]
summary(colSums(FeatureRNA.data))


# Select cell barcodes detected by both RNA and HTO 
Data_combined.bcs <- intersect(colnames(FeatureRNA.data), colnames(FeatureBarcodes.data))


# Subset RNA and HTO counts by joint cell barcodes
FullRNA.data <- FeatureRNA.data[, Data_combined.bcs]
FullBarcode.data <- as.matrix(FeatureBarcodes.data[, Data_combined.bcs])

#Create seruat object
Lung_Bone <- CreateSeuratObject(counts = Matrix::Matrix(as.matrix(FullRNA.data), sparse = T))
Lung_Bone

# Normalize/scale RNA data with log normalization
Lung_Bone<- NormalizeData(Lung_Bone)

Lung_Bone <- FindVariableFeatures(Lung_Bone, selection.method = "mean.var.plot")

Lung_Bone <- ScaleData(Lung_Bone, features = VariableFeatures(Lung_Bone))

# Add HTO data as a new assay independent from RNA
Lung_Bone[["HTO"]] <- CreateAssayObject(counts = FullBarcode.data)

# Normalize HTO data, here we use centered log-ratio (CLR) transformation
Lung_Bone <- NormalizeData(Lung_Bone, assay = "HTO", normalization.method = "CLR")

# View HTO matrix
Lung_Bone$HTO@counts[,c(1:10,166:176)]

##view mt content
Lung_Bone[["percent.mt"]] <- PercentageFeatureSet(Lung_Bone, pattern = "^mt-")


# Visualize QC metrics as a violin plot before subsetting
VlnPlot(Lung_Bone, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, col = c("#9D1309"))
grep ("^mt-", rownames(Lung_Bone[["RNA"]]),value = T)


# Filter out cells with high mtRNA content
Lung_Bone <- subset(Lung_Bone, subset = nFeature_RNA > 200 & percent.mt < 20)

# Visualize QC metrics as a violin plot after subsetting
VlnPlot(Lung_Bone, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, col = c("#9D1309"))

# HTODemux
Lung_Bone <- HTODemux(Lung_Bone, assay = "HTO", positive.quantile = 0.96, kfunc = "clara", seed = 42, verbose = TRUE)


# Global classification results
table(Lung_Bone$HTO_classification)
table(Lung_Bone$HTO_classification.global)
table(Lung_Bone$hash.ID)



# Visualize QC metrics as a violin plot after subsetting
VlnPlot(Lung_Bone, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
VlnPlot(Lung_Bone, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0.1) + RotatedAxis() + NoLegend()+ xlab("") + ylab("") + theme(plot.title = element_text(hjust = 0.5))
head(Lung_Bone@meta.data)



# Group cells based on the max HTO signal
Idents(Lung_Bone) <- "HTO_maxID"
RidgePlot(Lung_Bone, assay = "HTO", features = rownames(Lung_Bone[["HTO"]])[2:2]) + theme(plot.title = element_text(hjust = 0.5)) 


#Visualize pairs of HTO signals to confirm mutual exclusivity in singlets
FeatureScatter(Lung_Bone, feature1 = "WT-lung", feature2 = "PRF-lung")
Idents(Lung_Bone) <- "HTO_maxID"
VlnPlot(Lung_Bone, features = "nCount_RNA", pt.size = 0.1, log = TRUE)

##Cluster and visualize cells using the usual scRNA-seq workflow
Idents(Lung_Bone) <- 'HTO_classification.global'

# Extract the singlets
Lung_Bone.singlet <- subset(Lung_Bone, idents = "Singlet")
head(Lung_Bone.singlet@meta.data)


head(Lung_Bone.singlet@meta.data$nCount_HTO)


#scttransform to norm, var, and scale
Lung_Bone.singlet <- SCTransform(object = Lung_Bone.singlet)

#determine PCA dimensions 
Lung_Bone.singlet <- RunPCA(Lung_Bone.singlet, verbose = FALSE)
ElbowPlot(Lung_Bone.singlet)



#Run UMAPS
Lung_Bone.singlet <- RunUMAP(Lung_Bone.singlet, dims = 1:17, verbose = FALSE)
Lung_Bone.singlet <- FindNeighbors(Lung_Bone.singlet, dims = 1:17, verbose = FALSE)
Lung_Bone.singlet <- FindClusters(Lung_Bone.singlet, verbose = TRUE)
head(Idents(Lung_Bone.singlet), 5)


Idents(Lung_Bone.singlet) <- 'seurat_clusters'


DimPlot(Lung_Bone.singlet, label = FALSE)
DimPlot(Lung_Bone.singlet, reduction = "umap", group.by = "seurat_clusters", label=TRUE)
DimPlot(Lung_Bone.singlet, reduction = "umap", group.by = "seurat_clusters", split.by = "hash.ID", label=TRUE)
DimPlot(Lung_Bone.singlet, reduction = "umap", group.by = "seurat_clusters", split.by = "hash.ID", label=TRUE) + NoLegend()

#Subset clusters
Lung_Bone.singlet.sc <- subset(Lung_Bone.singlet, idents = c("0", "1", "2", "3", "4", "5", "6", "7", "8"))

#Re-run dimensonality reduction 

Lung_Bone.singlet.sc<-RunPCA(Lung_Bone.singlet.sc, verbose = FALSE) 
ElbowPlot(Lung_Bone.singlet.sc)
Lung_Bone.singlet.sc <- RunUMAP(Lung_Bone.singlet.sc, dims = 1:15, verbose = FALSE)
Lung_Bone.singlet.sc <- FindNeighbors(Lung_Bone.singlet.sc, dims = 1:15, verbose = FALSE)
Lung_Bone.singlet.sc <- FindClusters(Lung_Bone.singlet.sc, verbose = TRUE)




library(ggplot2)
library(viridis)
library(RColorBrewer)



#################Figure 5A###########################3

umap<-DimPlot(Lung_Bone.singlet.sc, 
              reduction = "umap", 
              group.by = "seurat_clusters", 
              split.by = "hash.ID", 
              label = FALSE) + 
  scale_color_manual(values = c("0" = "#E41A1C", "1" = "#377EB8", "2" = "#4DAF4A", 
                                "3" = "#984EA3", "4" = "#FF7F00", "5" = "#A65628", 
                                "6" = "#FF1493", "7" = "#E7298A","8"="#A64613")) +  # Cluster 6 is bright pink
  theme_minimal(base_size = 14) +
  theme(
    axis.text = element_text(size = 12),  
    axis.title = element_text(size = 14),  
    legend.position = "right",  
    panel.grid = element_blank()  
  )

ggsave("UMAP.svg", plot = umap, width = 6, height = 4, units = "in", dpi = 300)
saveRDS(Lung_Bone.singlet.sc, file = "Lung_Bone_Singlet_sc.rds")
Lung_Bone.singlet.sc <- readRDS("Lung_Bone_singlet_sc.rds")
library(Seurat)
#Find Markers
Lung_Bone.singlet.markers <- FindAllMarkers(Lung_Bone.singlet.sc, only.pos = FALSE, min.pct = 0.25, logfc.threshold = 0.25)

Lung_Bone.singlet.markers %>%
  group_by(cluster) %>%
  slice_max(n = 2, order_by = avg_log2FC)
head(Lung_Bone.singlet.markers)

top50_deg <- FindMarkers(object = Lung_Bone.singlet.sc.PRF, 
                         ident.1 = "6", 
                         min.pct = 0.25, 
                         logfc.threshold = 0.25) %>% 
  arrange(desc(avg_log2FC)) %>% 
  head(50)
head(top50_deg)head(top50_deg)Lung_Bone.singlet.sc.PRF

######################Fig S4B##########################3
Lung_Bone.singlet.markers %>%Lung_Lung_Bone.singlet.markersBone.singlet.markers %>%
  group_by(cluster) %>%
  top_n(n = 5, wt = avg_log2FC) -> Ltop5
DoHeatmap(Lung_Bone.singlet.sc, features = Ltop5$gene)

Lung_Bone.singlet.markers %>%
  group_by(cluster) %>%
  top_n(n = 10, wt = avg_log2FC) -> Ltop10
DoHeatmap(Lung_Bone.singlet.sc, features = Ltop10$gene)+theme(text = element_text(size=5))

#################Figure 5B###########################3
Lung_Bone.singlet.sc.PRF <- subset(Lung_Bone.singlet.sc, subset = hash.ID == "PRF-bone")
Lung_Bone.singlet.marker.PRFB <- FindAllMarkers(Lung_Bone.singlet.sc.PRF, only.pos = FALSE)

Lung_Bone.singlet.sc.PRFL <- subset(Lung_Bone.singlet.sc, subset = hash.ID == "PRF-lung")
Lung_Bone.singlet.markers.PRFL <- FindAllMarkers(Lung_Bone.singlet.sc.PRFL, only.pos = FALSE)

Lung_Bone.singlet.sc.WTL <- subset(Lung_Bone.singlet.sc, subset = hash.ID == "WT-lung")
Lung_Bone.singlet.markers.WTL <- FindAllMarkers(Lung_Bone.singlet.sc.WTL, only.pos = FALSE)

Bone<-VlnPlot(Lung_Bone.singlet.sc.PRF, features = c("Spp1"), group.by = "seurat_clusters", pt.size = 0) +
  theme_minimal(base_size = 14) + 
  scale_fill_npg()+ # Use minimal theme with base font size
  theme(
    axis.text = element_text(size = 12),  # Customize axis text size
    axis.title = element_text(size = 14),  # Customize axis title size
    legend.position = "none",  # Optional: Remove the legend if not needed
    panel.grid = element_blank()  # Removes grid lines
  )
ggsave("Bone.svg", plot = Bone, width = 6, height = 4, units = "in", dpi = 300)

PrfLung<-VlnPlot(Lung_Bone.singlet.sc.PRFL, features = c("Spp1"), group.by = "seurat_clusters", pt.size = 0) +
  theme_minimal(base_size = 14) + 
  scale_fill_npg()+ # Use minimal theme with base font size
  theme(
    axis.text = element_text(size = 12),  # Customize axis text size
    axis.title = element_text(size = 14),  # Customize axis title size
    legend.position = "none",  # Optional: Remove the legend if not needed
    panel.grid = element_blank()  # Removes grid lines
  )
ggsave("PrfLung.svg", plot = PrfLung, width = 6, height = 4, units = "in", dpi = 300)

WTLung<-VlnPlot(Lung_Bone.singlet.sc.WTL, features = c("Spp1"), group.by = "seurat_clusters", pt.size = 0) +
  theme_minimal(base_size = 14) + 
  scale_fill_npg()+ # Use minimal theme with base font size
  theme(
    axis.text = element_text(size = 12),  # Customize axis text size
    axis.title = element_text(size = 14),  # Customize axis title size
    legend.position = "none",  # Optional: Remove the legend if not needed
    panel.grid = element_blank()  # Removes grid lines
  )
ggsave("WTLung.svg", plot = WTLung, width = 6, height = 4, units = "in", dpi = 300)

#################Figure S4A###########################3

# Extract cluster information
cluster_counts_Prf <- table(Lung_Bone.singlet.sc.PRF$seurat_clusters)

# Get number of cells in cluster 7
cluster_7_count_Prf <- cluster_counts_Prf["7"]

# Get total number of cells
total_cells_Prf <- sum(cluster_counts_Prf)

# Create a data frame for plotting
pie_data <- data.frame(
  Cluster = c("Cluster 7", "Other Clusters"),
  Count = c(cluster_7_count_Prf, total_cells_Prf - cluster_7_count_Prf)
)

Prfpie <- ggplot(pie_data, aes(x = "", y = Count, fill = Cluster)) +
  geom_bar(stat = "identity", width = 1) +
  coord_polar("y", start = 0) + 
  theme_void() +  # Clean plot style
  scale_fill_manual(values = c("#E69F00", "#56B4E9")) +  # Customize colors
  theme(legend.title = element_blank()) + 
  labs(title = "Proportion of Cells in Cluster 7")

ggsave("Prfpie.svg", plot = Prfpie, width = 6, height = 4, units = "in", dpi = 300)




# Extract cluster information
cluster_counts_PrfL <- table(Lung_Bone.singlet.sc.PRFL$seurat_clusters)

# Get number of cells in cluster 7
cluster_7_count_PrfL <- cluster_counts_PrfL["7"]

# Get total number of cells
total_cells_PrfL <- sum(cluster_counts_PrfL)

# Create a data frame for plotting
pie_data_prfL <- data.frame(
  Cluster = c("Cluster 7", "Other Clusters"),
  Count = c(cluster_7_count_PrfL, total_cells_PrfL - cluster_7_count_PrfL)
)

PrfpieL <- ggplot(pie_data_prfL, aes(x = "", y = Count, fill = Cluster)) +
  geom_bar(stat = "identity", width = 1) +
  coord_polar("y", start = 0) + 
  theme_void() +  # Clean plot style
  scale_fill_manual(values = c("#E69F00", "#56B4E9")) +  # Customize colors
  theme(legend.title = element_blank()) + 
  labs(title = "Proportion of Cells in Cluster 7")

ggsave("PrfpieL.svg", plot = PrfpieL, width = 6, height = 4, units = "in", dpi = 300)



# Extract cluster information
cluster_counts_WT <- table(Lung_Bone.singlet.sc.WTL$seurat_clusters)

# Get number of cells in cluster 7
cluster_7_count_WT <- cluster_counts_WT["7"]

# Get total number of cells
total_cells_WT <- sum(cluster_counts_WT)

# Create a data frame for plotting
pie_data_WT <- data.frame(
  Cluster = c("Cluster 7", "Other Clusters"),
  Count = c(cluster_7_count_WT, total_cells_WT - cluster_7_count_WT)
)

WTpie <- ggplot(pie_data_WT, aes(x = "", y = Count, fill = Cluster)) +
  geom_bar(stat = "identity", width = 1) +
  coord_polar("y", start = 0) + 
  theme_void() +  # Clean plot style
  scale_fill_manual(values = c("#E69F00", "#56B4E9")) +  # Customize colors
  theme(legend.title = element_blank()) + 
  labs(title = "Proportion of Cells in Cluster 7")

ggsave("WTpie.svg", plot = WTpie, width = 6, height = 4, units = "in", dpi = 300)






