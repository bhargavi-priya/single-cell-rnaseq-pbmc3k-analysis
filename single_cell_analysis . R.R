library(Seurat)
library(dplyr)
library(patchwork)
library(ggplot2)

setwd("C:/Users/bhargavi/Downloads/single cell_project")

# Load PBMC 3K dataset
pbmc.data <- Read10X(data.dir = "data/")

# Create Seurat object
pbmc <- CreateSeuratObject(
  counts = pbmc.data,
  project = "PBMC3K",
  min.cells = 3,
  min.features = 200
)

# Calculate mitochondrial gene percentage
pbmc[["percent.mt"]] <- PercentageFeatureSet(
  pbmc,
  pattern = "^MT-"
)

# Quality Control plots
VlnPlot(
  pbmc,
  features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
  ncol = 3
)

ggsave(
  filename = "QC_plot.png",
  width = 10,
  height = 5
)

# Filter cells
pbmc <- subset(
  pbmc,
  subset = nFeature_RNA > 200 &
    nFeature_RNA < 2500 &
    percent.mt < 5
)

# Normalize data
pbmc <- NormalizeData(
  pbmc,
  normalization.method = "LogNormalize",
  scale.factor = 10000
)

# Find highly variable genes
pbmc <- FindVariableFeatures(
  pbmc,
  selection.method = "vst",
  nfeatures = 2000
)

VariableFeaturePlot(pbmc)

ggsave(
  filename = "Variable_Features_Plot.png",
  width = 8,
  height = 6
)

# Scale data
all.genes <- rownames(pbmc)

pbmc <- ScaleData(
  pbmc,
  features = all.genes
)

# Run PCA
pbmc <- RunPCA(
  pbmc,
  features = VariableFeatures(object = pbmc)
)

DimPlot(
  pbmc,
  reduction = "pca"
)

ggsave(
  filename = "PCA_plot.png",
  width = 8,
  height = 6
)

# Determine PCs
ElbowPlot(pbmc)

ggsave(
  filename = "ElbowPlot.png",
  width = 8,
  height = 6
)

# Clustering
pbmc <- FindNeighbors(
  pbmc,
  dims = 1:10
)

pbmc <- FindClusters(
  pbmc,
  resolution = 0.5
)

# UMAP visualization
pbmc <- RunUMAP(
  pbmc,
  dims = 1:10
)

DimPlot(
  pbmc,
  reduction = "umap",
  label = TRUE
)

ggsave(
  filename = "UMAP_clusters.png",
  width = 8,
  height = 6
)

# Marker gene identification
markers <- FindAllMarkers(
  pbmc,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

head(markers)

# Top 10 markers per cluster
top10 <- markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10)

# Heatmap
DoHeatmap(
  pbmc,
  features = top10$gene
) + NoLegend()

ggsave(
  filename = "Heatmap.png",
  width = 12,
  height = 10
)

# Save marker genes
write.csv(
  markers,
  "Marker_Genes.csv"
)

# Save Seurat object
saveRDS(
  pbmc,
  file = "pbmc_seurat.rds"
)