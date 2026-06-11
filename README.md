# Single-cell RNA-seq PBMC 3K Analysis

## Project Overview
Single-cell RNA-Seq clustering analysis of the PBMC 3K dataset using Seurat.

## Objective
- Perform quality control of single-cell RNA data
- Identify highly variable genes
- Reduce dimensionality using PCA and UMAP
- Cluster cells and identify marker genes
- Visualize immune cell populations

## Tools Used
- R
- Seurat
- dplyr
- ggplot2
- patchwork

## Dataset
PBMC 3K dataset (10x Genomics) containing ~3000 peripheral blood immune cells.

## Workflow
1. Data loading (Read10X)
2. Seurat object creation
3. Quality control (mitochondrial filtering)
4. Normalization
5. Feature selection
6. Scaling
7. PCA analysis
8. Clustering
9. UMAP visualization
10. Marker gene detection

## Results
- Clear identification of immune cell clusters
- Visualization using UMAP
- Marker genes identified for each cluster

## Output Files
- QC_plot.png
- PCA_plot.png
- UMAP_clusters.png
- Heatmap.png
- ElbowPlot.png
- UMAP_clusters,png
- Marker_Genes.csv


## Skills Demonstrated
- scRNA-seq analysis
- Seurat workflow
- Data visualization in R
- Bioinformatics pipeline development

## Author
B.R.Bhargavi Priya
