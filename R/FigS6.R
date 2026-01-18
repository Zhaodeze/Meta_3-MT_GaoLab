####################################
####  FigS6 Prepare  ###############
####################################
rm(list = ls())
library(Seurat);library(SingleR);library(SingleCellExperiment);library(celldex);library(harmony);
####################################
####  FigS6AB  #####################
####################################

Idents(object = seurat_obj) <- "cell_type"
type <- "cell_type"
cell_num <- table(seurat_obj@meta.data[, type])
cell_cols <- Colors[1:length(cell_num)]
names(cell_cols) <- names(cell_num)

p2 <- DimPlot(seurat_obj, reduction = "umap", label=TRUE,
              group.by = type, cols = cell_cols,
              split.by = NULL,raster=FALSE)+
  labs(x = "umap_1",y = "umap_2",title = "")
ggsave(filename="cell_type.umap.pdf", plot = p2, width=9, height=7)
####################################
####  FigS6C   #####################
####################################

data <- GetAssayData(seurat_obj, assay = 'RNA', slot = 'counts') 
cell_metadata <- seurat_obj@meta.data 
gene_annotation <- data.frame(gene_short_name = rownames(data)) 
rownames(gene_annotation) <- rownames(data) 
cds <- new_cell_data_set(data,
                         cell_metadata = cell_metadata, 
                         gene_metadata = gene_annotation)

cds <- preprocess_cds(cds, num_dim = 50)
cds <- reduce_dimension(cds)
cds <- cluster_cells(cds)
cds <- learn_graph(cds)
cds <- order_cells(cds) 

p <- plot_cells(cds, color_cells_by = "pseudotime", 
                label_cell_groups = FALSE, label_leaves = FALSE, 
                label_branch_points = FALSE) 
ggsave("monocle3.Trajectory_Pseudotime.pdf", plot = p, width = 8, height = 6)
