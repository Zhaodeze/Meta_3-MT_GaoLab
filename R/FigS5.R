####################################
####  FigS5    #####################
####################################
rm(list = ls())

####################################
####  FigS5A   #####################
####################################


p <- DimPlot(MouseKO,reduction = "umap",group.by = "cd8_merged_subgroup",pt.size = 0.5,cols = Colors)
p$layers[[1]]$aes_params$alpha <- 1
p +labs(title = "Inhouse cohort Landscape") +
  theme_minimal(base_size = 12) +
  theme(axis.title = element_blank(),axis.text = element_blank(),axis.ticks = element_blank(),
        panel.grid = element_blank(),plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        legend.title = element_blank(),legend.text = element_text(size = 9),legend.position = "bottom") +
  coord_fixed()


####################################
####  FigS5B   #####################
####################################

DefaultAssay(MouseKO) <- "RNA"

MouseKO[["RNA"]] <- JoinLayers(MouseKO[["RNA"]])

table(MouseKO$Group)
MouseKO_IgG <- subset(MouseKO,Group=="IgG")
MouseKO_PD1 <- subset(MouseKO,Group=="PD1")
MouseKO_Tol <- subset(MouseKO,Group=="Tol")
MouseKO_TolPD1 <- subset(MouseKO,Group=="TolPD1")

data <- GetAssayData(MouseKO_IgG, assay = "RNA", layer = "counts")
data <- GetAssayData(MouseKO_PD1, assay = "RNA", layer = "counts")
data <- GetAssayData(MouseKO_Tol, assay = "RNA", layer = "counts")
data <- GetAssayData(MouseKO_TolPD1, assay = "RNA", layer = "counts")

gene_annotation <- data.frame(
  gene_short_name = rownames(data),
  row.names = rownames(data))
gene_annotation <- gene_annotation %>%
  as.data.frame()
cds <- new_cell_data_set(
  expression_data = data,
  cell_metadata = MouseKO_TolPD1@meta.data,
  gene_metadata = gene_annotation)
umap_coords <- Embeddings(MouseKO, reduction = "umap")
umap_coords <- umap_coords[colnames(cds), ]
reducedDims(cds)$UMAP <- umap_coords
cds <- cluster_cells( cds,reduction_method = "UMAP")
cds <- learn_graph( cds,use_partition = TRUE,close_loop = FALSE)
root_cells <- colnames(cds)[colData(cds)$cd8_merged_subgroup == "Ccr7_CD8"]
cds <- order_cells(cds,root_cells = root_cells)
cds <- order_cells(cds,root_cells = root_cells)
p1 <- plot_cells(cds,color_cells_by = "pseudotime",label_groups_by_cluster = FALSE,label_leaves = TRUE,label_branch_points = TRUE,label_roots = TRUE)

