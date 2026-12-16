
rm(list = ls())



####################################
####  Fig4 B  ######################
####################################

Tumor_AllCell <- readRDS('/home/data/user/shenxia/HCC/met_subtype/00_Code_2026/scRNA/Merge/Tumor_AllCell_DefineTypes.rds.gz')
Colors <- c(
  "#daa4c0",#B cell
  "#e99c8d",#CD4+ T cell
  "#d19959",#CD8+ T cell
  "#7789b1",#Endothelial
  "#e4b769",#Epithelial
  "#6596ae",#Fibroblast
  "#649d59",#Malignant cell
  "#9f8baf",#Myeloid cell
  "#b62f2e"#NK cell
)
p <- DimPlot( Tumor_AllCell, reduction = "umap",label=F,group.by = "Maintypes",cols = Colors)
p$layers[[1]]$aes_params$alpha <- 0.7
p +
  labs(title = paste0("All cells (N=",ncol(Tumor_AllCell),")")) +
  theme_minimal(base_size = 12) +
  theme(
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    legend.title = element_blank(),
    legend.text = element_text(size = 9),
    legend.position = "bottom"
  ) +
  coord_fixed()
dev.off()

p <- DotPlot(Tumor_AllCell,features = c("COMT"),group.by = "Maintypes",scale = T)#, "MAOA", "MAOB"
df <- p$data
order <- df %>%
  filter(features.plot == "COMT") %>%
  arrange(desc(pct.exp)) %>%
  pull(id)
DotPlot(Tumor_AllCell,features =c("COMT"), group.by = "Maintypes") +
  scale_color_gradientn(colours = c( "grey","#eb5447","#5d1516"),values = scales::rescale(c(-1,2)),
                        limits = c(-1,2),oob = scales::squish) +
  scale_size(range = c(0.1,5)) + theme_bw() +
  scale_y_discrete(limits = order)+
  theme(panel.grid = element_blank())+
  RotatedAxis()

####################################
####  FigS4B  ######################
####################################

Tumor_AllCell_MM <- readRDS("/home/data/user/shenxia/HCC/met_subtype/00_Code_2026/scRNA/Mouse/Mouse_Tumor_AllCell.rds.gz")
Colors <- c(
  "#daa4c0",#B cell
  "#e99c8d",#CD4+ T cell
  "#d19959",#CD8+ T cell
  "#7789b1",#Endothelial
  "#e4b769",#Epithelial
  "#6596ae",#Fibroblast
  "#649d59",#Malignant cell
  "#9f8baf",#Myeloid cell
  "#b62f2e"#NK cell
  # "#d0717f",#Plasma cell
  # "#a26796",#Mast cell
)
DimPlot(Tumor_AllCell_MM,group.by = "Maintypes",label = TRUE,pt.size = 0.001,cols = Colors,raster=FALSE)
pdf("/home/data/user/shenxia/HCC/met_subtype/00_Code_2026/scRNA/Fig/Dimplot_AllCell_Mouse.pdf",width = 8, height = 8)
p <- DimPlot( Tumor_AllCell_MM, reduction = "umap",pt.size = 0.0001,label=F,group.by = "Maintypes",cols = Colors,raster=F)
p$layers[[1]]$aes_params$alpha <- 0.7
p +
  labs(title = paste0("All cells (N=",ncol(Tumor_AllCell_MM),")")) +
  theme_minimal(base_size = 12) +
  theme(
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    legend.title = element_blank(),
    legend.text = element_text(size = 9),
    legend.position = "bottom"
  ) +
  coord_fixed()
dev.off()
p <- DotPlot(Tumor_AllCell_MM,features = c("Comt"),group.by = "Maintypes",scale = T)
df <- p$data
order <- df %>%
  filter(features.plot == "Comt") %>%
  arrange(desc(pct.exp)) %>%
  pull(id)%>%as.character()

DotPlot(Tumor_AllCell_MM,features =c("Comt"), group.by = "Maintypes") +
  scale_color_gradientn(colours = c( "grey","#eb5447","#5d1516"),values = scales::rescale(c(-1,2)),
                        limits = c(-1,2),oob = scales::squish) +
  scale_size(range = c(0.1,5)) + theme_bw() +
  scale_y_discrete(limits = order)+
  theme(panel.grid = element_blank())+
  RotatedAxis()
