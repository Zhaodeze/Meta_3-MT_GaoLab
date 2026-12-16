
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
####  Fig4 C  ######################
####################################


lim <- max(abs(Cell_Supernatant$log2FC), na.rm = TRUE)
ggplot(Cell_Supernatant, aes(x = Metabolite, y = NAME, fill = log2FC)) +
  geom_tile(width = 0.92, height = 0.92, color = "white", linewidth = 0.6) +
  geom_text(aes(label = lab, color = txt_col), size = 4, fontface = "bold") +
  scale_color_identity() +
  geom_text(
    aes(label = Star),
    position = position_nudge(x = 0.30, y = -0.30),
    size = 5,
    fontface = "bold",
    inherit.aes = TRUE) +
  scale_fill_gradient2(
    low = "#2b6cb0",
    mid = "#f7fafc",
    high = "#c53030",
    midpoint = 0,
    limits = c(-lim, lim),
    oob = scales::squish,
    name = "log2(Case/Ctrl)") +
  scale_x_discrete(limits = c("3OMD","3MT")) +
  scale_y_discrete(limits = c("Hepa1-6oe","B16sh","MC38sh")) +
  coord_flip()+
  theme_clean_xy
