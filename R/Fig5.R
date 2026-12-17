####################################
####  Fig5    ######################
####################################
rm(list = ls())


MouseKO_M <- readRDS('/home/data/user/shenxia/HCC/met_subtype/00_Code_2026/scRNA/MouseKO/MouseKO_merged_annotated_11_celltypes.rds')


MouseKO_CD8 <- subset(MouseKO_M, final_celltype  %in% c("CD8"))
MouseKO_CD8$Group <- sub("_\\d+$", "", MouseKO_CD8$Samples)
####################################
####  Fig5E   ######################
####################################
genes <- c("Arg1", "Arg2")
avg_exp <- AverageExpression(MouseKO_CD8,features = genes,group.by = "Group",assays = "RNA",layer = "data")$RNA
# 
df <- as.data.frame(avg_exp) %>%
  tibble::rownames_to_column("Gene") %>%
  pivot_longer(cols = -Gene,names_to = "Group",values_to = "Expression")

df <- df %>%
  group_by(Gene) %>%
  mutate(Zscore = as.numeric(scale(Expression))) %>%
  ungroup()

ggplot(df, aes(x = Group, y = Gene, fill = Zscore)) +
  geom_tile(color = "white", linewidth = 0.6) +
  scale_fill_gradientn(
    colours = c( "#2166AC","#D1E5F0","#FFFFBF","#FDDBC7","#EF8A62","#EF8A62","#B2182B"),
    values = scales::rescale(c(-1,-0.6,-0.45,0,0.45,0.6,1)),oob = scales::squish) +
  theme_classic() +
  labs(x = NULL, y = NULL, fill = "Z-score") +
  scale_x_discrete(limits = c("IgG","Tol","PD1","TolPD1")) +
  scale_y_discrete(limits = c("Arg2","Arg1")) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text = element_text(color = "black"),
        axis.ticks = element_blank())

####################################
####  Fig5I   ######################
####################################

cluster_ratio <- MouseKO_CD8@meta.data %>%
  group_by( Group, Subtypes) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(Group) %>%
  mutate(Percent = n / sum(n) * 100) %>%
  ungroup()

ggplot(cluster_ratio,aes(x = Group, y = Percent, color = Group)) +
  geom_segment(aes(xend = Group, y = 0, yend = Percent),linewidth = 0.8) +
  geom_point(size = 3) +
  facet_wrap(~Subtypes, scales = "free_y") +
  scale_color_manual(values = c("IgG" = "#999999","Tol" = "#f16652","PD1" = "#5f8fbf","TolPD1" = "#5d1617")) +
  scale_x_discrete(limits = c("IgG", "Tol", "PD1", "TolPD1")) +
  labs(x = NULL, y = "Mean cell proportion (%)") +
  theme_classic() +
  theme(axis.text = element_text(color = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    legend.position = "none")

