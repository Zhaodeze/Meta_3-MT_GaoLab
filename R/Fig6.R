####################################
####  Fig6 Prepare  ################
####################################
rm(list = ls())
library(Seurat);library(SingleR);library(SingleCellExperiment);library(celldex);library(harmony);

####################################
####  Fig6E    #####################
####################################

exp <- data.frame(seurat_obj@assays$RNA@data)
exp <- exp[c("Arg1","Arg2"),]
metaData <- seurat_obj@meta.data
metaData$ID <- rownames(metaData)
metaData <-as.data.frame(metaData[, c("ID","orig.ident")])
metaData <- metaData[,-3]
exp2 <- data.frame(t(exp))
exp2$ID <- rownames(exp2)
exp2 <-  inner_join(exp2, metaData, by = "ID")

exp3 <- exp2 %>%
  group_by(orig.ident) %>%
  summarise(
    Avg_arg1 = mean(Arg1, na.rm = TRUE),
    Avg_arg2 = mean(Arg2, na.rm = TRUE),
    .groups = 'drop'
  )
exp3 <- data.frame(exp3)
rownames(exp3) <- exp3$orig.ident
exp3 <- exp3[,c("Avg_arg1","Avg_arg2")]
exp3 <- data.frame(t(exp3))
rownames(exp3) <- c("Arg1","Arg2")

p3 <- Heatmap(exp3,
              name='Score',
              cluster_rows = FALSE,
              col = colorRampPalette(colors = brewer.pal(8,'RdYlBu') %>% rev())(70),
              color_space = "RGB",
              cluster_columns = F,
              border = T,
              row_order=NULL,
              row_names_side = 'right',
              column_order=NULL,
              show_column_names = T,
              row_names_gp = gpar(fontsize = 8),
              gap = unit(4, "mm"),
              column_title = NULL,
              column_title_gp = gpar(fontsize = 10),
              row_title_gp = gpar(fontsize=10),
              show_heatmap_legend = TRUE,
              heatmap_legend_param=list(labels_gp = gpar(fontsize = 10),
                                        title_gp = gpar(fontsize = 10, fontface = "bold")))
pdf(file="Heatmap.pdf", width=7, height=3.5)
print(p3)
dev.off()

####################################
####  Fig6G    #####################
####################################
plot_data <- seurat_obj@meta.data %>%
  group_by(Patient, orig.ident) %>%
  summarise(
    count = sum(cell_type == "CD8T"),
    total = n(),
    proportion = count / total * 100
  ) %>%
  rename(group = orig.ident)

p <- ggplot(plot_data, aes(x = group, y = proportion, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.4, width = 0.5) +
  geom_jitter(width = 0.15, size = 3, shape = 21, color = "black") +
  scale_fill_manual(values = c("#619CFF", "#00BA38", "#F8766D", "#E76BF3")) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    legend.position = "none",
    axis.text = element_text(size = 12, color = "black"),
    axis.title = element_text(size = 14)
  )
p

####################################
####  Fig6I    #####################
####################################
metadata = seurat_obj@meta.data
cell_count_sample <- as.data.frame(table(metadata[, c("cell_type","orig.ident","Patient")]))
cell_count_sample <- subset(cell_count_sample, cell_count_sample$Freq > 0)
cell_count_sample <- cell_count_sample %>%
  group_by(Patient) %>%
  mutate(
    Total_Patient = sum(Freq),  
  ) %>%
  ungroup()

result_data <- data.frame()
for (cell_type in unique(seurat_obj$cell_type)) {
  data <- cell_count_sample[cell_count_sample$cell_type %in% cell_type,]
  data$perc <- (data$Freq / data$Total_Patient) * 100
  
  for (orig.ident in unique(data$orig.ident)) {
    data2 <- data[data$orig.ident %in% orig.ident,]
    mean <- mean(data2$perc)
    result_data <- rbind(result_data, data.frame(cell_type=cell_type,orig.ident=orig.ident,mean=mean))
  }
}

for (cell_type in unique(result_data$cell_type)) {
  df <- result_data[result_data$cell_type %in% cell_type,]
  df[["orig.ident" ]] <- factor(df[["orig.ident"]])
  n_groups <- nlevels(df[["orig.ident" ]])
  color_palette <- c("#82B446", "#FCED82", "#3C77AF","#FB8072")
  
  p <- ggdotchart(df, 
                  x="orig.ident", 
                  y="mean", 
                  color = "orig.ident",
                  group = "orig.ident",           
                  legend = "top",     
                  add = "segments",   
                  rotate = F,      
                  dot.size = 9,        
                  label = round(df$mean),   
                  font.label = list(color="black",size=8, vjust=0.5),  
                  ggtheme = theme_pubr())+  
    scale_color_manual(values = color_palette)+  
    labs(title = cell_type)+ 
    ylab("Cell fraction(%)")+
    xlab("")+
    theme(
      legend.position = "none",
      axis.text = element_text(size = 10),
      axis.title = element_text(size = 12,face = "bold"),  
      axis.title.y = element_text(face = "bold", size = 12, color = "black"),
      plot.title = element_text(size = 16, hjust = 0.5, face = "bold"),  
    )
  
  for (i in 1:n_groups) {
    p <- p + 
      annotate("rect",
               xmin = i - 0.45,
               xmax = i + 0.45,
               ymin = 0,
               ymax = max(df[["mean"]]) * 1.1,
               alpha = 0.1,
               fill = color_palette[i])
  }
  
  print(p)
  ggsave(filename=paste("Cell.fraction",cell_type,".pdf"), plot=p, width=6, height=5)
}
