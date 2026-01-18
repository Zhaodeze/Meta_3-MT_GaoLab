####################################
####  Fig7 Prepare  ################
####################################
rm(list = ls())
library(ggplot2);library(dplyr);library(magrittr);library(tidyr);
library(changepoint);library(ggplot2);library(ggh4x);library(patchwork);
#Fig7A    Plasma_3MT
#Fig7B-H  Clinic_Tumor_Change,Clinic_3MT_Change,Clinic_CD8_Change

load("/home/data/user/shenxia/HCC/met_subtype/0_New_results/Fig7/Fig7_All_DataMatrix.Rdata")

####################################
####  FigS7 A ######################
####################################
HCC_data <- Plasma_3MT %>% filter(Group %in% c("HCC"))
N_data <- Plasma_3MT %>% filter(Group %in% c("Normal"))
cp <- cpt.meanvar(sort(N_data$Meta_3MT),method = "PELT",penalty = "MBIC")
Changepoint  <-  tail(sort(N_data$Meta_3MT)[cp@cpts], 2)[1]
df_plot <- rbind(
  data.frame(value = N_data$Meta_3MT_scale, Group = "Normal"),
  data.frame(value = HCC_data$Meta_3MT_scale, Group = "HCC"))
ggplot(df_plot, aes(x = value, fill = Group)) +geom_density(alpha = 0.35) +
  geom_vline(xintercept = log10(Changepoint), linetype = "dashed", color = "red")+
  annotate("text", x = log10(Changepoint)+0.1, y = 6, label =paste0("Threshold=",Changepoint) , hjust = 0, size = 4, color = "red") +
  geom_jitter(data = filter(df_plot, Group == "Normal"),aes(x = value, y =3),
              width = 0, height = 2, alpha = 0.6, color = "grey70", size = 2) +
  scale_fill_manual(values = c("Normal" = "grey70","HCC" = "#d95f02")) +
  scale_x_continuous(breaks = log10(c(0.5, 1, 2, 5, 10)),labels = c("0.5", "1", "2", "5", "10"))+
  labs(x = "Plasma 3-MT",y = "Density",title = "Reference distribution of plasma 3-MT") +
  theme_classic()

####################################
####  FigS7 B-H ####################
####################################
p1 <- ggplot(Clinic_Tumor_Change,
             aes(x = Time, y = Value,
                 group = PatientID,
                 color = PatientID)) +
  geom_hline(yintercept = 0, linewidth = 0.6) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  facet_wrap(~ Group, scales = "free_y",axes = "all") +
  coord_cartesian(ylim = c(0, NA)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.3))) +
  labs(title = "Tumor trajectories") +
  theme_clean_xy +
  theme(legend.position = "none")

p2 <- ggplot(Clinic_3MT_Change,
             aes(x = Time, y = Mean, group = Group)) +
  geom_hline(yintercept = 0, linewidth = 0.6) +
  geom_line(linewidth = 1, color = "grey40") +
  geom_point(size = 2, color = "red") +
  geom_errorbar(
    aes(ymin = pmax(0, Mean - SEM),
        ymax = Mean + SEM),
    width = 0.15,
    color = "pink"
  ) +
  facet_wrap(~ Group, scales = "free_y",axes = "all") +
  scale_y_continuous(limits = c(0, NA), expand = c(0, 0)) +
  labs(title = "3MT") +
  theme_clean_xy

p3 <- ggplot(Clinic_CD8_Change,
             aes(x = Time, y = Value, group = PatientID)) +
  geom_hline(yintercept = 0, linewidth = 0.6) +
  geom_line(linewidth = 1, color = "grey") +
  geom_point(size = 2, color = "darkblue") +
  facet_wrap(~ PatientID, scales = "free_y",axes = "all") +
  coord_cartesian(ylim = c(0, NA)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.3))) +
  labs(title = "CD8 trajectories") +
  theme_clean_xy
final_plot <- p1 | p2 | p3

####################################
####  FigS7 I ######################
####################################
p2 <- DimPlot(seurat_obj, reduction = "umap", label=TRUE,
              group.by = type, cols = cell_cols,
              pt.size = 0.8,
              split.by = NULL,raster=FALSE)+
  labs(x = "umap_1",y = "umap_2",title = "")


####################################
####  FigS7 J ######################
####################################

p2 <- DimPlot(obj3, reduction = 'umap',               
              label = F, pt.size = 2 )

pp2 <- DimPlot(obj4, reduction = 'umap',               
               label = F, pt.size = 2 )

####################################
####  FigS7 K ######################
####################################

obj3 <- subset(obj_cd8_tcr,cells=rownames(obj_cd8_tcr@meta.data[obj_cd8_tcr@meta.data$orig.ident %in% c("S1","S7","S9","S11"),]))

p1 <- vizAPOTC(obj3,                
               legend_sizes = c(1, 10, 50,100),  
               add_legend_background = TRUE,  
               order_clones = TRUE,               
               legend_text_size = 6,  
               legend_position = "bottom right",  
               clonecall="aa",
               extra_filter = NULL,
               repulse = TRUE,               
               verbose = FALSE)

obj4 <- subset(obj_cd8_tcr,cells=rownames(obj_cd8_tcr@meta.data[obj_cd8_tcr@meta.data$orig.ident %in% c("S2","S8","S10","S12"),]))

pp1 <- vizAPOTC(obj4,                
                legend_sizes = c(1, 10, 50,100),  
                add_legend_background = TRUE,  
                order_clones = TRUE,               
                legend_text_size = 6,  
                legend_position = "bottom right",  
                clonecall="aa",
                extra_filter = NULL,
                repulse = TRUE,              
                verbose = FALSE)


