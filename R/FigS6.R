
rm(list = ls())
####################################
####  FigS6    #####################
####################################

####################################
####  FigS6A   #####################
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
####  FigS6B-I   ###################
####################################


Clinic_CD8_Change <-data.table::fread("/home/data/user/shenxia/HCC/met_subtype/00_Code_2026/Data/Clinic_CD8_Change_0822.csv", header = TRUE)%>%
  as.data.frame()%>%
  mutate(Group = sub("^([A-Z][0-9]+)[a-z]?$", "\\1", PatientID),
         Subgroup = sub(".*([a-z])$", "\\1", PatientID))

df_long_CD8 <- Clinic_CD8_Change %>%
  pivot_longer(
    cols = c(Pre, F1, F2, F3, F4, F5, F6),
    names_to = "Time",
    values_to = "Value")%>%
  filter(!is.na(Value))%>%
  mutate(Time = factor(Time, levels = c("Pre", "F1", "F2", "F3", "F4", "F5", "F6")))

p3 <- ggplot(df_long_CD8, aes(Time, Value, group = PatientID)) +
  geom_line(linewidth = 1, color = "grey") +
  geom_point(size = 2, color = "darkblue") +
  facet_wrap(~PatientID, scales = "free") +
  coord_cartesian(ylim = c(0, NA)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.3))) +
  labs(title = "CD8 trajectories") +
  theme_clean_xy


Clinic_3MT_Change <-data.table::fread("/home/data/user/shenxia/HCC/met_subtype/00_Code_2026/Data/Clinic_3MT_Change_1008.csv", header = TRUE)%>%
  as.data.frame()%>%
  mutate(Group = sub("^([A-Z][0-9]+)[a-z]?$", "\\1", PatientID),
         Subgroup = sub(".*([a-z])$", "\\1", PatientID))

df_long_3MT <- Clinic_3MT_Change %>%
  pivot_longer(
    cols = c(Pre,  F1, F2, F3, F4, F5, F6),
    names_to = "Time",
    values_to = "Value")%>%
  filter(!is.na(Value))

df_summary_3MT <- df_long_3MT %>%
  group_by(Group, Time) %>%
  summarise(
    Mean = mean(Value, na.rm = TRUE),
    SEM  = sd(Value, na.rm = TRUE)/sqrt(n()),
    .groups = "drop")%>%
  mutate(Time = factor(Time,levels = c("Pre", "F1", "F2", "F3", "F4", "F5", "F6")))

p2 <- ggplot(df_summary_3MT,aes(x = Time, y = Mean, group = Group)) +
  geom_hline(yintercept = 0, linewidth = 0.6) +
  geom_line(linewidth = 1, color = "grey40") +
  geom_point(size = 2, color = "red") +
  geom_errorbar(aes(ymin = pmax(0, Mean - SEM),ymax = Mean + SEM),width = 0.15,color = "pink") +
  facet_wrap(~ Group, scales = "free") +
  scale_y_continuous(limits = c(0, NA), expand = c(0, 0)) +
  labs(title = "3MT") +
  theme_clean_xy


Clinic_Tumor_Change <-data.table::fread("/home/data/user/shenxia/HCC/met_subtype/00_Code_2026/Data/Clinic_Tumor_Change_0822.csv", header = TRUE)%>%
  as.data.frame()%>%
  mutate(Group = sub("^([A-Z][0-9]+)[a-z]?$", "\\1", PatientID))


df_long_Tumor <- Clinic_Tumor_Change %>%
  pivot_longer(
    cols = c(Pre, F1, F2, F3, F4, F5, F6, F7),
    names_to = "Time",
    values_to = "Value")%>%
  filter(!is.na(Value))%>%
  mutate(Time = factor(Time, levels = c("Pre", "F1", "F2", "F3", "F4", "F5", "F6", "F7")))

p1 <-ggplot(df_long_Tumor,
            aes(x = Time, y = Value,
                group = PatientID,
                color = PatientID)) +
  geom_hline(yintercept = 0, linewidth = 0.6) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  facet_wrap(~ Group, scales = "free") +
  coord_cartesian(ylim = c(0, NA)) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.3))
  ) +
  theme_minimal() +
  theme_clean_xy

final_plot <- p1 / p2 / p3



####################################
####  FigS6J     ###################
####################################

p2 <- DimPlot(seurat_obj, reduction = "umap", label=TRUE,
              group.by = type, cols = cell_cols,
              pt.size = 0.8,
              split.by = NULL,raster=FALSE)+
  labs(x = "umap_1",y = "umap_2",title = "")


####################################
####  FigS6K  ######################
####################################

p2 <- DimPlot(obj3, reduction = 'umap',               
              label = F, pt.size = 2 )

pp2 <- DimPlot(obj4, reduction = 'umap',               
               label = F, pt.size = 2 )

####################################
####  FigS6I  ######################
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




