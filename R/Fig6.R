
rm(list = ls())
####################################
####  Fig6    ######################
####################################


####################################
####  Fig6B   ######################
####################################
ggplot() +
  geom_segment(data = ClinicTrials_Outcomes,
               aes(x = Start, xend = End,
                   y = Patient, yend = Patient, color = Outcome_RECIST1.1),linewidth = 4) +
  scale_color_manual(values = c("PD" = "#cbbea7","PR" = "#88bbbd","SD" = "#bcbdc0")) +
  geom_point(data = ClinicTrials_TimePoints,aes(x = Time, y = Patient, shape = Outcome),size = 3) +
  scale_shape_manual(values =  c("PD" = 16,"PR" = 17,"SD" = 15 )) +
  scale_y_discrete(limits = Order$Patient) + 
  labs(x = "Time (days)", y = "Patient",shape = "Treatment Outcome") +
  theme_minimal(base_size = 14) +
  theme(panel.grid.major.y = element_blank(),panel.grid.minor = element_blank())+
  theme_classic()


####################################
####  Fig6C   ######################
####################################

Order = ClinicTrials_Outcomes%>%arrange(desc(BestChange_RECIST1.1))
ggplot(ClinicTrials_Outcomes, aes(x = Patient, y = BestChange_RECIST1.1, fill = BestOutcome_RECIST1.1)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = c("PD" = "#cbbea7","PR" = "#88bbbd","SD" = "#bcbdc0")) +
  geom_hline(yintercept = 20, linetype = "dashed", color = "#cbbea7")+
  geom_hline(yintercept = -30, linetype = "dashed", color = "#88bbbd")+
  ylim(c(-45, 30)) + 
  scale_x_discrete(limits = Order$Patient) + 
  theme_bw() +
  labs(y = "Change from baseline (%)", x = "Patient ID",title = "") +
  theme(
    panel.grid = element_blank(),
    axis.line.y = element_blank(),
    axis.line.x = element_blank())

####################################
####  Fig6I-F   ####################
####################################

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
####  Fig6J   ######################
####################################

p2 <- DimPlot(obj1, reduction = 'umap',               
              label = F, pt.size = 2 )

pp2 <- DimPlot(obj2, reduction = 'umap',               
               label = F, pt.size = 2 )

obj1 <- subset(obj_cd8_tcr,cells=rownames(obj_cd8_tcr@meta.data[obj_cd8_tcr@meta.data$orig.ident %in% c("S3","S5"),]))

p1 <- vizAPOTC(obj1,                
               legend_sizes = c(1, 10, 50,100),  
               add_legend_background = TRUE,  
               order_clones = TRUE,               
               legend_text_size = 6,  
               legend_position = "bottom right",  
               clonecall="aa",
               extra_filter = NULL,
               repulse = TRUE,               
               verbose = FALSE)

obj2 <- subset(obj_cd8_tcr,cells=rownames(obj_cd8_tcr@meta.data[obj_cd8_tcr@meta.data$orig.ident %in% c("S4","S6"),]))

pp1 <- vizAPOTC(obj2,                
                legend_sizes = c(1, 10, 50,100),  
                add_legend_background = TRUE,  
                order_clones = TRUE,               
                legend_text_size = 6,  
                legend_position = "bottom right",  
                clonecall="aa",
                extra_filter = NULL,
                repulse = TRUE,               
                verbose = FALSE)



