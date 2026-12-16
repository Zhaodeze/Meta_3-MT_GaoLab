library(ComplexHeatmap)
library(circlize)
library(tibble)
rm(list = ls())
load("/home/data/user/shenxia/HCC/met_subtype/00_Code_2026/Github/Fig1_AllData.Rdata")
######  FigS1A
### Dataprepare
Heat_52 <- dplyr::select(Clinic_52,c("T_ID","M_ID","OS_time"))%>%mutate(
  OverallSurvival = ifelse(!is.na(OS_time),"Yes","No"),
  RNA = ifelse(T_ID  %in% RNA_52_info$ID,"Yes","No"),
  PRO = ifelse(T_ID  %in% Pro_52_info$ID,"Yes","No"),
  Meta = ifelse(M_ID  %in% colnames(Meta_52),"Yes","No")
)%>%dplyr::select(-c(OS_time,M_ID))

Heat_159 <- dplyr::select(Clinic_159,c("T_ID","OS_time"))%>%mutate(
  OverallSurvival = ifelse(!is.na(OS_time),"Yes","No"),
  RNA = ifelse(T_ID  %in% RNA_159_info$ID,"Yes","No"),
  PRO = ifelse(T_ID  %in% Pro_159_info$ID,"Yes","No"),
  Meta = ifelse(T_ID  %in% Clinic_109$T_ID,"Yes","No")
)%>%dplyr::select(-OS_time)

# Heatmap 52
mat <- Heat_52 %>%arrange(OverallSurvival)%>%column_to_rownames("T_ID")
mat <- apply(mat, 2, function(x) ifelse(x == "Yes", 1, 0))
mat <- as.matrix(mat)

Heatmap(mat,
        name = "Status",
        col = c("0" = "grey90","1" = "#3C5488"),
        cluster_rows = FALSE,cluster_columns = FALSE,
        rect_gp = grid::gpar(col = "white"),
        row_names_gp = grid::gpar(fontsize = 10),
        column_names_gp = grid::gpar(fontsize = 12))
dev.off()
# Heatmap 159
mat <- Heat_159 %>%arrange(OverallSurvival)%>%column_to_rownames("T_ID")
mat <- apply(mat, 2, function(x) ifelse(x == "Yes", 1, 0))
mat <- as.matrix(mat)

Heatmap(mat,
        name = "Status",
        col = c("0" = "grey90","1" = "#3C5488"),
        cluster_rows = FALSE,cluster_columns = FALSE,
        rect_gp = grid::gpar(col = "white"),
        row_names_gp = grid::gpar(fontsize = 10),
        column_names_gp = grid::gpar(fontsize = 12))
dev.off()

######  FigS1B
### Dataprepare
load("/home/data/user/shenxia/HCC/met_subtype/00_Code_2026/Github/FigS1_AllData.Rdata")
TCGA_Neuro_TvsN <- purrr::map_dfr(1:length(TCGA_GSEA$Neuro), function(i) {
  GSVA_score <- TCGA_GSEA$Neuro[[i]]
  cohort_name <- TCGA_GSEA$Cohort[i]
  Index <- setdiff(colnames(GSVA_score),c("TCGA_ID","TCGA_id","Type"))
  res <- purrr::map_dfr(Index, function(sub) {
    Data <- GSVA_score %>%
      dplyr::select(TCGA_ID, Type, Value = all_of(sub)) %>%
      filter(!is.na(Value))
    N_Value <- Data$Value[Data$Type == "11"]
    T_Value <- Data$Value[Data$Type != "11"]
    if(length(N_Value) < 2 | length(T_Value) < 2){
      return(tibble(Symbol = sub,Difference = NA,T_mean = mean(T_Value),N_mean = mean(N_Value),Pvalue = NA))}
    tibble(Symbol = sub,Difference = mean(T_Value) - mean(N_Value),
           T_mean = mean(T_Value),N_mean = mean(N_Value),
           Pvalue = wilcox.test(T_Value, N_Value)$p.value)})
  res %>% mutate(FDR = p.adjust(Pvalue, method = "fdr"),Cohort = cohort_name)})

TCGA_Neuro_TvsN_Sig <- TCGA_Neuro_TvsN %>%
  filter(FDR < 0.05 & Difference>0) %>%
  group_by(Symbol) %>%
  summarise(n = n()) %>%
  arrange(desc(n))

percent_df <- TCGA_Neuro_TvsN %>%
  filter(!is.na(FDR), !is.na(Difference)) %>%
  group_by(Symbol) %>%
  summarise(
    total = n(),
    up_n = sum(FDR < 0.05 & Difference > 0),
    down_n = sum(FDR < 0.05 & Difference < 0),
    up_percent = up_n / total,
    down_percent = down_n / total)

plot_df <- TCGA_Neuro_TvsN %>%
  filter(!is.na(Difference), !is.na(Pvalue)) %>%
  mutate(sig = ifelse(FDR < 0.05, "sig", "ns"),logP = -log10(Pvalue))%>%
  left_join(percent_df, by = "Symbol")
Order <-  c("biogenic amine metabolic process","acetylcholine metabolic process","norepinephrine metabolic process",
            "phenylethylamine metabolic process","serotonin metabolic process","GABA metabolic process",
            "choline metabolic process","dopamine metabolic process")
plot_df$Symbol <- factor(plot_df$Symbol,levels = Order)
cohort_order <- filter(plot_df,Symbol=="dopamine metabolic process") %>%
  group_by(Cohort) %>%arrange(Difference) %>% pull(Cohort)%>%rev()
plot_df$Cohort <- factor(plot_df$Cohort, levels = cohort_order)
### Plot
ggplot(plot_df, aes(x = Cohort, y = Symbol)) +
  geom_point(aes(size = logP, fill = Difference),shape = 21, color = "black", stroke = 0) +
  geom_point(data = subset(plot_df, sig == "sig"),aes(size = logP),shape = 21,
             fill = NA,color = "black",stroke = 0.8) +
  scale_fill_gradientn(colours = c( "#5f8fbf", "white", "#b81c26"),
                       values = scales::rescale(c(-0.2, 0, 0.2)),
                       limits = c(-0.2, 0.2),oob = scales::squish) +
  scale_size(range = c(3, 6)) +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1))


######  FigS1C
### Dataprepare
library(patchwork)
get_km_tcga <- function(df, title_name){
  tryCatch({
    if(nrow(df) < 20) stop("Too few samples")
    if(length(unique(df$OS_status)) < 2) stop("Only one survival status")
    df <- df %>% mutate(logValue = Value)
    cut <- surv_cutpoint(df,time = "OS_time",event = "OS_status",variables = "logValue",minprop = 0.1)
    df_cat <- surv_categorize(cut)
    df_cat <- as.data.frame(df_cat)
    if(length(unique(df_cat$logValue)) < 2)
      stop("Cutpoint failed")
    df_cat$Group <- factor(df_cat$logValue, levels = c("low","high"))
    fit <- survfit(Surv(OS_time, OS_status) ~ Group, data = df_cat)
    p <- ggsurvplot(fit,data = df_cat,pval = TRUE,risk.table = FALSE,legend.title = "",
                    legend.labs = c("Low","High"),palette = c("#5f8fbf", "#b81c26"),title = title_name)
    return(p$plot)
  }, error = function(e){
    message("❌ ", title_name, " -> ", e$message)
    return(NULL)})}

plot_TCGA_multiKM <- function(sub){
  plot_list <- purrr::map2(
    TCGA_GSEA$Neuro_Clinic,TCGA_GSEA$Cohort,
    function(Neuro_Clinic, cohort_name){
      if(!(sub %in% colnames(Neuro_Clinic))) return(NULL)
      df <- Neuro_Clinic %>%dplyr::select(TCGA_id, OS_status, OS_time, Value = all_of(sub)) %>%filter(!is.na(Value))%>%
        mutate(OS_time=OS_time/30)
      get_km_tcga(df, cohort_name)})
  plot_list <- plot_list[!sapply(plot_list, is.null)]
  if(length(plot_list) == 0) return(NULL)
  combined <- wrap_plots(plot_list) +plot_annotation(title = sub)
  return(combined)}
### Plot
plot_TCGA_multiKM("dopamine metabolic process")

######  FigS1D&E
p1 <- ggplot(Cor_3MT, aes(x = Tissue_nmol, y = Plasma_nmol  )) +
  geom_point(color = "#cbbfa0", size = 2) +         geom_smooth(method = "lm", color = "#594436") +  stat_cor(method = "pearson") +
  labs(x = "Tissue_nmol", y = "Plasma_nmol", title = "Correlation Tissue and Plasma") +
  theme_classic() +                   
  theme(panel.grid = element_blank(),   
        axis.line = element_line(color = "black", linewidth = 0.8),  
        axis.ticks = element_line(color = "black", linewidth = 0.8), 
        axis.ticks.length = unit(0.25, "cm"),axis.text = element_text(color = "black", size = 12),
        axis.title = element_text(size = 13),plot.title = element_text(hjust = 0.5))

p2 <- ggplot(Cor_3MT, aes(x = Interstitial_fluid_nmol, y = Plasma_nmol  )) +
  geom_point(color = "#cbbfa0", size = 2) + geom_smooth(method = "lm", color = "#594436") +    stat_cor(method = "pearson") +
  labs(x = "Interstitial_fluid_nmol", y = "Plasma_nmol", title = "Correlation Interstitial fluid Tissue and Plasma") +
  theme_classic() +                   
  theme(panel.grid = element_blank(),   
        axis.line = element_line(color = "black", linewidth = 0.8),  
        axis.ticks = element_line(color = "black", linewidth = 0.8), 
        axis.ticks.length = unit(0.25, "cm"),axis.text = element_text(color = "black", size = 12),
        axis.title = element_text(size = 13),plot.title = element_text(hjust = 0.5))
p1 + p2 + patchwork::plot_layout(ncol = 2)


######  FigS1F
colors<-  c(
  "#DC050C", "#FB8072", "#7BAFDE", "#882E72",
  "#B17BA6", "#FF7F00", "#FDB462", "#E7298A", "#E78AC3",
  "#33A02C", "#B2DF8A", "#55A1B1", "#8DD3C7")
Order <- arrange(Mice_3MT,Value)
ggplot(Mice_3MT, aes(x = Value, y = Sample_ID)) +
  geom_point(aes(color = Sample_ID), size = 8) +
  geom_point(aes(color = Sample_ID), size = 10, shape = 21, fill = NA) +
  geom_segment(aes(x = 0, xend = Value, y = Sample_ID, yend = Sample_ID, color = Sample_ID), linewidth = 1) +
  xlim(0, 30)+
  labs(x = "3-MT(nmol/g)", y = "") +
  scale_y_discrete(limits = Order$Sample_ID) +
  scale_color_manual(values = colors) + 
  theme_classic() +
  theme(legend.position = "none",  
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1), 
        axis.line = element_line(color = "black"),
        panel.grid.major = element_line(color = "grey", linewidth = 0.5), 
        panel.grid.minor = element_line(color = "grey", linewidth = 0.25))

######  FigS1L


neg_sig_count <- Immune_Meta_Cor_all %>%
  filter(sig, direction == "neg") %>%
  dplyr::count(Gene, name = "NegSig_n")

df_sig <- Immune_Meta_Cor_all %>% filter(p < 0.05) 
df_nonsig <- Immune_Meta_Cor_all %>% filter(p >= 0.05) 

# PLot
ggplot() +
  geom_point(data = df_nonsig, aes(x = Gene, y = Cancer, size = logp, fill = cor),
             shape = 21, color = "white", stroke = 0.3) +
  geom_point(data = df_sig, aes(x = Gene, y = Cancer, size = logp, fill = cor),
             shape = 21, color = "black", stroke = 0.3) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, name = "Corr") +
  scale_size(range = c(3, 8), name = expression(-log[10](p))) +
  scale_x_discrete(limits = gene_order)  +
  coord_fixed() +
  theme_minimal(base_size = 12) +
  theme(
    panel.border = element_rect(color = "grey30", fill = NA, linewidth = 1),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  )+
  labs(title = "Cor Between 3-MT and Immune28")
