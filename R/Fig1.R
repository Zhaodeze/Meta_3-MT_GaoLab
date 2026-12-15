library(dplyr)
library(purrr)
library(GSVA)
library(survminer)
library(survival)
rm(list = ls())
load("/home/data/user/shenxia/HCC/met_subtype/00_Code_2026/Github/Fig1_AllData.Rdata")
source("/home/data/user/shenxia/HCC/met_subtype/00_Code_2026/Github/00_Functions_used.R")
######  Fig1A
### Dataprepare
### 159
RNA_GSVA_159 <- gsva(plageParam(as.matrix(RNA_159_Expr), NeuroMetaPathway))%>%
  {df <- t(.) %>% as.data.frame();df[] <- lapply(df, as.numeric);
  df$ID<- rownames(df);
  df$Type  <- RNA_159_info$Type[match(df$ID, RNA_159_info$ID)];
  df$Pair <- RNA_159_info$Pair[match(df$ID, RNA_159_info$ID)]%>% as.numeric();
  df <-df%>% dplyr::arrange(Pair);df}

Pro_GSVA_159 <- gsva( plageParam(as.matrix(Pro_159_Expr), NeuroMetaPathway))%>%
  {df <- t(.) %>% as.data.frame();df[] <- lapply(df, as.numeric);
  df$ID<- rownames(df);
  df$Type  <- Pro_159_info$Type[match(df$ID, Pro_159_info$ID)];
  df$Pair <- Pro_159_info$Pair[match(df$ID, Pro_159_info$ID)]%>% as.numeric();
  df <-df%>% dplyr::arrange(Pair);df}

### 52
Pro_52_Expr[is.na(Pro_52_Expr)] <- 0
# unique(RNA_GSVA_52$Pair) %>%length()
RNA_GSVA_52 <- gsva(plageParam(as.matrix(RNA_52_Expr), NeuroMetaPathway))%>%
  {df <- t(.) %>% as.data.frame();df[] <- lapply(df, as.numeric);
  df$ID<- rownames(df);
  df$Type  <- RNA_52_info$Type[match(df$ID, RNA_52_info$ID)];
  df$Pair  <- RNA_52_info$Pair[match(df$ID, RNA_52_info$ID)];
  df <-df%>% dplyr::arrange(Pair);df}

RNA_GSVA_52_T <- filter(RNA_GSVA_52,Type=="T")
Dup_pair <- RNA_GSVA_52_T$Pair[duplicated(RNA_GSVA_52_T$Pair)]
Dup_data <- RNA_GSVA_52_T %>%filter(Pair %in% Dup_pair)%>%arrange(ID)%>%
  group_by(Pair, Type) %>%
  summarise(across(where(is.numeric), mean, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(ID = paste0(Pair, "T1")) %>%
  dplyr::select(ID, Type, Pair, everything())
Non_dup_data <- RNA_GSVA_52_T %>% filter(!Pair %in% Dup_pair)
RNA_GSVA_52_N <- filter(RNA_GSVA_52, Type == "P")
RNA_GSVA_52_M <- bind_rows(Dup_data, Non_dup_data, RNA_GSVA_52_N)


Pro_GSVA_52 <- gsva(plageParam(as.matrix(Pro_52_Expr), NeuroMetaPathway))%>%
  {df <- t(.) %>% as.data.frame();df[] <- lapply(df, as.numeric);
  df$ID<- rownames(df);
  df$Type  <- Pro_52_info$Type[match(df$ID, Pro_52_info$ID)];
  df$Pair <- Pro_52_info$Pair[match(df$ID, Pro_52_info$ID)];
  df <-df%>% dplyr::arrange(Pair);df}

unique(Pro_GSVA_52$Pair) %>%length()

Pro_GSVA_52_T <- filter(Pro_GSVA_52,Type=="T")
Dup_pair <- Pro_GSVA_52_T$Pair[duplicated(Pro_GSVA_52_T$Pair)]
Dup_data <- Pro_GSVA_52_T %>%filter(Pair %in% Dup_pair)%>%arrange(ID)%>%
  group_by(Pair, Type) %>%
  summarise(across(where(is.numeric), mean, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(ID = paste0(Pair, "T1")) %>%
  dplyr::select(ID, Type, Pair, everything())
Non_dup_data <- Pro_GSVA_52_T %>% filter(!Pair %in% Dup_pair)
Pro_GSVA_52_N <- filter(Pro_GSVA_52, Type == "P")
Pro_GSVA_52_M <- bind_rows(Dup_data, Non_dup_data, Pro_GSVA_52_N)

# GSVA_List <- list(
#   RNA_GSVA_159 = RNA_GSVA_159,
#   Pro_GSVA_159 = Pro_GSVA_159,
#   RNA_GSVA_52  = RNA_GSVA_52,
#   Pro_GSVA_52  = Pro_GSVA_52
# )
# 
# purrr::iwalk(GSVA_List, ~ write.csv(
#   .x,
#   file = paste0("/home/data/user/shenxia/HCC/met_subtype/00_Code_2026/Github/DataProcess/", .y, ".csv"),
#   row.names = FALSE
# ))


Index <- setdiff(colnames(RNA_GSVA_159),c("ID","Type","Pair"))
# sub="dopamine metabolic process"
Neuro_TvsN_All <- purrr::map_dfr(Index, function(sub) { 
  #159
  RNA_159 <- RNA_GSVA_159 %>%dplyr::select(ID, Type, Pair, Value = all_of(sub)) %>%
    filter(!is.na(Value)) %>%dplyr::arrange(Type, Pair);
  T_RNA_159 <- RNA_159$Value[RNA_159$Type == "T"];N_RNA_159 <- RNA_159$Value[RNA_159$Type == "P"];
  
  Pro_159 <- Pro_GSVA_159 %>%dplyr::select(ID, Type, Pair, Value = all_of(sub)) %>%
    filter(!is.na(Value)) %>%dplyr::arrange(Type, Pair);
  T_Pro_159 <- Pro_159$Value[Pro_159$Type == "T"];N_Pro_159 <- Pro_159$Value[Pro_159$Type == "P"];
  
  #52
  RNA_52 <- RNA_GSVA_52 %>%dplyr::select(ID, Type, Pair, Value = all_of(sub)) %>%
    filter(!is.na(Value)) %>%dplyr::arrange(Type, Pair);
  T_RNA_52 <- RNA_52$Value[RNA_52$Type == "T"];N_RNA_52 <- RNA_52$Value[RNA_52$Type == "P"];
  
  Pro_52 <- Pro_GSVA_52 %>%dplyr::select(ID, Type, Pair, Value = all_of(sub)) %>%
    filter(!is.na(Value)) %>%dplyr::arrange(Type, Pair);
  T_Pro_52 <- Pro_52$Value[Pro_52$Type == "T"];N_Pro_52 <- Pro_52$Value[Pro_52$Type == "P"];
  
  # Merge
  tibble(Symbol = sub,
         Diff_RNA_159 = mean(T_RNA_159, na.rm = TRUE)-mean(N_RNA_159, na.rm = TRUE),
         Diff_Pro_159 = mean(T_Pro_159, na.rm = TRUE)-mean(N_Pro_159, na.rm = TRUE),
         
         Diff_RNA_52 = mean(T_RNA_52, na.rm = TRUE)-mean(N_RNA_52, na.rm = TRUE),
         Diff_Pro_52 = mean(T_Pro_52, na.rm = TRUE)-mean(N_Pro_52, na.rm = TRUE),
         
         P_RNA_159 = wilcox.test(T_RNA_159, N_RNA_159)$p.value,
         P_Pro_159 = wilcox.test(T_Pro_159, N_Pro_159)$p.value,
         
         P_RNA_52 = wilcox.test(T_RNA_52, N_RNA_52)$p.value,
         P_Pro_52 = wilcox.test(T_Pro_52, N_Pro_52)$p.value)
})%>%
  mutate(FDR_RNA_159 = p.adjust(.$P_RNA_159,method="fdr"),FDR_Pro_159 = p.adjust(.$P_Pro_159,method="fdr"),
         FDR_RNA_52  = p.adjust(.$P_RNA_52 ,method="fdr"),FDR_Pro_52  = p.adjust(.$P_Pro_52 ,method="fdr"))


TvsN_159_Sig <- filter(Neuro_TvsN_All,
                       FDR_RNA_159<0.05  & Diff_RNA_159 >0  &FDR_Pro_159<0.05 &  Diff_Pro_159 >0 &
                       FDR_RNA_52 <0.05  & Diff_RNA_52  >0  &FDR_Pro_52 <0.05 &  Diff_Pro_52  >0  )

df_long <- Neuro_TvsN_All %>%
  dplyr::select(Symbol,
                Diff_RNA_159, Diff_Pro_159, Diff_RNA_52, Diff_Pro_52,
                FDR_RNA_159, FDR_Pro_159, FDR_RNA_52, FDR_Pro_52) %>%
  pivot_longer(
    cols = -Symbol,
    names_to = c(".value", "Group"),
    names_pattern = "(Diff|FDR)_(.*)"
  ) %>%
  mutate(
    logFDR = -log10(FDR),
    logFDR = pmin(logFDR, 50),
    Group = factor(Group, levels = c("RNA_159","Pro_159","RNA_52","Pro_52"))
  )

Order <-  c("biogenic amine metabolic process","acetylcholine metabolic process","norepinephrine metabolic process",
            "phenylethylamine metabolic process","serotonin metabolic process","GABA metabolic process",
            "choline metabolic process","dopamine metabolic process")
df_long$Symbol <- factor(df_long$Symbol,levels = Order)
df_long$Group  <- factor(df_long$Group,levels  = c("RNA_159","Pro_159","RNA_52","Pro_52"))
### Plot
ggplot(df_long, aes(x = Group, y = Symbol)) +
  geom_point(aes(size = logFDR, fill = Diff),
             shape = 21, color = "black") +
  scale_fill_gradientn(colours = c( "#5f8fbf", "white", "#b81c26"),
                       values = scales::rescale(c(-0.2, 0, 0.2)),  # 👈 关键优化
                       limits = c(-0.2, 0.2),oob = scales::squish) +
  scale_size(range = c(3, 7),name = expression(-log[10](FDR))) +theme_minimal() +
  theme(panel.grid = element_blank(),axis.text.x = element_text(angle = 45, hjust = 1))

dev.off()
######  Fig1B
### Function
library(patchwork)
get_km_plot <- function(df, title_name){
  tryCatch({
    cut <- surv_cutpoint(df,time = "OS_time",event = "OS_status",variables = "logValue",minprop = 0.1)
    df_cat <- surv_categorize(cut) %>%as.data.frame()
    df_cat$Group <- factor(df_cat$logValue, levels = c("low","high"))
    fit <- survfit(Surv(OS_time, OS_status) ~ Group, data = df_cat)
    p <- ggsurvplot(fit,data = df_cat,pval = TRUE,risk.table = FALSE,legend.title = "",
                    legend.labs = c("Low","High"),palette = c("#5f8fbf", "#b81c26"),title = title_name)
    return(p$plot)  # ⚠️ 只返回plot
  }, error = function(e){return(NULL)})}
sub = "dopamine metabolic process"
### Dataprepare
plot_4KM <- function(sub){
  # RNA 159
  df1 <- Clinic_159 %>%
    inner_join(RNA_GSVA_159[,c("ID",sub)], by = c("T_ID"="ID")) %>%
    dplyr::select(T_ID, OS_status, OS_time, Value = all_of(sub)) %>%
    filter(!is.na(Value)) %>%
    mutate(logValue = Value)
  p1 <- get_km_plot(df1, "RNA_159")
  # Pro 159
  df2 <- Clinic_159 %>%
    inner_join(Pro_GSVA_159[,c("ID",sub)], by = c("T_ID"="ID")) %>%
    dplyr::select(T_ID, OS_status, OS_time, Value = all_of(sub)) %>%
    filter(!is.na(Value)) %>%
    mutate(logValue = Value)
  p2 <- get_km_plot(df2, "Pro_159")
  # RNA 52
  df3 <- Clinic_52 %>%filter(!is.na(OS_status))%>%
    inner_join(RNA_GSVA_52[,c("ID",sub)], by = c("T_ID"="ID")) %>%
    dplyr::select(T_ID, OS_status, OS_time, Value = all_of(sub)) %>%
    filter(!is.na(Value)) %>%
    mutate(logValue = Value)
  p3 <- get_km_plot(df3, "RNA_52")
  # Pro 52
  df4 <- Clinic_52 %>%filter(!is.na(OS_status))%>%
    inner_join(Pro_GSVA_52[,c("ID",sub)], by = c("T_ID"="ID")) %>%
    dplyr::select(T_ID, OS_status, OS_time, Value = all_of(sub)) %>%
    filter(!is.na(Value)) %>%
    mutate(logValue = Value)
  p4 <- get_km_plot(df4, "Pro_52")
  # 拼图（2×2）
  combined <- (p1 | p2) / (p3 | p4) + plot_annotation(title = sub)
  return(combined)}
### Plot
sub = Index[4]
plot_4KM(sub)
df3$T_ID %>%length()
df4$T_ID %>%length()

######  Fig1C
#### Calculate Diff Meta in Cohort A ####
Meta_109_t <- Meta_109[,grepl("_",colnames(Meta_109))]%>% t()%>% as.data.frame()%>% 
  cbind(sample.name=rownames(.),Order = gsub("M_","",rownames(.))%>%as.numeric(),
        Pair  = rep(1:109, each = 2),Type =rep(c("Tumor","Non_Tumor"), 109),.)

Metabolites <- grep("^C", colnames(Meta_109_t), value = TRUE)
Meta_TvsN_109 <- purrr::map_dfr(Metabolites, function(sub) { 
  Data <- Meta_109_t %>%dplyr::select(sample.name, Type, Pair, Value = all_of(sub)) %>%
  filter(!is.na(Value)) %>%dplyr::arrange(Type, Pair);
  N_Value <- Data$Value[Data$Type == "Non_Tumor"];T_Value <- Data$Value[Data$Type == "Tumor"]
  tibble(KEGGID = sub,Log2FC = log2(mean(T_Value, na.rm = TRUE) / mean(N_Value, na.rm = TRUE)),
         Pvalue = wilcox.test(T_Value, N_Value, paired = TRUE)$p.value)})%>%
  mutate(FDR = p.adjust(.$Pvalue,method="fdr"),name = Meta_109$name[match(KEGGID,Meta_109$ID)],
         Change = ifelse(.$Log2FC >= 1 ,"Up",ifelse(.$Log2FC <= -1 ,"Down","Nosig")),
         Category =Meta_109$Category[match(name, Meta_109$name)],
         Color_Category = ifelse(FDR < 0.05 & abs(Log2FC) >= 1,Meta_109$Category[match(name, Meta_109$name)],"Non_sig")%>%
         factor(levels = c( "Amino acid","Carbohydrates","Lipid","Nucleotide","Peptide","Vitamins","Xenobiotics","Other","Non_sig")),weight_Diff=sqrt(abs(Log2FC)*(-log2(FDR))))
#### Calculate Diff Meta in Cohort B ####

Meta_52_t <- Meta_52%>%filter(!is.na(compound.name)) %>%
            column_to_rownames("compound.name") %>%
            select(-contains("QC"))%>% t()%>% as.data.frame()%>%
        cbind(sample.name=rownames(.),
              Pair  = rep(1:42, each = 2),
              Type  = ifelse(rownames(.) %in% Clinic_52$M_ID,"T","N" ),.)
 
# Meta_52_t <- Meta_52%>% t()%>% as.data.frame()%>%
#    cbind(sample.name=rownames(.),
#         Pair  = sub("(P|T1?)$", "", rownames(.)),
#         Type = ifelse(grepl("P$", rownames(.)), "P", "T"),.)

Metabolites <- setdiff(colnames(Meta_52_t),c("sample.name", "Pair", "Type"))
Meta_TvsN_52 <- purrr::map_dfr(Metabolites, function(sub) { 
  Data <- Meta_52_t %>%dplyr::select(sample.name, Type, Pair, Value = all_of(sub)) %>%
  filter(!is.na(Value)) %>%dplyr::arrange(Type, Pair);
  N_Value <- Data$Value[Data$Type == "N"];T_Value <- Data$Value[Data$Type == "T"]
  tibble(name = sub,Log2FC = log2(mean(T_Value, na.rm = TRUE) / mean(N_Value, na.rm = TRUE)),
         Pvalue = wilcox.test(T_Value, N_Value, paired = TRUE)$p.value)})%>%
  mutate(FDR = p.adjust(.$Pvalue,method="fdr"),Change = ifelse(.$Log2FC >= 1 ,"Up",ifelse(.$Log2FC <= -1 ,"Down","Nosig")),weight_Diff=sqrt(abs(Log2FC)*(-log2(FDR))))

Meta_TvsN_52_Merge <- Meta_TvsN_52 %>% left_join(Meta_52,by=c("name"="compound.name"))
# write.csv(Meta_TvsN_52_Merge,file = "/home/data/user/shenxia/HCC/met_subtype/00_Code_2026/Github/DataProcess/TableS1Meta52.csv")



## Veen
up_109 <- Meta_TvsN_109 %>%filter(FDR < 0.05, Log2FC   > 0) %>%pull(name)
up_52  <- Meta_TvsN_52  %>%filter(FDR < 0.05, Log2FC   > 0) %>%pull(name)
library(ggVennDiagram)
ggVennDiagram(list( Meta109 = up_109, Meta42 = up_52, AQ = AQ$name)) + 
  scale_fill_gradient(low = "white", high = "#dd6e55")

library(ggvenn)
library(ggplot2)

venn_list <- list(
  Meta109 = up_109,
  Meta42 = up_52,
  AQ = AQ$name
)

ggvenn(
  venn_list,
  fill_color = c("#dd6e55", "#e9b9a5", "#a9c5d8"),
  fill_alpha = 0.6,
  stroke_size = 0.5,
  set_name_size = 5,
  text_size = 3,
  show_percentage = TRUE
)

# AQ$Log2FC_109 <- up_109$Log2FC[match(AQ$name,up_109$name)]
# AQ$Pvalue_109 <- up_109$Pvalue[match(AQ$name,up_109$name)]
# AQ$FDR_109 <- up_109$FDR[match(AQ$name,up_109$name)]
# 
# AQ$Log2FC_52 <- up_52$Log2FC[match(AQ$name,up_52$name)]
# AQ$Pvalue_52 <- up_52$Pvalue[match(AQ$name,up_52$name)]
# AQ$FDR_52 <- up_52$FDR[match(AQ$name,up_52$name)]
# 
# write.csv(AQ,file = "/home/data/user/shenxia/HCC/met_subtype/00_Code_2026/Github/DataProcess/TableS1AQ.csv")

######  Fig1D
### Dataprepare
Merge_Col <- c("name","Log2FC","Pvalue","FDR","weight_Diff")
Meta_TvsN_Merge <- full_join(Meta_TvsN_52[Merge_Col],Meta_TvsN_109[Merge_Col],by = c("name"))%>%
  filter(Log2FC.x >0,Log2FC.y >0,FDR.x < 0.05,FDR.y < 0.05)%>%
  filter(name  %in% AQ$name)%>%
  mutate(Relevance=AQ$Relevance[match(name,AQ$name)],
         KEGGID=Meta_109$ID[match(name,Meta_109$name)])
### HR analysis of Cohort A
Meta_Cli_109 <- dplyr::select(Meta_109_t,Meta_TvsN_Merge$KEGGID) %>%.[Clinic_109$ID,]%>%
  cbind(sample.name  = rownames(.),
        OS_time   = Clinic_109$Overall_survial[match(rownames(.),Clinic_109$ID)],
        OS_status = Clinic_109$Survial_status[ match(rownames(.),Clinic_109$ID)],.)
  
Metabolites <- grep("^C", colnames(Meta_Cli_109), value = TRUE)
Meta_Cli_OS_109 <- purrr::map_dfr(Metabolites, function(sub) {
  Data <- Meta_Cli_109 %>%
    dplyr::select(sample.name, OS_status,OS_time, Value = all_of(sub)) %>%
    filter(!is.na(Value))%>%mutate(logValue=log2(Value +1));
  Cutpoint=surv_cutpoint(Data,time = "OS_time", event="OS_status", minprop=0.05,variables = "logValue");
  Res.cat=surv_categorize(Cutpoint);
  Res.cat$logValue <- factor(Res.cat$logValue, levels = c("low", "high"));
  fit=survfit(Surv(OS_time, OS_status) ~logValue, data = Res.cat);
  Model=survdiff(survival::Surv( OS_time, OS_status) ~  logValue,data=Res.cat, na.action=na.exclude);
  KMP= 1-pchisq(Model$chisq, df=length(levels(factor(Res.cat$logValue)))-1); Model=survdiff(survival::Surv( OS_time, OS_status) ~  logValue,data=Res.cat, na.action=na.exclude);
  KMP= 1-pchisq(Model$chisq, df=length(levels(factor(Res.cat$logValue)))-1);
  cox_model <- coxph(Surv(OS_time, OS_status) ~ logValue, data = Res.cat);
  cox_summary <- summary(cox_model);
  tibble(KEGGID = sub,name= Meta_TvsN_Merge$name[match(sub,Meta_TvsN_Merge$KEGGID)],
         KMP = KMP,HR=cox_summary$coefficients[1, "exp(coef)"],
         HR_lower=cox_summary$conf.int[1, "lower .95"],HR_upper=cox_summary$conf.int[1, "upper .95"],
         HR_p=cox_summary$coefficients[1, "Pr(>|z|)"], weight_Cli = ifelse(HR_p < 0.05, sqrt(abs(HR) * (-log2(HR_p))), NA_real_))})


### HR analysis of Cohort B
Meta_Cli_52 <- dplyr::select(Meta_52_t,Meta_TvsN_Merge$name) %>%
  .[Meta_52_t$sample.name[Meta_52_t$Type=="T"],]%>%
  cbind(sample.name  = rownames(.),
        OS_time   = Clinic_52$OS_time[match(rownames(.),Clinic_52$M_ID)],
        OS_status = Clinic_52$OS_status[match(rownames(.),Clinic_52$M_ID)],.)
sub="3-Methoxytyramine"
Metabolites <- setdiff(colnames(Meta_Cli_52),c("sample.name", "OS_time", "OS_status"))
Meta_Cli_OS_52 <- purrr::map_dfr(Metabolites, function(sub) {
  Data <- Meta_Cli_52 %>%
    filter(!is.na(OS_status))%>%
    dplyr::select(sample.name, OS_status,OS_time, Value = all_of(sub)) %>%
    filter(!is.na(Value))%>%mutate(logValue=log2(Value +1));
  Cutpoint=surv_cutpoint(Data,time = "OS_time", event="OS_status", minprop=0.05,variables = "logValue");
  Res.cat=surv_categorize(Cutpoint);
  Res.cat$logValue <- factor(Res.cat$logValue, levels = c("low", "high"));
  fit=survfit(Surv(OS_time, OS_status) ~logValue, data = Res.cat);
  Model=survdiff(survival::Surv( OS_time, OS_status) ~  logValue,data=Res.cat, na.action=na.exclude);
  KMP= 1-pchisq(Model$chisq, df=length(levels(factor(Res.cat$logValue)))-1);
  cox_model <- coxph(Surv(OS_time, OS_status) ~ logValue, data = Res.cat);
  cox_summary <- summary(cox_model);
  tibble(name = sub,KMP = KMP,HR=cox_summary$coefficients[1, "exp(coef)"],
         HR_lower=cox_summary$conf.int[1, "lower .95"],HR_upper=cox_summary$conf.int[1, "upper .95"],
         HR_p=cox_summary$coefficients[1, "Pr(>|z|)"], weight_Cli = ifelse(HR_p < 0.05, sqrt(abs(HR) * (-log2(HR_p))), NA_real_))})

Meta_Cli_OS <- full_join(Meta_Cli_OS_52,Meta_Cli_OS_109,by = "name")
HR_max <- 7 
plot_df <- Meta_Cli_OS[,c(1,3,6,10,13)] %>%
  mutate(HR42_cap = pmin(HR.x, HR_max),HR109_cap = pmin(HR.y, HR_max), 
         sig42 = ifelse(HR_p.x < 0.05, "sig", "ns"),sig109 = ifelse(HR_p.y < 0.05, "sig", "ns"))
plot_df$name <- factor(plot_df$name,levels = c("Glutamine","Cysteate","Acetylcholine","Glutathione","Phenylalanine","Citrulline",
                                               "Serine","Tryptophan","Cysteine","Phenethylamine","Choline","Arginine","Taurine","3-Methoxytyramine"))
plot_long <- plot_df %>%tidyr::pivot_longer(cols = c(HR42_cap, HR109_cap),names_to = "Dataset",values_to = "HR") %>%
  mutate(Dataset = ifelse(Dataset == "HR42_cap", "Meta42", "Meta109"),sig = ifelse(Dataset == "Meta42", sig42, sig109))
### Plot
ggplot(plot_long, aes(x = name, y = Dataset)) +
  geom_point(aes(size = HR, fill = HR),shape = 21, color = "black", stroke = 0) +
  geom_point(data = subset(plot_long, sig == "sig"),aes(size = HR + 1),
             shape = 21,fill = NA,color = "black",stroke = 0.5) +
  scale_size(range = c(3, 7)) +
  scale_fill_gradientn(
    colours = c("#174587", "#5f8fbf", "white", "#f7bbba", "#C7433F"),
    values = scales::rescale(c(0, 0.5, 1, 3, HR_max)), 
    limits = c(0, HR_max),
    oob = scales::squish) +
  theme_classic(base_size = 14) +
  labs(x = "",y = "",fill = "HR",size = "HR")+
  theme(axis.text.x = element_text(angle = 45,hjust = 1,vjust = 1)) +
  coord_flip()

All <- list( Meta_TvsN_Merge, Meta_Cli_OS) %>%purrr::reduce(inner_join, by = "name")%>%
       mutate(weight_42=weight_Diff.x+weight_Cli.x ,weight_109=weight_Diff.y+weight_Cli.y)%>%arrange(desc(weight_42));


setdiff(c("C05835","C01252","C00785"),All[1:10,]$Symbol)
######  Fig1F
### Dataprepare

HCC_N_data <- Plasma_3MT %>% filter(Group %in% c("HCC","Normal"))

library(ggplot2)
library(ggpubr)
library(ggplot2)
ggplot(HCC_N_data, aes(x = Group, y = Meta_3MT, fill = Group)) +
  geom_violin(trim = FALSE, color = "black", linewidth = 0.6) +
  geom_jitter(color = "black",width = 0.15,size = 1,alpha = 0.6) +
  stat_summary(
    fun.data = function(x) {
      data.frame(y = median(x),ymin = quantile(x, 0.25),ymax = quantile(x, 0.75))},
    geom = "crossbar",width = 0.35,color = "#1C1C1C",linewidth = 0.7) +
  scale_fill_manual(values = c("HCC" = "#d0564f","Normal" = "#50aabb")) +
  scale_y_log10() +
  theme_classic(base_size = 13) +
  labs(x = "",y = expression("Meta-3MT"))

######  Fig1I
### Dataprepare

CD8_stats <- CD8 %>%
  group_by(Sample_id, Sample_ID, Mice_3MT) %>%
  summarise(
    n = sum(!is.na(Single_CD8)),  
    Single_CD8_m   = mean(Single_CD8, na.rm = TRUE),
    Double_Positive_m   = mean(Double_Positive, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(Mice_3MT), desc(Single_CD8_m)) %>%
  cbind(Group = ifelse(.$Mice_3MT >= median(.$Mice_3MT), "High", "Low"), .)


CD8_stats_sem <- CD8_stats %>%
  group_by(Sample_ID, Mice_3MT, Group) %>%
  summarise(
    n_rep = n(),
    Single_CD8_mean = mean(Single_CD8_m, na.rm = TRUE),
    Single_CD8_sem  = sem(Single_CD8_m, na.rm = TRUE),
    Double_Positive_mean = mean(Double_Positive_m, na.rm = TRUE),
    Double_Positive_sem  = sem(Double_Positive_m, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(across(ends_with("_sem"), ~replace_na(., 0))) %>%
  arrange(desc(Mice_3MT))
colors<-  c(
  "#DC050C", "#FB8072", "#7BAFDE", "#882E72",
  "#B17BA6", "#FF7F00", "#FDB462", "#E7298A", "#E78AC3",
  "#33A02C", "#B2DF8A", "#55A1B1", "#8DD3C7")
p1 <- ggplot(CD8_stats_sem,aes(x = Mice_3MT, y = Single_CD8_mean)) +
  geom_point(aes(color = Sample_ID, size = Single_CD8_mean),alpha = 0.9) +
  scale_size_continuous(name = "Mean\n(Single CD8)",range = c(1, 5)) +
  ggnewscale::new_scale("size") +
  geom_point(aes(color = Sample_ID, size = Single_CD8_mean+Single_CD8_sem),shape = 1,stroke = 0.6) +
  scale_size_continuous(name = "SEM\n(Single CD8)",range = c(1, 7)) +
  geom_smooth(method = "lm", color = "#594a41", se = TRUE) +
  stat_cor(method = "pearson") +
  scale_color_manual(values = colors) + 
  labs(x = "Meta_3MT",y = "Single CD8",
       title = "Correlation between Meta_3MT and Single CD8",
       subtitle = "Solid dot = mean, open circle = SEM") +
  theme_clean_xy +
  guides(color = guide_legend(order = 1),size  = guide_legend(order = 2))



p2 <- ggplot(CD8_stats_sem,aes(x = Mice_3MT, y = Double_Positive_mean)) +
  geom_point(aes(color = Sample_ID, size = Double_Positive_mean),alpha = 0.9) +
  scale_size_continuous(name = "Mean\n(GZMB CD8)",range = c(1, 5)) +
  ggnewscale::new_scale("size") +
  geom_point(aes(color = Sample_ID, size = Double_Positive_sem),shape = 1,stroke = 0.6) +
  scale_size_continuous(name = "SEM\n(GZMB CD8)",range = c(1, 7)) +
  geom_smooth(method = "lm", color = "#594a41", se = TRUE) +
  stat_cor(method = "pearson") +
  scale_color_manual(values = colors) + 
  labs(x = "Meta_3MT",y = "GZMB CD8",
       title = "Correlation between Meta_3MT and GZMB CD8",
       subtitle = "Solid dot = mean, open circle = SEM") +
  theme_clean_xy +
  guides(color = guide_legend(order = 1),size  = guide_legend(order = 2))

p1 + p2   + patchwork::plot_layout(ncol = 2)

######  Fig1H

circos.clear()
circos.par(start.degree = -30, gap.degree = 120, points.overflow.warning = FALSE)
circos.heatmap(
  Heatmap_Data,
  col = colorRamp2(breaks = c(-3, 0, 3),colors = c("#174587", "white", "#b81c26")),
  cell.border = "white",
  cell.lwd = 0.1,
  track.height = 0.6,
  cluster = FALSE,
  dend.side = "inside",
  dend.track.height = 0.18,
  rownames.cex = 0.001,
  split = NULL )
ggplot(Cor_Data_Sig, aes(x = Target, y = Variable, fill = Correlation)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(low = "#377EB8", mid = "white", high = "#FF3333", midpoint = 0,
                       limits = c(-max(abs(Cor_Data_Sig$Correlation), na.rm = TRUE), 
                                  max(abs(Cor_Data_Sig$Correlation), na.rm = TRUE))) +
  scale_y_discrete(limits = rev(unique(Cor_Data_Sig$Variable)))+
  geom_text(aes(label = Sig), color = "black", size = 5) +  
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title = element_blank(),
        panel.grid = element_blank())










