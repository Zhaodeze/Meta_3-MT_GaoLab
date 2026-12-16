####################################
####  Fig2       ################
####################################
rm(list = ls())
library(tidyr);library(dplyr);library(magrittr);library(data.table);
load("/home/data/user/shenxia/HCC/met_subtype/00_Code_2026/Github/Fig2_AllData.Rdata")



####################################
####  Fig2 F  ######################
####################################

ggplot(Crisp, aes(x = Rank, y = Score)) +
  geom_point(data = subset(Crisp, Group == "Other"),color = "grey90",aes(size = Score - 1)) +
  geom_point(data = subset(Crisp, Group == "SLC_down") %>% arrange(desc(Rank)),
             aes(fill = Score, size = Score),shape = 21,color = "black",stroke = 0.4)+
  scale_fill_gradientn(colours = c("#440154", "#31688E", "#35B779", "#FDE725")) +
  scale_size(range = c(0, 4.5)) +
  ggrepel::geom_text_repel(data = subset(Crisp, Group == "SLC_down" & Score > 2),
    aes(label = id),size = 3.5,max.overlaps = Inf,nudge_x = 5,nudge_y = 0.5,direction = "both",
    box.padding = 1,point.padding = 0.8,force = 3,force_pull = 0.5,max.iter = 10000,
    min.segment.length = 0,segment.color = "grey50")+
  theme_classic() +
  labs(x = "Rank",y = "-log10(Neg|score)",color = "Score",size = "Score")

####################################
####  Fig2 G  ######################
####################################
library(ggVennDiagram)

gene_list <- list(
  scRNA_HM = SLC_HM_F$features.plot%>%as.character(),
  scRNA_MM = SLC_MM_F$features.plot%>%as.character()%>%toupper(),
  Crisp = Crisp_F$id%>%toupper())

ggVennDiagram(gene_list, label = "count") +
  scale_fill_gradient(low = "white", high = "#D73027") +
  theme_void()
common_genes <- Reduce(intersect, gene_list)


####################################
####  Fig2 J  ######################
####################################
ggplot(Impact_Pathway,aes(x = Impact,y = `LOG10(p)`,color = group)) +geom_point(size = 4, alpha = 0.85) +
  labs(x = "Impact",y = "Log10(p)",title = "Pathway Impact vs Significance") +
  theme_classic(base_size = 18)





