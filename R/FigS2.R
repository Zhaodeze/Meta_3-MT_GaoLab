library(tidyr);library(dplyr);library(ggplot2);library(ggpubr);library(magrittr);library(circlize);library(purrr);library(ggrepel)
rm(list = ls())
load("/home/data/user/shenxia/HCC/met_subtype/00_Code_2026/Github/Fig2_AllData.Rdata")
source("/home/data/user/shenxia/HCC/met_subtype/00_Code_deze/0_Data/Function/00_Functions_used.R")

####################################
####  FigS2H  ######################
####################################

SLC_HM <- intersect(Crisp_F$id%>%toupper(),rownames(Tumor_AllCell))
p <- DotPlot(Tumor_AllCell,features = SLC_HM,group.by = "Maintypes",scale = T)
df <- p$data
order <- df %>%
  filter(features.plot == "SLC38A1") %>%
  arrange(desc(avg.exp.scaled)) %>%
  pull(id)
gene_order <- df %>%
  filter(id == "CD8T cell") %>%
  arrange(desc(avg.exp.scaled)) %>%
  pull(features.plot) %>%
  as.character() %>%
  unique()
DotPlot(Tumor_AllCell,features =SLC_HM, group.by = "Maintypes") +
  scale_color_gradientn(
    colours = c("#3B6FB6", "white", "#eb5447", "#5d1516"),
    values = scales::rescale(c(-1, 0, 1, 2)),
    limits = c(-1, 2),
    oob = scales::squish
  ) +
  scale_size(range = c(3,6)) + theme_bw() +
  scale_y_discrete(limits = order)+
  scale_x_discrete(limits = gene_order)+
  theme(panel.grid = element_blank())+
  RotatedAxis()


SLC_MM <-intersect(Crisp_F$id,rownames(Tumor_AllCell_MM))
p <- DotPlot(Tumor_AllCell_MM,features = SLC_MM,group.by = "Maintypes",scale = T)
df <- p$data
order <- df %>%
  filter(features.plot == "Slc38a1") %>%
  arrange(desc(avg.exp.scaled)) %>%
  pull(id)%>%as.character()
order <- c("CD8T cell","NK cell","CD4T cell","B cell","Epithelial cell",
           "Myeloid cell","Endothelial cell","Fibroblasts","Malignant cell")
gene_order <- df %>%
  filter(id == "CD4T cell") %>%
  arrange(desc(avg.exp.scaled)) %>%
  pull(features.plot) %>%
  as.character() %>%
  unique()
DotPlot(Tumor_AllCell_MM,features =SLC_MM, group.by = "Maintypes") +
  scale_color_gradientn(
    colours = c("#3B6FB6", "white", "#eb5447", "#5d1516"),
    values = scales::rescale(c(-1, 0, 1, 2)),
    limits = c(-1, 2),
    oob = scales::squish
  ) +
  scale_size(range = c(3,6)) + theme_bw() +
  scale_y_discrete(limits = order)+
  scale_x_discrete(limits = gene_order)+
  theme(panel.grid = element_blank())+
  RotatedAxis()

####################################
####  FigS2I  ######################
####################################

UP_GO_summary <- UP_GO %>%group_by(Class) %>%summarise(mean_score = mean(abs(Enrichment), na.rm = TRUE),n_pathways = n()) %>%arrange(desc(mean_score))
ggplot(UP_GO_summary, aes(x = reorder(Class, mean_score), y = mean_score)) +geom_col(fill = "steelblue") +coord_flip() +
  labs(y = "Mean |Enrichment Score|", x = "Class",title = "Pathway Category Enrichment Trend Up")

Down_GO_summary <- Down_GO %>%group_by(Class) %>%summarise(mean_score = mean(abs(Enrichment), na.rm = TRUE),n_pathways = n()) %>%arrange(desc(mean_score))
ggplot(Down_GO_summary, aes(x = reorder(Class, mean_score), y = mean_score)) +geom_col(fill = "steelblue") +coord_flip() +
  labs(y = "Mean |Enrichment Score|", x = "Class",title = "Pathway Category Enrichment Trend Down")


####################################
####  FigS2O  ######################
####################################
NoSig_points<-mRNA_Data%>%filter(Mark!="yes");Mark_points<-mRNA_Data%>%filter(Mark=="yes");
label_points<-mRNA_Data%>%filter(Mark=="yes"&LogP>-log10(0.05)&abs(log2FoldChange)>1)
Colors <- c("no" ='grey',  "Nosig" ='grey', "yes"='#603813')

ggplot(mRNA_Data, aes(x = log2FoldChange, y = LogP)) +
  geom_point(data = NoSig_points, aes(color = Mark, size = abs(log2FoldChange)), alpha = 0.6) +
  geom_point(data = Mark_points, aes(color = Mark, size = abs(log2FoldChange)), alpha = 0.6) +#Mark_points
  scale_color_manual(values = Colors) +theme_bw(base_size = 16) +
  geom_vline(xintercept = c(-1, 1), lty = 4, col = "Moccasin", lwd = 1) +
  geom_hline(yintercept = -log10(0.05), lty = 4, col = "Moccasin", lwd = 1) +labs(x = "LogFC", y = "-Log10P") +
  ggrepel::geom_text_repel(data = label_points,aes(label = Symbol),size = 5,color = "black",segment.color = "black",segment.size = 0.5,
                           segment.curvature = 0.1,segment.angle = 20,segment.ncp = 3,box.padding = 0.6,point.padding = 0.4,min.segment.length = 0)+
  theme_clean_xy




