####################################
####  Fig3    ###############
####################################
rm(list = ls())
library(tidyr);library(dplyr);library(magrittr);library(data.table);

load("/home/data/user/shenxia/HCC/met_subtype/00_Code_2026/Github/Fig3_AllData.Rdata")

####################################
####  Fig3 B  ######################
####################################
Colors <- c("Nosig" ='grey',  "other" ='grey',  "RNA process"='#df5734')
label_points <- Mass_Data %>%
  filter(Description %in% c("THO complex subunit 2 OS=Mus musculus OX=10090 GN=T2 PE=1 SV=1",
                            "Pinin OS=Mus musculus OX=10090 GN=Pnn PE=1 SV=4",
                            "Arginine and glutamate-rich protein 1 OS=Mus musculus OX=10090 GN=Arglu1 PE=1 SV=2",
                            "Pre-mRNA-splicing factor SLU7 OS=Mus musculus OX=10090 GN=Slu7 PE=1 SV=1",
                            "Nucleolin OS=Mus musculus OX=10090 GN=Ncl PE=1 SV=2",
                            "Protein LYRIC OS=Mus musculus OX=10090 GN=Mtdh PE=1 SV=1")) 
ggplot(Mass_Data, aes(x = LogUnique_Peptides, y = LogAbundances)) +
  geom_point(aes(color = Change,size=Unique_Peptides), alpha = 0.6) +
  scale_color_manual(values = Colors) +
  geom_vline(xintercept = log2(1.8),lty = 4, col = "Moccasin", lwd = 1) +
  geom_hline(yintercept = log2(2),lty = 4, col = "Moccasin", lwd = 1) + 
  labs(x = "Log2(Unique Peptides)",y = "Log2(Abundances Ratio)") +
  xlim(0, 6) +ylim(-4,7)+
  geom_segment(data = label_points,aes(x = LogUnique_Peptides, xend = LogUnique_Peptides-0.1, y = LogAbundances, yend = LogAbundances+0.1),
               color = "black", linetype = "dashed") +
  geom_text(data = label_points,aes(x = LogUnique_Peptides-0.1, y = LogAbundances+0.1, label = Description),
            size = 5, hjust = 0, vjust = 0, color = "black")+
  theme_classic(base_size = 13)

