library(magrittr)
library(tidyverse)
library(cowplot)
library(ggplot2)
library(vegan)
library(dplyr)
library(ggsci)
library(reshape2)
library(ggpubr)
library(scales)
rm(list=ls())

#Fig.3 b-------------
my_color <- c("gray","#E99357","#E99357","#F9C851","#F9C851","#F9C851",'#49b3cb','#49b3cb','#49b3cb')

df <- read.csv('Fig. 3 plant height-biomass.csv',header=T)

df.D<-df%>%filter(df$D =='D')

source("sig_diff.R")
#
sig1 <- sig_diff(group="group",Value="height",data_alpha =df.D,method = "ano")

#
p1 <- ggplot() +
  geom_bar(data = sig1, aes(x = Group, y = Mean, fill = Group), 
           stat = "identity", position = position_dodge(width = .7),alpha=0.9,width = 0.7,color = 'black',linewidth = 0.2) +
  geom_errorbar(data = sig1,aes(x = Group, ymin = Mean - sd, ymax = Mean + sd),
                position = position_dodge(width = .7),linewidth = 0.2,width = 0.3) +
  geom_text(data = sig1,mapping = aes(x = Group, label = Letter, y = Mean + sd + 3), 
            position = position_dodge(width = 0.7), size = 2.5) +
  geom_jitter(data = df.D, aes(x = group, y = height, fill = group), 
              shape = 21,size = 0.9, alpha = 0.7,width = 0.2) +
  scale_fill_manual(values = my_color) +
  scale_y_continuous(limits = c(20, 43),expand = c(0, 0),oob = squish)+
  theme_bw(base_size = 8) +
  labs(title = "Plant height") +
  guides(color = "none") +labs(x=NULL,y = "cm")+
  theme(panel.grid = element_blank(),
        strip.background = element_blank(),
        strip.placement = "outside",
        legend.position = 'none',
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))+
  geom_hline(yintercept = 31,  
             color = "gray",         
             linetype = "dashed",     
             alpha = 1)           
p1

#Fig.3 c-------------
df.D.2 <- df.D %>%
  select(ID, group, D, sc, metabolite,shoot.biomass) %>%   
  drop_na()                  
#
sig2 <- sig_diff(group="group",Value="shoot.biomass",data_alpha =df.D.2,method = "ano")
#
p2 <- ggplot() +
  geom_bar(data = sig2, aes(x = Group, y = Mean, fill = Group), 
           stat = "identity", position = position_dodge(width = .7),alpha=0.9,width = 0.7,color = 'black',linewidth = 0.2) +
  geom_errorbar(data = sig2,aes(x = Group, ymin = Mean - sd, ymax = Mean + sd),
                position = position_dodge(width = .7),linewidth = 0.2,width = 0.3) +
  geom_text(data = sig2,mapping = aes(x = Group, label = Letter, y = Mean + sd + 0.08), 
            position = position_dodge(width = 0.7), size = 2.5) +
  geom_jitter(data = df.D, aes(x = group, y = shoot.biomass, fill = group), 
              shape = 21,size = 0.9, alpha = 0.7,width = 0.2) +
  scale_fill_manual(values = my_color) +
  scale_y_continuous(limits = c(0.3, 0.9),expand = c(0, 0),oob = squish)+
  theme_bw(base_size = 8) +
  labs(title = "Shoot biomass") +
  guides(color = "none") +labs(x=NULL,y = "g per pot")+
  theme(panel.grid = element_blank(),
        strip.background = element_blank(),
        strip.placement = "outside",
        legend.position = 'none',
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))+
  geom_hline(yintercept = 0.56,  
             color = "gray",         
             linetype = "dashed",    
             alpha = 1)           
p2

library(patchwork)
P<-p1+p2+plot_annotation(tag_levels="a")
P
ggsave("Fig. 3 drought height biomass.pdf",P,width = 4.7,height = 2.4)

#Fig.3 d-------------
df <- read.csv('Fig.3 POD SOD MDA Pro.csv',header=T)

df.D<-df%>%filter(df$D =='D')

source("sig_diff.R")
sig1 <- sig_diff(group="group",Value="POD",data_alpha =df.D,method = "ano")
#
p1 <- ggplot() +
  geom_bar(data = sig1, aes(x = Group, y = Mean, fill = Group), 
           stat = "identity", position = position_dodge(width = .7),alpha=0.9,width = 0.7,color = 'black',linewidth = 0.2) +
  geom_errorbar(data = sig1,aes(x = Group, ymin = Mean - sd, ymax = Mean + sd),
                position = position_dodge(width = .7),linewidth = 0.3,width = 0.3) +
  geom_text(data = sig1,mapping = aes(x = Group, label = Letter, y = Mean + sd + 12), 
            position = position_dodge(width = 0.7), size = 2.5) +
  scale_fill_manual(values = my_color) +
  scale_y_continuous(limits = c(100, 400),expand = c(0, 0),oob = squish)+
  theme_bw(base_size = 8) +
  labs(title = "POD")+
  guides(color = "none") +labs(x=NULL,y = "U g-1")+
  theme(panel.grid = element_blank(),
        strip.background = element_blank(),
        strip.placement = "outside",
        legend.position = 'none',
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))+
  geom_hline(yintercept = 229.4,  
             color = "gray",         
             linetype = "dashed",    
             alpha = 1)           
p1

#Fig.3 e-------------
sig2 <- sig_diff(group="group",Value="SOD",data_alpha =df.D,method = "ano")
#
p2 <- ggplot() +
  geom_bar(data = sig2, aes(x = Group, y = Mean, fill = Group), 
           stat = "identity", position = position_dodge(width = .7),alpha=0.9,width = 0.7,color = 'black',linewidth = 0.2) +
  geom_errorbar(data = sig2,aes(x = Group, ymin = Mean - sd, ymax = Mean + sd),
                position = position_dodge(width = .7),linewidth = 0.3,width = 0.3) +
  geom_text(data = sig2,mapping = aes(x = Group, label = Letter, y = Mean + sd + 22), 
            position = position_dodge(width = 0.7), size = 2.5) +
  scale_fill_manual(values = my_color) +
  scale_y_continuous(limits = c(100, 650),expand = c(0, 0),oob = squish)+
  theme_bw(base_size = 8) +
  labs(title = "SOD")+
  guides(color = "none") +labs(x=NULL,y = "U g-1")+
  theme(panel.grid = element_blank(),
        strip.background = element_blank(),
        strip.placement = "outside",
        legend.position = 'none',
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))+
  geom_hline(yintercept = 342,  
             color = "gray",         
             linetype = "dashed",    
             alpha = 1)           
p2

#Fig.3 f-------------
sig3 <- sig_diff(group="group",Value="MDA",data_alpha =df.D,method = "ano")
#
pp3 <- ggplot() +
  geom_bar(data = sig3, aes(x = Group, y = Mean, fill = Group), 
           stat = "identity", position = position_dodge(width = .7),alpha=0.9,width = 0.7,color = 'black',linewidth = 0.2) +
  geom_errorbar(data = sig3,aes(x = Group, ymin = Mean - sd, ymax = Mean + sd),
                position = position_dodge(width = .7),linewidth = 0.2,width = 0.3) +
  geom_text(data = sig3,mapping = aes(x = Group, label = Letter, y = Mean + sd + 1), 
            position = position_dodge(width = 0.7), size = 2.5) +
  scale_fill_manual(values = my_color) +
  scale_y_continuous(limits = c(10, 27),expand = c(0, 0),oob = squish)+
  theme_bw(base_size = 8) +
  labs(title = "MDA") +
  guides(color = "none") +labs(x=NULL,y = "nmol g-1")+
  theme(panel.grid = element_blank(),
        strip.background = element_blank(),
        strip.placement = "outside",
        legend.position = 'none',
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))+
  geom_hline(yintercept = 21.26,  
             color = "gray",          
             linetype = "dashed",     
             alpha = 1)           
pp3

#Fig.3 g-------------
sig4 <- sig_diff(group="group",Value="Pro",data_alpha =df.D,method = "ano")
#
pp4 <- ggplot() +
  geom_bar(data = sig4, aes(x = Group, y = Mean, fill = Group), 
           stat = "identity", position = position_dodge(width = .7),alpha=0.9,width = 0.7,color = 'black',linewidth = 0.2) +
  geom_errorbar(data = sig4,aes(x = Group, ymin = Mean - sd, ymax = Mean + sd),
                position = position_dodge(width = .7),linewidth = 0.2,width = 0.3) +
  geom_text(data = sig4,mapping = aes(x = Group, label = Letter, y = Mean + sd + 4), 
            position = position_dodge(width = 0.7), size = 2.5) +
  scale_fill_manual(values = my_color) +
  scale_y_continuous(limits = c(25, 100),expand = c(0, 0),oob = squish)+
  theme_bw(base_size = 8) +
  labs(title = "Proline content") +
  guides(color = "none") +labs(x=NULL,y = "μg g-1")+
  theme(panel.grid = element_blank(),
        strip.background = element_blank(),
        strip.placement = "outside",
        legend.position = 'none',
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))+
  geom_hline(yintercept = 41.6,  
             color = "gray",         
             linetype = "dashed",    
             alpha = 1)           
pp4

library(patchwork)
P<-p1|p2|pp4|pp3+plot_annotation(tag_levels="a")
P
ggsave("Fig.3 leaf enzyme.pdf",P,width = 6.4,height = 2.2)

#Fig.3 i-------------
z_long_D<-read.csv("Fig3i_data.csv")

df <- z_long_D %>%
  mutate(
    Group       = factor(Group),
    Description = factor(Description)
  )

source("sig_diff.R")

df$Measure <- df$Description
sig1 <- sig_diff(group="Group",Value="Zscore",data_alpha =df,method = "ano")
sig1$Group <- factor(sig1$Group, levels = c("D.CK","D.M","D.P","D.SC1","D.SC1.M","D.SC1.P","D.SC4","D.SC4.M","D.SC4.P"))

my_color <- c("gray","#E99357","#E99357","#F9C851","#F9C851","#F9C851",'#49b3cb','#49b3cb','#49b3cb')

p_box <- ggplot(df, aes(x = Group, y = Zscore)) +
  geom_boxplot(fill = NA, color = "black", width = 0.6, outlier.shape = NA) +
  geom_jitter(aes(color = Group), width = 0.22, size = 1, alpha = 0.2 ) +
  geom_text(data = sig1, mapping = aes(x = Group, label = Letter, y = Mean + sd*4), size=2.5, inherit.aes = FALSE) +
  facet_grid(Measure~., scales="free") +
  scale_color_manual(values = my_color ) +
  labs(x = NULL, y = "Gene expression in pathway (Z-score)") +
  theme_bw(base_size = 8)+
  theme(panel.grid = element_blank(),
        strip.background = element_blank(),
        strip.placement = "outside",
        legend.position = 'none',
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
print(p_box)

ggsave("Fig. 3i.pdf",p_box,width = 2.4,height = 6.5)

#Fig.3 h-------------

gsea_D_core <- read.csv("Fig3h_data.csv")

comparison_order <- c(
  "D.CK_vs_ND.CK",
  "D.M_vs_D.CK",
  "D.P_vs_D.CK",
  "D.SC1_vs_D.CK",
  "D.SC1.M_vs_D.CK",
  "D.SC1.P_vs_D.CK",
  "D.SC4_vs_D.CK",
  "D.SC4.M_vs_D.CK",
  "D.SC4.P_vs_D.CK")

gsea_D_core$contrast <- factor(gsea_D_core$contrast, levels = comparison_order)

p_gsea_core <- ggplot(gsea_D_core, aes(x = contrast, y = ID)) +
  geom_point(aes(color = NES, size = negLog10Padj), alpha = 0.85) +
  scale_color_gradient2(low = "#2166ac",mid = "white",high = "#b2182b", midpoint = 0, name = "NES") +
  scale_size(range = c(0.5, 6),
             name = "-log10(Padj)" ) +
  labs( x =NULL,y = NULL,title = "GSEA enrichment" ) +
  theme_bw(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_line(color = "grey90", linetype = "dashed"),
    legend.position = "right"
  )

print(p_gsea_core)
ggsave("Fig.3 GSEA_NES_corePathway_bubble_D.pdf", p_gsea_core, width = 6.5, height = 5.1, limitsize = FALSE)

# END----------