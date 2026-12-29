rm(list=ls())

library(vegan)
library(tidyverse)

#Fig.4a---------------------------------------------------
my_color <- c("gray","#E99357","#E99357","#F9C851","#F9C851","#F9C851",'#49b3cb','#49b3cb','#49b3cb')

otu.xj <- read.csv("corrected_unit_sample_otu_table_D.csv", row.names = 1)
group <- read.csv('group_D.csv', header = TRUE, row.names = 1) %>%
  mutate(SampleID = row.names(.))
otu.xj <- t(otu.xj)#转置

common_samples2 <- intersect(rownames(otu.xj), rownames(group))
otu.xj <- otu.xj[common_samples2, ]
group <- group[common_samples2, ]

otu.xj <- otu.xj[, which(apply(otu.xj, 2, var) != 0)]

otu.xj.distance <- vegdist(otu.xj, method = "bray")
df_nmds <- metaMDS(otu.xj.distance, k = 2)
df_nmds_stress <- df_nmds$stress

df2 <- as.data.frame(df_nmds$points) 

df_merge<-df2 %>%
  rownames_to_column("SampleID") %>% 
  left_join(group, by = "SampleID") %>%
  column_to_rownames("SampleID") 

cluster_data <- df_merge %>%
  group_by(Compare1) %>%
  filter(row_number() %in% chull(MDS1, MDS2)) %>%
  ungroup()

df2.D<-df_merge %>% filter(Compare2=='D')

cluster_data.D <- df2.D %>%
  group_by(Compare1) %>%
  slice(chull(MDS1, MDS2)) %>%  
  ungroup()

p1 <- ggplot(data = df2.D, aes(x = MDS1, y = MDS2, color = Compare1)) +
  geom_point(aes(shape = Compare4), size = 2, alpha = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3, color = "gray50") +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3, color = "gray50") +
  geom_polygon(data = cluster_data.D, aes(fill = Compare1,colour = Compare1), alpha = 0.2, 
               linewidth = 0.1, linetype = 1, show.legend = FALSE) +
  scale_color_manual(values = my_color) +  
  scale_fill_manual(values = my_color) +   
  theme_bw(base_size = 8) +
  labs(x = "NMDS1", y = "NMDS2",title = paste('Stress =', round(df_nmds_stress, 4))
  ) +
  theme(
    panel.grid.major = element_blank(), 
    panel.grid.minor = element_blank(),
    plot.title = element_text(size = 8, face = "italic"),
    legend.position = "right"          
  )

p1

adonis_1 <- adonis2(otu.xj.distance ~ Compare1, data = group, permutations = 999 ) 
adonis_1 

ggsave("Fig.4a.pdf",p1,width =3.1,height = 2.1)

#Fig.4b---------------------------------------------------
df<- read.csv("Fig.4 target abundance.csv",row.names = 1)
group <- read.csv("group.csv", header = T,row.names = 1)

df2 <- t(df) %>% as.data.frame
df3 <- cbind(df2[rownames(group),],group) %>% pivot_longer(cols = 1:5) %>%
  group_by(name,Compare1,Compare2,Compare3) %>% 
  summarise(mean=mean(value),
            sd=sd(value),
            se=sd/sqrt(length(value))) %>% distinct 

df4 <- filter(df3,Compare2=='D')

library(ggsci)
df4$Compare3<- factor(df4$Compare3,levels=c('CK',"M","SC1_M","SC4_M","P",'SC1_P',"SC4_P"))
df4$name<- factor(df4$name,levels=c("SY-0010-A7","SY-0014-E5","SY-0014-F8","SY-0011-B3","SY-0012-J5"  ))

p1 <- ggplot(df4,aes(x=Compare1,y=mean,fill=name))+ 
  geom_col(width = 0.8, position = "stack",alpha=1) + 
  scale_fill_npg()+#facet_grid(.~Compare3)+
  theme_bw(base_size = 8)+labs(x=NULL,fill=NULL,y = "Abundance (cell/g soil)")+
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        legend.position = "right" )
p1
ggsave("Fig.4b traget abundance.pdf",p1,width = 3.4,height = 2.1)


#Fig.4c---------------------------------------------------
library(magrittr)
library(tidyverse)
library(cowplot)
library(ggplot2)
library(vegan)
library(dplyr)
library(ggsci)
library(reshape2)
library(ggpubr)
rm(list=ls())

my_color <- c("gray","#E99357","#E99357","#F9C851","#F9C851","#F9C851",'#49b3cb','#49b3cb','#49b3cb')

df.D <- read.csv('Fig.4 soil enzyme activites.csv',header=T)

source("sig_diff.R")

sig5 <- sig_diff(group="group",Value="NAG",data_alpha =df.D,method = "ano")
#
p5 <- ggplot() +
  geom_bar(data = sig5, aes(x = Group, y = Mean, fill = Group), 
           stat = "identity", position = position_dodge(width = .7),alpha=0.9,width = 0.7,color = 'black',linewidth = 0.2) +
  geom_errorbar(data = sig5,aes(x = Group, ymin = Mean - sd/2, ymax = Mean + sd/2),
                position = position_dodge(width = .7),linewidth = 0.2,width = 0.3) +
  geom_text(data = sig5,mapping = aes(x = Group, label = Letter, y = Mean + sd/2 + 0.01), 
            position = position_dodge(width = 0.7), size = 2.5) +
  scale_fill_manual(values = my_color) +
  theme_bw(base_size = 8) +
  labs(title = "N-acquiring enzymes") +
  guides(color = "none") +labs(x=NULL,y = "nmol g-1 h-1")+
  theme(panel.grid = element_blank(),
        strip.background = element_blank(),
        strip.placement = "outside",
        legend.position = 'none',
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))+
  geom_hline(yintercept = 0.012, 
             color = "gray",         
             linetype = "dashed",    
             alpha = 1)           
p5

#Fig.4d---------------------------------------------------
sig6 <- sig_diff(group="group",Value="Cacq",data_alpha =df.D,method = "ano")
#
p6 <- ggplot() +
  geom_bar(data = sig6, aes(x = Group, y = Mean, fill = Group), 
           stat = "identity", position = position_dodge(width = .7),alpha=0.9,width = 0.7,color = 'black',linewidth = 0.2) +
  geom_errorbar(data = sig6,aes(x = Group, ymin = Mean - sd/2, ymax = Mean + sd/2),
                position = position_dodge(width = .7),linewidth = 0.2,width = 0.3) +
  geom_text(data = sig6,mapping = aes(x = Group, label = Letter, y = Mean + sd/2+ 0.06), 
            position = position_dodge(width = 0.7), size = 2.5) +
  scale_fill_manual(values = my_color) +
  theme_bw(base_size = 8) +
  labs(title = "C-acquiring enzymes") +
  guides(color = "none") +labs(x=NULL,y = "nmol g-1 h-1")+
  theme(panel.grid = element_blank(),
        strip.background = element_blank(),
        strip.placement = "outside",
        legend.position = 'none',
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))+
  geom_hline(yintercept = 0.244,  
             color = "gray",         
             linetype = "dashed",    
             alpha = 1)           
p6

#Fig.4e---------------------------------------------------
sig7 <- sig_diff(group="group",Value="AP",data_alpha =df.D,method = "ano")
#
p7 <- ggplot() +
  geom_bar(data = sig7, aes(x = Group, y = Mean, fill = Group), 
           stat = "identity", position = position_dodge(width = .7),alpha=0.9,width = 0.7,color = 'black',linewidth = 0.2) +
  geom_errorbar(data = sig7,aes(x = Group, ymin = Mean - sd, ymax = Mean + sd),
                position = position_dodge(width = .7),linewidth = 0.2,width = 0.3) +
  geom_text(data = sig7,mapping = aes(x = Group, label = Letter, y = Mean + sd + 160), 
            position = position_dodge(width = 0.7), size = 2.5) +
  #geom_jitter(data = df.D, aes(x = group, y = AP, fill = group), 
  #            shape = 21,size = 0.5, alpha = 0.7,width = 0.2) +
  scale_fill_manual(values = my_color) +
  theme_bw(base_size = 8) +
  labs(title = "P-acquiring enzymes") +
  guides(color = "none") +labs(x=NULL,y = "nmol g-1 h-1")+
  theme(panel.grid = element_blank(),
        strip.background = element_blank(),
        strip.placement = "outside",
        legend.position = 'none',
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))+
  geom_hline(yintercept = 815.06, 
             color = "gray",         
             linetype = "dashed",   
             alpha = 1)           
p7

library(patchwork)
P1<-p6+p5+p7+plot_annotation(tag_levels="a")
P1
ggsave("Fig.4 soil enzyme drought.pdf",P1,width = 6,height = 2)

#Fig.4h----------------------------------
library(tidyverse)
library(readr)

df<-read.csv("Fig 3 fluorescent intensity.csv")

my_color <- c("gray","#E99357","#F9C851",'#49b3cb')

source("sig_diff.R")

dfG<-df%>%filter(colour == "green")
sig1 <- sig_diff(group="treatment",Value="Mean",data_alpha =dfG,method = "ano")
sig1$Group <- factor(sig1$Group, levels = c("CK","SC4","SC4+M","SC4+P"))

#  Green boxplot 
p_G <- ggplot(dfG, aes(x = treatment, y = Mean)) +
  geom_boxplot(aes(fill = treatment), color = "black",alpha = 0.8, width = 0.6, outlier.shape = NA) +
  geom_jitter(aes(color = treatment), width = 0.22, size = 1.5, alpha = 0.8 ) +
  geom_text(data = sig1, mapping = aes(x = Group, label = Letter, y = Mean + sd*3), size=2.5, inherit.aes = FALSE) +
  scale_color_manual(values = my_color ) +
  scale_fill_manual(values = my_color ) +
  labs(x = NULL, y = "Fluorescent intensity (Green J5)") +
  theme_bw(base_size = 8)+
  theme(panel.grid = element_blank(),
        strip.background = element_blank(),
        strip.placement = "outside",
        legend.position = 'none',
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
print(p_G)

# Red boxplot 
dfR<-df%>%filter(colour == "red")
sig2 <- sig_diff(group="treatment",Value="Mean",data_alpha =dfR,method = "ano")
sig2$Group <- factor(sig1$Group, levels = c("CK","SC4","SC4+M","SC4+P"))

p_R <- ggplot(dfR, aes(x = treatment, y = Mean)) +
  geom_boxplot(aes(fill = treatment), color = "black",alpha = 0.8, width = 0.6, outlier.shape = NA) +
  geom_jitter(aes(color = treatment), width = 0.22, size = 1.5, alpha = 0.8 ) +
  geom_text(data = sig2, mapping = aes(x = Group, label = Letter, y = Mean + sd*4), size=2.5, inherit.aes = FALSE) +
  scale_color_manual(values = my_color ) +
  scale_fill_manual(values = my_color ) +
  labs(x = NULL, y = "Fluorescent intensity (Red E5)") +
  theme_bw(base_size = 8)+
  theme(panel.grid = element_blank(),
        strip.background = element_blank(),
        strip.placement = "outside",
        legend.position = 'none',
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
print(p_R)

library(patchwork)
P2<-p_R/p_G+plot_annotation(tag_levels="a")
P2
ggsave("Fig.4h Fluorescent intensity.pdf",P2,width = 1.9,height = 3.6)

# END----------