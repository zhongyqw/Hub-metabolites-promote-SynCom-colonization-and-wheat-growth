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

#Fig.6c--------------------------------------------
df<-read.csv('Fig.6 yield data.csv',header = T)
df$group<-factor(df$group,level=c('Control','Maclruin','SC5','SC5+M'))
my_color <- c("gray", "#E99357",'#F9C851','#49b3cb')

source("sig_diff.R")
sig1 <- sig_diff(group="group",Value="yield",data_alpha =df,method = "ano")
#
p1 <- ggplot() +
  geom_bar(data = sig1, aes(x = Group, y = Mean, fill = Group), 
           stat = "identity", position = position_dodge(width = .7),alpha=0.9,width = 0.7,color = 'black',linewidth = 0.2) +
  geom_errorbar(data = sig1,aes(x = Group, ymin = Mean - sd, ymax = Mean + sd),
                position = position_dodge(width = .7),linewidth = 0.2,width = 0.3) +
  geom_text(data = sig1,mapping = aes(x = Group, label = Letter, y = Mean + sd + 150), 
            position = position_dodge(width = 0.7), size = 2.5) +
  scale_fill_manual(values = my_color) +
  theme_bw(base_size = 8) +
  guides(color = "none") +labs(x=NULL,y = "Yiled (kg hm-1)")+
  theme(panel.grid = element_blank(),
        strip.background = element_blank(),
        strip.placement = "outside",
        legend.position = 'none',
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))+
  geom_hline(yintercept = 2067, 
             color = "gray",         
             linetype = "dashed",    
             alpha = 1)           
p1
ggsave(p1,file="Fig.6c Yield.pdf",width=1.6,height=2)

#Fig.6d--------------------------------------------
df <- read.csv("Fig.6 data.csv",header = TRUE)
df$Measure<-df$group2

#POD
source("sig_diff.R")
sig1 <- sig_diff(group="group",Value="POD",data_alpha =df,method = "ano")
sig1$Group <- factor(sig1$Group, levels = c("Control","Maclruin","SC5","SC5+M"))
sig1$Measure <- factor(sig1$Measure, levels = c("Jointing","Filling"))

#
pod <- ggplot() +
  geom_bar(data = sig1, aes(x = Group, y = Mean, fill = Group), 
           stat = "identity", position = position_dodge(width = .7),width = 0.7,color = 'black',linewidth = 0.3) +
  geom_errorbar(data = sig1,aes(x = Group, ymin = Mean - sd, ymax = Mean + sd),
                position = position_dodge(width = .7),linewidth = 0.3,width = 0.2) +
  geom_text(data = sig1,mapping = aes(x = Group, label = Letter, y = Mean + sd + 30), 
            position = position_dodge(width = 0.7), size = 2.5) +
  scale_fill_manual(values = my_color) +
  theme_bw(base_size = 8) + facet_grid(.~Measure)+
  guides(color = "none") +labs(x=NULL,y = "POD U g-1")+
  theme(panel.grid = element_blank(),
        strip.background = element_blank(),
        strip.placement = "outside",
        legend.position = 'none',
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))          
pod

#Fig.6e--------------------------------------------
source("sig_diff.R")
sig2 <- sig_diff(group="group",Value="MDA",data_alpha =df,method = "ano")
sig2$Group <- factor(sig2$Group, levels = c("Control","Maclruin","SC5","SC5+M"))
sig2$Measure <- factor(sig2$Measure, levels = c("Jointing","Filling"))

#
mda <- ggplot() +
  geom_bar(data = sig2, aes(x = Group, y = Mean, fill = Group), 
           stat = "identity", position = position_dodge(width = .7),width = 0.7,color = 'black',linewidth = 0.3) +
  geom_errorbar(data = sig2,aes(x = Group, ymin = Mean - sd, ymax = Mean + sd),
                position = position_dodge(width = .7),linewidth = 0.3,width = 0.2) +
  geom_text(data = sig2,mapping = aes(x = Group, label = Letter, y = Mean + sd + 0.6), 
            position = position_dodge(width = 0.7), size = 2.5) +
  scale_fill_manual(values = my_color) +
  theme_bw(base_size = 8) + facet_grid(.~Measure)+
  guides(color = "none") +labs(x=NULL,y = "MDA nmol g-1")+
  theme(panel.grid = element_blank(),
        strip.background = element_blank(),
        strip.placement = "outside",
        legend.position = 'none',
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))   
mda

#Fig.6f--------------------------------------------
sig3 <- sig_diff(group="group",Value="proline",data_alpha =df,method = "ano")
sig3$Group <- factor(sig3$Group,levels = c("Control","Maclruin","SC5","SC5+M"))
sig3$Measure <- factor(sig3$Measure, levels = c("Jointing","Filling"))

#
pro <- ggplot() +
  geom_bar(data = sig3, aes(x = Group, y = Mean, fill = Group), 
           stat = "identity", position = position_dodge(width = .7),width = 0.7,color = 'black',linewidth = 0.3) +
  geom_errorbar(data = sig3,aes(x = Group, ymin = Mean - sd, ymax = Mean + sd),
                position = position_dodge(width = .7),linewidth = 0.3,width = 0.2) +
  geom_text(data = sig3,mapping = aes(x = Group, label = Letter, y = Mean + sd + 20), 
            position = position_dodge(width = 0.7), size = 2.5) +
  scale_fill_manual(values = my_color) +
  theme_bw(base_size = 8) + facet_grid(.~Measure)+
  guides(color = "none") +labs(x=NULL,y = "Proline μg g-1")+
  theme(panel.grid = element_blank(),
        strip.background = element_blank(),
        strip.placement = "outside",
        legend.position = 'none',
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))        
pro

#Fig.6g-------------------------------------------
df <- read.csv("Fig.6 data.csv",header = TRUE)
df$Measure<-df$group2

#NAG
source("sig_diff.R")
sig5 <- sig_diff(group="group",Value="NAG",data_alpha =df,method = "ano")
sig5$Group <- factor(sig5$Group, levels = c("Control","Maclruin","SC5","SC5+M"))
sig5$Measure <- factor(sig5$Measure, levels = c("Jointing","Filling"))
#
nag <- ggplot() +
  geom_bar(data = sig5, aes(x = Group, y = Mean, fill = Group), 
           stat = "identity", position = position_dodge(width = .7),alpha=0.9,width = 0.7,color = 'black',linewidth = 0.2) +
  geom_errorbar(data = sig5,aes(x = Group, ymin = Mean - sd/2, ymax = Mean + sd/2),
                position = position_dodge(width = .7),linewidth = 0.2,width = 0.3) +
  geom_text(data = sig5,mapping = aes(x = Group, label = Letter, y = Mean + sd/2 + 0.5), 
            position = position_dodge(width = 0.7), size = 2.5) +
  scale_fill_manual(values = my_color) +
  theme_bw(base_size = 8) + facet_grid(.~Measure)+
  guides(color = "none") +labs(x=NULL,y = "N-acquiring enzymes nmol g-1 h-1")+
  theme(panel.grid = element_blank(),
        strip.background = element_blank(),
        strip.placement = "outside",
        legend.position = 'none',
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
     
nag


#Fig.6h-------------------------------------------
sig7 <- sig_diff(group="group",Value="AP",data_alpha =df,method = "ano")
sig7$Group <- factor(sig7$Group, levels = c("Control","Maclruin","SC5","SC5+M"))
sig7$Measure <- factor(sig7$Measure, levels = c("Jointing","Filling"))
#
ap <- ggplot() +
  geom_bar(data = sig7, aes(x = Group, y = Mean, fill = Group), 
           stat = "identity", position = position_dodge(width = .7),alpha=0.9,width = 0.7,color = 'black',linewidth = 0.2) +
  geom_errorbar(data = sig7,aes(x = Group, ymin = Mean - sd/2, ymax = Mean + sd/2),
                position = position_dodge(width = .7),linewidth = 0.2,width = 0.3) +
  geom_text(data = sig7,mapping = aes(x = Group, label = Letter, y = Mean + sd/2 + 50), 
            position = position_dodge(width = 0.7), size = 2.5) +
  scale_fill_manual(values = my_color) +
  theme_bw(base_size = 8) + facet_grid(.~Measure)+
  guides(color = "none") +labs(x=NULL,y = "P-acquiring enzymes nmol g-1 h-1")+
  theme(panel.grid = element_blank(),
        strip.background = element_blank(),
        strip.placement = "outside",
        legend.position = 'none',
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
ap

library(patchwork)
P.enzyme<-(pod|mda|pro|nag|ap)+plot_annotation(tag_levels="a")
P.enzyme
ggsave("Fig.6 d-h.pdf",P.enzyme,width = 8.5,height = 2.2)

#Fig.6i-------------------------------------------
library(vegan)
library(tidyverse)
library(cowplot)
library(magrittr)
library(ggsci)
library(ggpubr)

# Bacteria diversity
data <- read.csv('alpha.diversity.index.3r.csv',header=T)
group <- read.csv("group.3r.csv", header = T,row.names = 1)
my_color <- c("gray","#E99357","#F9C851",'#49b3cb')
#Shannon
source("sig_diff.R")
data$Measure<-data$stage
sig1 <- sig_diff(group="Compare3",Value="Shannon",data_alpha =data,method = "ano")
colnames(sig1)[colnames(sig1)=="Measure"] <- "stage" 

data$Compare3<- factor(data$Compare3,levels=c('Control',"M","SC4","SC4+M"))

data1<-filter(data,stage=="Jointing stage")
sig11<-filter(sig1,stage=="Jointing stage")
pp1 <- ggplot(data1)+
  geom_boxplot(mapping=aes(x=Compare3,y=Shannon,fill=Compare3),alpha=0.9,color='black',linewidth=0.3)+
  geom_text(data=sig11,mapping=aes(x=Group,label=Letter,y=Mean+sd+0.05),size=3,color='black')+
  ylab('Shannon index')+xlab(NULL)+
  scale_fill_manual(values = my_color) +facet_grid(.~stage)+
  theme_bw(base_size = 8)+theme(panel.grid = element_blank(),strip.background = element_blank(),
                                legend.position = "none",
                                axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8))
pp1
#Heading stage
data2<-filter(data,stage=="Filling stage")
sig12<-filter(sig1,stage=="Filling stage")
pp2 <- ggplot(data2)+xlab(NULL)+
  geom_boxplot(mapping=aes(x=Compare3,y=Shannon,fill=Compare3),alpha=0.9,color='black',linewidth=0.3)+
  geom_text(data=sig12,mapping=aes(x=Group,label=Letter,y=Mean+sd+0.05),size=3,color='black')+
  ylab('Shannon index')+
  scale_fill_manual(values = my_color) +facet_grid(.~stage)+
  theme_bw(base_size = 8)+theme(panel.grid = element_blank(),strip.background = element_blank(),
                                legend.position = "none",
                                axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8))
pp2

library(patchwork)
PP<-pp1+pp2+plot_annotation(tag_levels="a")
PP
ggsave("Fig.6i.pdf",PP,width = 1.8,height = 5)


#Fig.6k-------------------------------------------

otu <- read.csv("corrected_unit_sample_otu_copies.4t3r_all.csv",row.names = 1)
group <- read.csv('group.3r.csv', header=T, row.names= 1)
otu=otu[,rownames(group)]


gene_precent <- as.data.frame(apply(otu, 2, function(x){x/sum(x)}))
gene_filter <-otu[which(rowSums(gene_precent) >= 0.0001), ]    


group2 <- filter(group,stage=="Jointing stage")
gene_filter <- t(gene_filter)
gene_filter <- gene_filter[rownames(gene_filter)%in%rownames(group2),]

nmds <- metaMDS(gene_filter, distance = 'bray', k = 2)
nmds.stress <- nmds$stress
nmds.point <- data.frame(nmds$point)
sample_site <- nmds.point[1:2]
sample_site$names <- rownames(sample_site)
names(sample_site)[1:2] <- c('NMDS1', 'NMDS2')

sample_site <- merge(sample_site, group, by = 'row.names', all.x = TRUE)
write.csv(sample_site,'Jointing stage_NMDS.csv')

otu.distance <- vegdist(gene_filter, method = 'bray')
Adonis <- adonis2(otu.distance~Compare3,data=group2,
                  distance = "bray",
                  permutations = 999)
Adonis
dune_adonis <- paste0("R²= ",round(Adonis$R2,2), "; P= ", Adonis$`Pr(>F)`)

#Jointing stage
sample_site<-read.csv('Jointing stage_NMDS.csv')
p3 <- ggplot(sample_site,aes(x = NMDS1,y = NMDS2,color = Compare3,group = Compare3,fill = Compare3))+
  geom_point(alpha=1)+
  theme_bw(base_size = 8)+
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        title = element_text(size = 8),
        legend.position = "none")+
  geom_vline(xintercept = 0, color = 'gray', size = 0.4,linetype=2) +   
  geom_hline(yintercept = 0, color = 'gray', size = 0.4,linetype=2) +
  stat_chull(aes(fill=Compare3),geom="polygon",alpha=0.4,show.legend = F)+
  scale_fill_manual(values = my_color)+
  scale_color_manual(values = my_color)+
  labs(title = paste(dune_adonis, "; Stress =", round(nmds.stress, 3)))+
  labs( x = "NMDS1",y = "NMDS2")
p3

#Filling stage
otu <- read.csv("corrected_unit_sample_otu_copies.4t3r_all.csv",row.names = 1)
group <- read.csv('group.3r.csv', header=T, row.names= 1)
otu=otu[,rownames(group)]

gene_precent <- as.data.frame(apply(otu, 2, function(x){x/sum(x)}))
gene_filter <-otu[which(rowSums(gene_precent) >= 0.0001), ]   

group2 <- filter(group,stage=="Filling stage")
gene_filter <- t(gene_filter)
gene_filter <- gene_filter[rownames(gene_filter)%in%rownames(group2),]

nmds <- metaMDS(gene_filter, distance = 'bray', k = 2)
nmds.stress <- nmds$stress
nmds.point <- data.frame(nmds$point)
sample_site <- nmds.point[1:2]
sample_site$names <- rownames(sample_site)
names(sample_site)[1:2] <- c('NMDS1', 'NMDS2')

sample_site <- merge(sample_site, group, by = 'row.names', all.x = TRUE)
write.csv(sample_site,'Heading stage_NMDS.csv')

otu.distance <- vegdist(gene_filter, method = 'bray')
Adonis <- adonis2(otu.distance~Compare3,data=group2,
                  distance = "bray",
                  permutations = 999)
Adonis
dune_adonis <- paste0("R²= ",round(Adonis$R2,2), "; P= ", Adonis$`Pr(>F)`)

#Filling stage
sample_site<-read.csv('Heading stage_NMDS.csv')
p4 <- ggplot(sample_site,aes(x = NMDS1,y = NMDS2,color = Compare3,group = Compare3,fill = Compare3))+
  geom_point(alpha=1)+
  theme_bw(base_size = 8)+
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        title = element_text(size = 8),
        legend.position = "none")+
  geom_vline(xintercept = 0, color = 'gray', size = 0.4,linetype=2) +   
  geom_hline(yintercept = 0, color = 'gray', size = 0.4,linetype=2) +
  stat_chull(aes(fill=Compare3),geom="polygon",alpha=0.4,show.legend = F)+
  scale_fill_manual(values = my_color)+
  scale_color_manual(values = my_color)+
  labs(title = paste(dune_adonis, "; Stress =", round(nmds.stress, 3)))+
  labs(x = "NMDS1",y = "NMDS2")
p4

library(patchwork)
PP<-(pp1+pp2)/(p3+p4)+plot_annotation(tag_levels="a")
PP
ggsave("Fig.6k.pdf",PP,width = 4.6,height = 4.2)

#Fig.6j-------------------------------------------
df<- read.csv("Fig.6 data.csv",row.names = 1)
group <- read.csv("group.csv", header = T,row.names = 1)

df2 <- t(df) %>% as.data.frame
df3 <- cbind(df2[rownames(group),],group) %>% pivot_longer(cols = 1:5) %>%
  group_by(name,Compare1,Compare2,Compare3,stage) %>% 
  summarise(mean=mean(value),
            sd=sd(value),
            se=sd/sqrt(length(value))) %>% distinct 

library(ggsci)
df3$Compare3<- factor(df3$Compare3,levels=c('Control',"M","SC4","SC4+M"))
df3 <- df3 %>% filter(name != 'SY-0010-A7')%>% filter(name != 'SY-0011-B3')
df3$stage <- factor(df3$stage, levels = c("Jointing stage","Filling stage"))
my_color <- c('#F39B7FFF',"#4DBBD5FF","#00A087FF","#3C5488FF")

p.dingzhi <- ggplot(df3,aes(x=Compare3,y=mean,fill=name))+ 
  geom_col(width = 0.8, position = "stack",alpha=1) + 
  scale_fill_manual(values = my_color) + facet_grid(.~stage)+
  theme_bw(base_size = 8)+labs(x=NULL,fill=NULL,y = "Abundance (cell/g soil)")+
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        strip.background = element_blank(),
        legend.position = "right" )
p.dingzhi

ggsave("Fig.6 j.pdf",p.dingzhi,width = 4.5,height = 2.2)

#Fig.6l-------------------------------------------
library(igraph)
library(ggplot2)
library(tidyverse)

adj <- read.table("Whole_network_matrix_0.7_visualization_for_SparCC_result_J.txt",
                  header = TRUE, row.names = 1, sep = "\t",
                  check.names = FALSE)

g <- graph.adjacency(as.matrix(adj), mode = "undirected")
cat("node：", vcount(g), "  edge：", ecount(g), "\n")

# Louvain
set.seed(12345)
comm <- cluster_louvain(g)
memb <- membership(comm)
cat("module：", max(memb), "\n")

# 3.  Zi Pi 
k_in <- sapply(V(g), function(v) {
  nb <- neighbors(g, v)
  sum(memb[nb] == memb[v])          
})

mod_stats <- tapply(k_in, memb, function(x) c(mean = mean(x), sd = sd(x)))

Zi <- sapply(seq_along(V(g)), function(i) {
  m <- as.character(memb[i])
  ms <- mod_stats[[m]]
  if (ms["sd"] > 0) (k_in[i] - ms["mean"]) / ms["sd"] else 0
})

Pi <- sapply(V(g), function(v) {
  nb <- neighbors(g, v)
  deg <- length(nb)
  if (deg == 0) return(NA)           
  tab <- table(factor(memb[nb], levels = unique(memb)))
  1 - sum((tab / deg)^2)            
})

zipi <- data.frame(Node = V(g)$name, Zi = Zi, Pi = Pi, stringsAsFactors = FALSE)
zipi <- zipi %>% filter(!is.na(Pi))  

# 
zipi <- zipi %>%
  mutate(Role = case_when(
    Zi >= 2.5 & Pi >= 0.62 ~ "Network hub",
    Zi >= 2.5 & Pi <  0.62 ~ "Module hub",
    Zi <  2.5 & Pi >= 0.62 ~ "Connector",
    TRUE                    ~ "Peripheral"
  ))

# 
target_otu <- c("OTU3", "OTU41", "OTU91") 
zipi$is_target <- zipi$Node %in% target_otu

# 
write.csv(zipi, "zipi_result_J.csv", row.names = FALSE)

p1 <- ggplot(zipi, aes(x = Pi, y = Zi)) +
  geom_point(data = filter(zipi, !is_target),
             aes(color = Role), size = 1.6, alpha = 0.6) +
  geom_point(data = filter(zipi, is_target),
             color = "red", size = 2) +
  geom_vline(xintercept = 0.62, linetype = "dashed", color = "grey30") +
  geom_hline(yintercept = 2.5,  linetype = "dashed", color = "grey30") +
  geom_text(data = filter(zipi, is_target), aes(label = Node),
            size = 3, color = "red", hjust = -0.15, vjust = -0.4) +
  scale_color_manual(values = c("Peripheral"  = "grey70",
                                "Module hub"  = "#4DBBD5",
                                "Connector"   = "#E99357",
                                "Network hub" = "#3C5488")) +
  labs(x = "Participation coefficient (Pi)",
       y = "Within-module connectivity (Zi)") +
  theme_bw(base_size = 8) +
  theme(panel.grid = element_blank(),
        legend.position = "none",
        plot.title = element_text(hjust = 0.5))
print(p1)
ggsave("Fig.6l1.pdf", p1, width = 8, height = 6)

#Filling stage
adj <- read.table("Whole_network_matrix_0.7_visualization_for_SparCC_result_H.txt",
                  header = TRUE, row.names = 1, sep = "\t",
                  check.names = FALSE)

g <- graph.adjacency(as.matrix(adj), mode = "undirected")
cat("node：", vcount(g), "  edge：", ecount(g), "\n")

# Louvain
set.seed(12345)
comm <- cluster_louvain(g)
memb <- membership(comm)
cat("module：", max(memb), "\n")

# 3.  Zi  Pi 
k_in <- sapply(V(g), function(v) {
  nb <- neighbors(g, v)
  sum(memb[nb] == memb[v])          
})

mod_stats <- tapply(k_in, memb, function(x) c(mean = mean(x), sd = sd(x)))

Zi <- sapply(seq_along(V(g)), function(i) {
  m <- as.character(memb[i])
  ms <- mod_stats[[m]]
  if (ms["sd"] > 0) (k_in[i] - ms["mean"]) / ms["sd"] else 0
})

Pi <- sapply(V(g), function(v) {
  nb <- neighbors(g, v)
  deg <- length(nb)
  if (deg == 0) return(NA)           
  tab <- table(factor(memb[nb], levels = unique(memb)))
  1 - sum((tab / deg)^2)            
})

zipi <- data.frame(Node = V(g)$name, Zi = Zi, Pi = Pi, stringsAsFactors = FALSE)
zipi <- zipi %>% filter(!is.na(Pi))  

#
zipi <- zipi %>%
  mutate(Role = case_when(
    Zi >= 2.5 & Pi >= 0.62 ~ "Network hub",
    Zi >= 2.5 & Pi <  0.62 ~ "Module hub",
    Zi <  2.5 & Pi >= 0.62 ~ "Connector",
    TRUE                    ~ "Peripheral"
  ))


target_otu <- c("OTU3", "OTU41", "OTU91") 
zipi$is_target <- zipi$Node %in% target_otu


print(zipi %>% filter(is_target))


write.csv(zipi, "zipi_result_H.csv", row.names = FALSE)


# 
p2 <- ggplot(zipi, aes(x = Pi, y = Zi)) +
  geom_point(data = filter(zipi, !is_target),
             aes(color = Role), size = 1.6, alpha = 0.6) +
  geom_point(data = filter(zipi, is_target),
             color = "red", size = 2) +
  geom_vline(xintercept = 0.62, linetype = "dashed", color = "grey30") +
  geom_hline(yintercept = 2.5,  linetype = "dashed", color = "grey30") +
  geom_text(data = filter(zipi, is_target), aes(label = Node),
            size = 3, color = "red", hjust = -0.15, vjust = -0.4) +
  scale_color_manual(values = c("Peripheral"  = "grey70",
                                "Module hub"  = "#4DBBD5",
                                "Connector"   = "#E99357",
                                "Network hub" = "#3C5488")) +
  labs(x = "Participation coefficient (Pi)",
       y = "Within-module connectivity (Zi)",
       title = "Filling stage") +
  theme_bw(base_size = 8) +
  theme(panel.grid = element_blank(),
        legend.position = "right",
        plot.title = element_text(hjust = 0.5))
print(p2)
ggsave("Fig.6l2.pdf", p, width = 8, height = 6)

#
library(patchwork)
zipi<-p1+p2+plot_annotation(tag_levels="a")
zipi
ggsave("Fig.6l.pdf",zipi,width = 4,height = 4)

# END----------