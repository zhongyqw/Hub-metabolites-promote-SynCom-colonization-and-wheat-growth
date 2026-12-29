rm(list=ls())

# Fig.2a Network -----------------------------------------------------------
library(tidyverse)
library(WGCNA)
library(psych)
library(reshape2)
library(igraph)

df <- read.csv("rs_all.csv",row.names = 1)
cor = corAndPvalue(t(df),y=NULL,use = "pairwise.complete.obs", 
                   alternative='two.sided',method='pearson')
r = cor$cor 
p = cor$p                      
p = p.adjust(p, method = 'fdr')  

write.table(r,  file = "all_cor_r_matrix.txt",
            sep = "\t", row.names = TRUE, col.names = NA, quote = FALSE)

write.table(p,  file = "all_cor_p_adj_matrix.txt",
            sep = "\t", row.names = TRUE, col.names = NA, quote = FALSE)

r[p > 0.05 | abs(r) < 0.6] = 0 
r[1:135,1:135] <- 0
r[136:1859,136:1859] <- 0

r2 <- r
r2[abs(r2)>0] <- 1

library(igraph)

set.seed(123)

g = graph_from_adjacency_matrix(r2,mode="undirected",weighted=FALSE,diag = FALSE) 
communities <- cluster_fast_greedy(g)
comm_membership <- membership(communities)

node_degree <- degree(g)

module_mean <- tapply(node_degree, comm_membership, mean)
module_sd <- tapply(node_degree, comm_membership, sd)

Zi <- ifelse(module_sd[comm_membership] != 0, (node_degree - module_mean[comm_membership]) / module_sd[comm_membership], 0)

module_connections <- matrix(0, nrow=length(V(g)), ncol=max(comm_membership))

for (v in V(g)) {  
  neighbors_of_v <- neighbors(g, v)  
  modules_of_neighbors <- comm_membership[neighbors_of_v]  
  module_connections[v, ] <- table(factor(modules_of_neighbors, levels=1:max(comm_membership)))}

Pi <- 1 - rowSums((module_connections / node_degree)^2)

zi_pi_metrics <- data.frame(name = V(g)$name, Zi = Zi, Pi = Pi,mode=comm_membership)

zi_pi_metrics$type <- ifelse(zi_pi_metrics$Zi > 2.5 & zi_pi_metrics$Pi < 0.62, "Module hubs",                              
                             ifelse(zi_pi_metrics$Zi < 2.5 & zi_pi_metrics$Pi > 0.62, "Connectors",                                     
                                    ifelse(zi_pi_metrics$Zi > 2.5 & zi_pi_metrics$Pi > 0.62, "Network hubs", "Peripherals")))

g = graph_from_adjacency_matrix(r,mode="undirected",weighted=TRUE,diag = FALSE) 
g = delete_vertices(g, names(degree(g)[degree(g) == 0])) 

node_list = data.frame(
  name = names(V(g)))  
node <- merge(node_list, zi_pi_metrics, by = "name", all.x = TRUE)

E(g)$corr = E(g)$weight    
E(g)$weight = abs(E(g)$weight) 
edge = data.frame(as_edgelist(g))                     
edge_list = data.frame(
  source = edge[[1]],
  target = edge[[2]],
  weight = E(g)$weight,
  correlation = E(g)$corr
)
edge_list$np <- ifelse(edge_list$correlation>0,"positive","negative")
write.csv(node,"node_rs_all.csv")
write.csv(edge_list,"edge_rs_all.csv")

# Fig.2b 4 Metabolites----------------------------------------------------------

sig.df3<-read.csv('sig.df3.csv',row.names = 1)

sig.df3$Measure<-factor(sig.df3$Measure,levels = c('Jointing stage','Heading stage','Filling stage'))

my_color=c('N'="#3C9BC9",'ND'="#FC757B",'D'="#FAA26F",'CK'="gray")

pp3 <- ggplot(data = sig.df3, aes(x = plant, y = Mean, fill= Group))+
  geom_bar(stat = "identity", position = position_dodge(width = .75), alpha=0.9,width = 0.75,color = 'black',linewidth=0.2) +
  geom_errorbar(aes(ymin=Mean,ymax=Mean+sd/2),
                position=position_dodge(width = .75),linewidth=0.2,width=0.3)+
  geom_text(data = sig.df3, aes(x = plant, y = Mean + sd/2 + 2135755, label = Letter), 
            size = 2.5, position = position_dodge(width = 0.75)) +  
  facet_grid(type~ Measure, scales = "free_y")+
  scale_fill_manual(values = my_color)+
  theme_bw(base_size = 10)+
  theme(panel.grid = element_blank(),
        axis.text.y = element_text(size = 6),
        legend.position = "right",
        strip.background = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))+
  ylab("Metabolite features abundance")+xlab("")
pp3

ggsave("Fig.2b.pdf",pp3,width = 5.8,height = 5.1)

# Fig.2d-------------------------------------------------------------------------
library(pheatmap)

data1<-read.csv('Fig.2d data metabolic_distance_matrix.csv',row.names = 1,header = T)
head(data1)

my_color <- c("#B0D6A9","#FAA26F","#3C9BC9","#FC757B")
heat_col <- colorRampPalette(my_color)(100)

pdf("Fig.2d metabolic_distance_matrix.pdf",width = 4.5,height = 4)
pheatmap(data1,  
         color = colorRampPalette(c("#3C9BC9",'white',"#FC757B"))(100), 
         #border_color = "black",  
         #scale = "column", 
         cluster_rows = T, 
         #clustering_distance_rows = "minkowski",
         cluster_cols = T, 
         legend = TRUE, 
         legend_breaks = c(-1, 0, 1), 
         legend_labels = c("low","","high"), 
         show_rownames = TRUE, 
         show_colnames = TRUE, 
         #annotation_row = anno_row,   
         annotation_legend = TRUE,    
         #annotation_names_row = TRUE, 
         fontsize = 8 
)
dev.off()

# Fig.2e ----------------------------------------------------------
library(ggplot2)
library(tidyr)
library(dplyr)  

df <- read.csv('Fig.2e data 7 strains function.csv', header = TRUE)
df <- df[, 1:7]


df_long <- pivot_longer(df, cols = -ID, names_to = "Trait", values_to = "Value")


df_long <- df_long %>%
  group_by(Trait) %>%
  mutate(Value_norm = (Value - min(Value)) / (max(Value) - min(Value))) %>%
  ungroup()


desired_order <- c( "SY-0012-J6", "SY-0012-J5", "SY-0017-H7",
                    "SY-0011-B3", "SY-0014-F8", "SY-0014-E5", "SY-0010-A7")
df_long$ID <- factor(df_long$ID, levels = desired_order)

df_long$Trait <- factor(df_long$Trait, levels = c("N.fixation", "P.solubilization", "K.solubilization", "Siderophore", "ACC.production", "IAA.production"))


p <- ggplot(df_long, aes(x = Trait, y = ID)) +
  geom_point(aes(size = Value_norm, color = Value_norm)) +
  scale_color_gradientn(
    colors = c('#129DF0', "#BFE7B5", '#FFF896', '#F4825E', '#EC554C'),
    name = "Normalized Value",
    limits = c(0, 1),
    breaks = c(0, 0.5, 1),
    labels = c("0", "0.5", "1")
  ) +
  scale_size_continuous(
    range = c(2, 7),
    name = "Normalized Value",
    breaks = c(0, 0.5, 1),
    labels = c("0", "0.5", "1")
  ) +
  theme_minimal(base_size = 10) +
  labs(x = "", y = "") +
  theme(
    panel.grid.major = element_line(color = "grey90", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 10, color = "black"),
    axis.text.y = element_text(size = 10, color = "black"),
    legend.position = "right",
    legend.key.size = unit(0.4, "cm"),
    legend.title = element_text(size = 8),
    legend.text  = element_text(size = 7),
    plot.margin  = margin(10, 10, 10, 10)
  )

print(p)

ggsave("Fig.2e data 7 strains function.pdf", plot = p, width = 4.3, height = 4.2)

# Fig.2f ---------------------------------------------------------

strains <- c("SY0010.A7", "SY0014.F8", "SY0014.E5", "SY0011.B3",
             "SY0017.H7", "SY0012.J5", "SY0012.J6")
metabolites <- c("Adenosine", "Pyruvaldehyde", "Purine", "Maclurin")

raw <- matrix(c(
  "10",  "10",  "10",  "500",
  "10",  "10",  "10",  "500",
  "/",   "/",   "/",   "/",
  "10",  "/",   "/",   "/",
  "/",   "/",   "/",   "/",
  "10",  "10-", "10",  "500",
  "/",   "10",  "10",  "500"
), nrow = 7, byrow = TRUE)

df <- data.frame(
  Strain     = rep(strains, each = 4),
  Metabolite = rep(metabolites, times = 7),
  Raw        = as.vector(t(raw)),
  stringsAsFactors = FALSE
)


df$Value <- ifelse(df$Raw == "/",  0,
                   ifelse(df$Raw == "10-", 10,
                          as.numeric(df$Raw)))

df$Type <- ifelse(df$Raw == "/",  "No effect",
                  ifelse(df$Raw == "10-", "Inhibition",
                         "Promotion"))


df$Metabolite <- factor(df$Metabolite, 
                        levels = c("Adenosine", "Pyruvaldehyde", "Purine", "Maclurin"))


df$Strain <- factor(df$Strain, 
                    levels = c("SY0010.A7", "SY0014.E5", "SY0014.F8", 
                               "SY0011.B3", "SY0017.H7", "SY0012.J5", "SY0012.J6"))

df$Strain <- factor(df$Strain, levels = rev(levels(df$Strain)))

library(ggplot2)

p <- ggplot(df, aes(x = Metabolite, y = Strain)) +
  geom_point(aes(size = Value, color = Type)) +   
  scale_size_continuous(
    range = c(3, 6),                
    breaks = c(0, 10, 500),
    labels = c("0", "10", "500"),
    name = "Concentration"
  ) +
  scale_color_manual(
    values = c("Promotion"  = "#FC757B",
               "Inhibition" = "#B0D6A9",
               "No effect"  = "#E0E0E0"),
    name = "Interaction"
  ) +
  theme_minimal(base_size = 10) +
  labs(x = "", y = "") +
  theme(
    panel.grid.major = element_line(color = "grey90", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1,
                               size = 9, color = "black"),
    axis.text.y = element_text(size = 9, color = "black"),
    legend.position = "right",
    legend.key.size = unit(0.4, "cm"),
    legend.title = element_text(size = 8),
    legend.text  = element_text(size = 7),
    plot.margin  = margin(10, 10, 10, 10)
  )
p

ggsave("Fig.2f strains-metabolite.pdf", plot = p, width = 4, height = 4.1)

# END-------------
