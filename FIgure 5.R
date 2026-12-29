#Fig.5b-------------------------------------------
#install.packages("UpSetR")
library(UpSetR)
library(ggplot2)
library(readxl)
library(tibble)

dat <- read.csv("Fig.5 cluster_count.csv", header = TRUE, row.names = 1, check.names = FALSE)

strain_vec <- c(
  "Bacillus_stercoris_A7",
  "Pseudomonas_glycinae_F8",
  "Achromobacter_marplatensis_B3",
  "Microbacterium_phyllosphaerae_J5",
  "Agrobacterium_tumefaciens_E5"
)


strain_vec <- c(
  "A7",
  "F8",
  "B3",
  "J5",
  "E5"
)

dat <- dat[, strain_vec]


set_colors <- c(
  "Bacillus_stercoris_A7"        = "#1F4E79",
  "Pseudomonas_glycinae_F8"      = "#008B8B",
  "Achromobacter_marplatensis_B3"= "#7D3C98",
  "Microbacterium_phyllosphaerae_J5" = "#F1C40F",
  "Agrobacterium_tumefaciens_E5" = "#E85C8D"
)

set_colors <- c(
  "A7"        = "#1F4E79",
  "F8"      = "#008B8B",
  "B3"= "#7D3C98",
  "J5" = "#F1C40F",
  "E5" = "#E85C8D"
)

# 
pdf("5 strains_gene_cluster_upset_new.pdf", width = 5, height = 3, onefile = FALSE)

upset(
  dat,
  sets = strain_vec,
  keep.order = TRUE,
  sets.bar.color = set_colors,      
  order.by = "freq",
  nintersects = 25,
  mb.ratio = c(0.65, 0.35),
  matrix.color = "black",
  main.bar.color = "#505050",
  point.size = 1,        
  line.size = 0.2,      
  mainbar.y.label = "Number of gene clusters",
  sets.x.label = "Total gene clusters",
  text.scale = 1,
  show.numbers = "yes"
)

dev.off()

#Fig.5c-------------------------------------------
library(tidyverse)
library(FactoMineR)
library(factoextra)

swiss_filter <- read.csv("5strains_KO.csv",header=T,row.names=1)

num_matrix <- swiss_filter %>%
  select(`F8`,`E5`,`J5`, `B3`, `A7`) %>%
  t() %>%
  as.data.frame()

pca <- PCA(num_matrix, scale.unit = TRUE, ncp = 3, graph = FALSE)
# Extract eigenvalues/variances
get_eig(pca)
# Visualize eigenvalues/variances
p1<-fviz_screeplot(pca, addlabels = TRUE, ylim = c(0, 70))
p1
ggsave("PCA eigenvalues.pdf", p1, width = 8, height = 6)
# Extract the results for variables
var <- get_pca_var(pca)
var
# Coordinates of variables
head(var$coord)
# Contribution of variables
head(var$contrib)

p1<-fviz_pca_ind(pca, col.ind = "cos2",
                 gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
                 repel = TRUE )+ # Avoid text overlapping (slow if many points)
  theme_bw(base_size = 10) +
  theme(
    panel.border = element_rect(linewidth = 0.5), 
    panel.background = element_blank()
  )
p1
ggsave("PCA plot.pdf", p1, width = 4, height = 3.5)
#
p2<-fviz_pca_biplot(pca, col.var="contrib",
                    gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
                    repel = TRUE)
p2

# Contributions of variables to PC1
fviz_contrib(pca, choice = "var", axes = 1, top = 15)
# Contributions of variables to PC2
fviz_contrib(pca, choice = "var", axes = 2, top = 15)
# Contributions of variables to PC2
fviz_contrib(pca, choice = "var", axes = 3, top = 15)

# Extract the results for individuals
ind <- get_pca_ind(pca)
ind
head(ind$coord)
write.table(ind$coord, 'pc1pc2-Ko.txt',sep = '\t')

library("export")
graph2ppt(p1,file="Fig.5c.pptx",width=4.5,height=4)

#Fig.4d----------------------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

enrich <- read.csv("top25_l3.csv", check.names = FALSE)   
mat    <- read.csv("top35_level3_KOcount_matrix.csv",
                   check.names = FALSE)                    

#
mat_clean <- mat[, c("level3_pathway_id", setdiff(colnames(mat), 
                                                  c("level3_pathway_name","level1_pathway_name","level2_pathway_name")))]

dat <- merge(
  enrich[, c("level3_pathway_id", "level3_pathway_name",
             "n_KO", "level1_pathway_name", "level2_pathway_name")],
  mat_clean,
  by = "level3_pathway_id"
)

dat <- dat[!duplicated(dat$level3_pathway_name), ]   


level2_order <- c("Membrane transport","Signal transduction","Cellular community - prokaryotes","Nucleotide metabolism",
                  "Carbohydrate metabolism","Amino acid metabolism","Energy metabolism",
                  "Metabolism of cofactors and vitamins","Xenobiotics biodegradation and metabolism",
                  "Cell motility","Glycan biosynthesis and metabolism")

dat <- dat %>%
  mutate(level2_pathway_name = factor(level2_pathway_name, levels = level2_order)) %>%
  arrange(level2_pathway_name, desc(n_KO)) %>%
  mutate(pathway = factor(level3_pathway_name, levels = rev(unique(level3_pathway_name))))

strain_order <- c("E5","J5","B3","F8","A7")

mat_wide <- dat %>% select(all_of(strain_order))

scale_row <- function(x){
  (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
}

mat_scaled <- t(apply(mat_wide, MARGIN = 1, FUN = scale_row)) %>% as.data.frame()

dat_scaled <- dat %>%
  select(-all_of(strain_order)) %>%
  cbind(mat_scaled)

heat_df <- dat_scaled %>%
  pivot_longer(all_of(strain_order), names_to = "strain", values_to = "z_score") %>%
  mutate(strain = factor(strain, levels = strain_order))


colnames(heat_df)


lv1 <- unique(dat$level2_pathway_name)
pal_lv1 <- setNames(
  c(
    "#E69F00", 
    "#56B4E9", 
    "#009E73",
    "#CC79A7", 
    "#0072B2", 
    "#D55E00", 
    "#999999", 
    "#F0E442", 
    "#882255", 
    "#332288", 
    "#44AA99"  
  )[seq_along(lv1)],
  lv1
)

# p_strip
p_strip <- ggplot(dat, aes(x = 1, y = pathway, fill = level2_pathway_name)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_manual(values = pal_lv1) +
  theme_void() +
  theme(plot.margin = margin(0, 0, 0, 0))
p_strip
# p_heat
p_heat <- ggplot(heat_df, aes(x = strain, y = pathway, fill = z_score)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_gradient2(
    low="#49b3cb",
    mid="white",
    high="#F9C851",
    name = "Z score"
  ) +
  scale_x_discrete(position = "top") +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.y = element_blank(),
    axis.title = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 0, size = 9),
    panel.grid = element_blank(),
    legend.position = "right",
    plot.margin = margin(0, 0, 0, 0)
  )
p_heat
write.csv(heat_df,'Fig.5d data in plot heatmap.csv')
# p_bubble
p_bubble <- ggplot(dat, aes(x = n_KO, y = pathway)) +
  geom_point(aes(size = n_KO, color = level2_pathway_name), alpha = 0.85) +
  scale_size_continuous(range = c(1, 4.5), name = "n_KO\n(pathway coverage)") +
  scale_color_manual(values = pal_lv1, name = "KEGG Level2") +
  scale_x_continuous(name = "KO count") +
  theme_minimal(base_size = 10) +
  theme(
    axis.text.y = element_text(size = 8),
    axis.title.y = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    plot.margin = margin(0, 0, 0, 0)
  )
p_bubble
write.csv(dat,'Fig.5d data in plot.csv')
# 
p_final <-  p_bubble +p_heat +
  plot_layout(widths = c( 2.5, 1.2)) +
  plot_annotation(tag_levels = "a")   
p_final
ggsave("Fig.5d KEGG_heatmap_bubble.pdf", p_final, width = 6.5, height = 5.3)

#----------------END----------------