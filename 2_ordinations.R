# libraries ----

library(readxl)
library(tidyverse)
library(ggcorrplot)
library(patchwork)
library(factoextra)
library(vegan)
library(dplyr)
library(ape)
library(janitor)
library(tibble)
library(ggrepel)

RP_data <- read_csv("Preprocessed_data/RP_normalized.csv")%>%
  column_to_rownames(var="Feature")

Metadata <- read_csv("Raw_data/Metadata.csv") 

HILIC_data <- read_csv("Preprocessed_data/HILIC_normalized.csv")%>%
  column_to_rownames(var="Feature")

# hierarchical clustering ----

transposed_RP <- t(RP_data)
  
HR_input_RP <- hclust(dist(transposed_RP))

plot(HR_input_RP)


# ordination of RP samples ----

RP_dist_all <- vegdist(transposed_RP, method = 'bray')
PCoA_RP_all <- pcoa(RP_dist_all, correction="cailliez", rn=NULL)

pcoa_RP_scores_all <- as.data.frame(PCoA_RP_all$vectors) %>% 
  rownames_to_column(var = 'Feature') %>% 
  left_join(Metadata, by = 'Feature')

pcoa1_RP_all <- paste0('PCo1 ', round(PCoA_RP_all$values$Rel_corr_eig[1] * 100, 2), '%')
pcoa2_RP_all <- paste0('PCo2 ', round(PCoA_RP_all$values$Rel_corr_eig[2]* 100, 2), '%')
label <- pcoa_RP_scores_all$Depth_ori

pcoa_RP_plot_all <- pcoa_RP_scores_all %>% 
  ggplot() +
  geom_point(aes(x = Axis.1,
                 y = Axis.2,
                 color = Location,
                 size = 4,
                 shape = Depth_ICR )) +
  labs(title = 'RP PCoA (BC)',
       x = pcoa1_RP_all,
       y = pcoa2_RP_all) +
  scale_color_manual(values = c('2_Mellersta' = '#4eb3d3', '4_Inre_Low' = '#b26ec4','3_Inre_High' = '#dd3300', '1_stream' = '#008000' )) +
  scale_shape_manual(values = c(surface =  16, transition_zone = 10, deep_1 = 17 ,deep_2 = 15)) +
  theme(plot.title = element_text(face = 'bold', hjust = 0.5))+
  theme_bw()#+
  #geom_text_repel(aes(x = Axis.1,
   #              y = Axis.2, 
    #             color = Location,
     #            #size = 4,
      #          label = Depth_ori))

pcoa_RP_plot_all

ggsave('Plots/RP_PCoA.svg', dpi = 300, height = 7, width = 8.5)  


# Running permanova ----

Metadata_all <-  read_csv("Raw_data/Metadata.csv") %>%
  column_to_rownames(var="Feature")

Metadata_filtered <- merge(transposed_RP,Metadata_all, by=0, all=F)

RP_permanova <- adonis2(RP_dist_all ~ Location * Depth_ICR, 
                        data = Metadata_filtered,
                        method = 'bray',
                        by ="term",
                        permutations = 999)

RP_permanova

# HILIC hierarchical clustering ----

transposed_HILIC <- t(HILIC_data)

HR_input_HILIC <- hclust(dist(transposed_HILIC))

plot(HR_input_HILIC)


# ordination of HILIC samples ----

HILIC_dist_all <- vegdist(transposed_HILIC, method = 'bray')
PCoA_HILIC_all <- pcoa(HILIC_dist_all, correction="cailliez", rn=NULL)

pcoa_HILIC_scores_all <- as.data.frame(PCoA_HILIC_all$vectors) %>% 
  rownames_to_column(var = 'Feature') %>% 
  left_join(Metadata, by = 'Feature')

pcoa1_HILIC_all <- paste0('PCo1 ', round(PCoA_HILIC_all$values$Rel_corr_eig[1] * 100, 2), '%')
pcoa2_HILIC_all <- paste0('PCo2 ', round(PCoA_HILIC_all$values$Rel_corr_eig[2]* 100, 2), '%')
label <- pcoa_HILIC_scores_all$Depth_ori

pcoa_HILIC_plot_all <- pcoa_HILIC_scores_all %>% 
  ggplot() +
  geom_point(aes(x = Axis.1,
                 y = Axis.2,
                 color = Location,
                 size = 4,
                 shape = Depth_ICR )) +
  labs(title = 'HILIC PCoA (BC)',
       x = pcoa1_HILIC_all,
       y = pcoa2_HILIC_all) +
  scale_color_manual(values = c('2_Mellersta' = '#4eb3d3', '4_Inre_Low' = '#b26ec4','3_Inre_High' = '#dd3300', '1_stream' = '#008000' )) +
  scale_shape_manual(values = c(surface =  16, transition_zone = 10, deep_1 = 17 ,deep_2 = 15)) +
  theme(plot.title = element_text(face = 'bold', hjust = 0.5))+
  theme_bw()#+
#geom_text_repel(aes(x = Axis.1,
#              y = Axis.2, 
#             color = Location,
#            #size = 4,
#          label = Depth_ori))

pcoa_HILIC_plot_all

ggsave('Plots/HILIC_PCoA.svg', dpi = 300, height = 7, width = 8.5)  


# Running permanova ----

Metadata_all <-  read_csv("Raw_data/Metadata.csv") %>%
  column_to_rownames(var="Feature")

Metadata_filtered <- merge(transposed_HILIC,Metadata_all, by=0, all=F)

HILIC_permanova <- adonis2(HILIC_dist_all ~ Location * Depth_ICR, 
                        data = Metadata_filtered,
                        method = 'bray',
                        permutations = 999)

HILIC_permanova


# RP Deep only ----

Deep_metadata <- read_csv("Raw_data/Metadata.csv") %>% 
  filter(!str_detect(Depth_ICR, 'surface')) %>% 
  filter(!str_detect(Depth_ICR, 'transition_zone')) 

Deep_RP_data <- read_csv("Preprocessed_data/RP_normalized.csv")%>%
  column_to_rownames(var="Feature") %>% 
  t()

Deep_RP_data <- as.data.frame(Deep_RP_data) %>% 
  rownames_to_column(var="Feature")

Deep_only_RP <- Deep_metadata %>% 
  left_join(Deep_RP_data, by = 'Feature') %>% 
  column_to_rownames(var = 'Feature') %>% 
  select(contains('FT_'))


# ordination of RP Deep samples ----

RP_DEEP_dist_all <- vegdist(Deep_only_RP, method = 'bray')
PCoA_RP_DEEP_all <- pcoa(RP_DEEP_dist_all, correction="cailliez", rn=NULL)

pcoa_RP_DEEP_scores_all <- as.data.frame(PCoA_RP_DEEP_all$vectors) %>% 
  rownames_to_column(var = 'Feature') %>% 
  left_join(Metadata, by = 'Feature')

pcoa1_RP_DEEP_all <- paste0('PCo1 ', round(PCoA_RP_DEEP_all$values$Rel_corr_eig[1] * 100, 2), '%')
pcoa2_RP_DEEP_all <- paste0('PCo2 ', round(PCoA_RP_DEEP_all$values$Rel_corr_eig[2]* 100, 2), '%')
label <- pcoa_RP_DEEP_scores_all$Depth_ori

pcoa_RP_DEEP_plot_all <- pcoa_RP_DEEP_scores_all %>% 
  ggplot() +
  geom_point(aes(x = Axis.1,
                 y = Axis.2,
                 color = Location,
                 size = 4,
                 shape = Depth_ICR)) +
  labs(title = 'RP PCoA (BC) Deep only',
       x = pcoa1_RP_DEEP_all,
       y = pcoa2_RP_DEEP_all) +
  scale_color_manual(values = c('2_Mellersta' = '#4eb3d3', '4_Inre_Low' = '#b26ec4','3_Inre_High' = '#dd3300', '1_stream' = '#008000' )) +
  scale_shape_manual(values = c(deep_1 = 17 ,deep_2 = 15)) +
  theme(plot.title = element_text(face = 'bold', hjust = 0.5))+
  theme_bw()#+
#geom_text_repel(aes(x = Axis.1,
#              y = Axis.2, 
#             color = Location,
#            #size = 4,
#          label = Depth_ori))

pcoa_RP_DEEP_plot_all

ggsave('Plots/RP_Deep_PCoA.svg', dpi = 300, height = 7, width = 8.5)  

# HILIC Deep only ----

Deep_HILICdata <- read_csv("Preprocessed_data/HILIC_normalized.csv")%>%
  column_to_rownames(var="Feature") %>% 
  t()

Deep_HILICdata <- as.data.frame(Deep_HILICdata) %>% 
  rownames_to_column(var="Feature")

Deep_only_RP <- Deep_metadata %>% 
  left_join(Deep_HILICdata, by = 'Feature') %>% 
  column_to_rownames(var = 'Feature') %>% 
  select(contains('FT_'))


# ordination of RP Deep samples ----

HILICDEEP_dist_all <- vegdist(Deep_only_RP, method = 'bray')
PCoA_HILICDEEP_all <- pcoa(HILICDEEP_dist_all, correction="cailliez", rn=NULL)

pcoa_HILICDEEP_scores_all <- as.data.frame(PCoA_HILICDEEP_all$vectors) %>% 
  rownames_to_column(var = 'Feature') %>% 
  left_join(Metadata, by = 'Feature')

pcoa1_HILICDEEP_all <- paste0('PCo1 ', round(PCoA_HILICDEEP_all$values$Rel_corr_eig[1] * 100, 2), '%')
pcoa2_HILICDEEP_all <- paste0('PCo2 ', round(PCoA_HILICDEEP_all$values$Rel_corr_eig[2]* 100, 2), '%')
label <- pcoa_HILICDEEP_scores_all$Depth_ori

pcoa_HILICDEEP_plot_all <- pcoa_HILICDEEP_scores_all %>% 
  ggplot() +
  geom_point(aes(x = Axis.1,
                 y = Axis.2,
                 color = Location,
                 size = 4,
                 shape = Depth_ICR)) +
  labs(title = 'HILIC PCoA (BC) Deep only',
       x = pcoa1_HILICDEEP_all,
       y = pcoa2_HILICDEEP_all) +
  scale_color_manual(values = c('2_Mellersta' = '#4eb3d3', '4_Inre_Low' = '#b26ec4','3_Inre_High' = '#dd3300', '1_stream' = '#008000' )) +
  scale_shape_manual(values = c(deep_1 = 17 ,deep_2 = 15)) +
  theme(plot.title = element_text(face = 'bold', hjust = 0.5))+
  theme_bw()#+
#geom_text_repel(aes(x = Axis.1,
#              y = Axis.2, 
#             color = Location,
#            #size = 4,
#          label = Depth_ori))

pcoa_HILICDEEP_plot_all

ggsave('Plots/HILIC_Deep_PCoA.svg', dpi = 300, height = 7, width = 8.5)  

# RP Surface only ----

Surf_metadata <- read_csv("Raw_data/Metadata.csv") %>% 
  filter(!str_detect(Depth_ICR, 'deep_1')) %>% 
  filter(!str_detect(Depth_ICR, 'deep_2')) 

Surf_RP_data <- read_csv("Preprocessed_data/RP_normalized.csv")%>%
  column_to_rownames(var="Feature") %>% 
  t()

Surf_RP_data <- as.data.frame(Surf_RP_data) %>% 
  rownames_to_column(var="Feature")

Surf_only_RP <- Surf_metadata %>% 
  left_join(Surf_RP_data, by = 'Feature') %>% 
  column_to_rownames(var = 'Feature') %>% 
  select(contains('FT_'))

RP_Surf_dist_all <- vegdist(Surf_only_RP, method = 'bray')
PCoA_RP_Surf_all <- pcoa(RP_Surf_dist_all, correction="cailliez", rn=NULL)

pcoa_RP_Surf_scores_all <- as.data.frame(PCoA_RP_Surf_all$vectors) %>% 
  rownames_to_column(var = 'Feature') %>% 
  left_join(Surf_metadata, by = 'Feature')

pcoa1_RP_Surf_all <- paste0('PCo1 ', round(PCoA_RP_Surf_all$values$Relative_eig[1] * 100, 2), '%')
pcoa2_RP_Surf_all <- paste0('PCo2 ', round(PCoA_RP_Surf_all$values$Relative_eig[2]* 100, 2), '%')
label <- pcoa_RP_Surf_scores_all$Depth_ori

pcoa_RP_Surf_plot_all <- pcoa_RP_Surf_scores_all %>% 
  ggplot() +
  geom_point(aes(x = Axis.1,
                 y = Axis.2,
                 color = Location,
                 size = 4,
                 shape = Depth_ICR)) +
  labs(title = 'RP PCoA (BC) Surface only',
       x = pcoa1_RP_Surf_all,
       y = pcoa2_RP_Surf_all) +
  scale_color_manual(values = c('2_Mellersta' = '#4eb3d3', '4_Inre_Low' = '#b26ec4','3_Inre_High' = '#dd3300', '1_stream' = '#008000' )) +
  scale_shape_manual(values = c(surface =  16, transition_zone = 10)) +
  theme(plot.title = element_text(face = 'bold', hjust = 0.5))+
  theme_bw()#+
#geom_text_repel(aes(x = Axis.1,
#              y = Axis.2, 
#             color = Location,
#            #size = 4,
#          label = Depth_ori))

pcoa_RP_Surf_plot_all

ggsave('Plots/RP_Surface_PCoA.svg', dpi = 300, height = 7, width = 8.5)  

# HILIC Surface only ----

Surf_metadata <- read_csv("Raw_data/Metadata.csv") %>% 
  filter(!str_detect(Depth_ICR, 'deep_1')) %>% 
  filter(!str_detect(Depth_ICR, 'deep_2')) 

Surf_HILIC_data <- read_csv("Preprocessed_data/HILIC_normalized.csv")%>%
  column_to_rownames(var="Feature") %>% 
  t()

Surf_HILIC_data <- as.data.frame(Surf_HILIC_data) %>% 
  rownames_to_column(var="Feature")

Surf_only_HILIC <- Surf_metadata %>% 
  left_join(Surf_HILIC_data, by = 'Feature') %>% 
  column_to_rownames(var = 'Feature') %>% 
  select(contains('FT_'))

HILIC_Surf_dist_all <- vegdist(Surf_only_HILIC, method = 'bray')
PCoA_HILIC_Surf_all <- pcoa(HILIC_Surf_dist_all, correction="cailliez", rn=NULL)

pcoa_HILIC_Surf_scores_all <- as.data.frame(PCoA_HILIC_Surf_all$vectors) %>% 
  rownames_to_column(var = 'Feature') %>% 
  left_join(Surf_metadata, by = 'Feature')

pcoa1_HILIC_Surf_all <- paste0('PCo1 ', round(PCoA_HILIC_Surf_all$values$Relative_eig[1] * 100, 2), '%')
pcoa2_HILIC_Surf_all <- paste0('PCo2 ', round(PCoA_HILIC_Surf_all$values$Relative_eig[2]* 100, 2), '%')
label <- pcoa_HILIC_Surf_scores_all$Depth_ori

pcoa_HILIC_Surf_plot_all <- pcoa_HILIC_Surf_scores_all %>% 
  ggplot() +
  geom_point(aes(x = Axis.1,
                 y = Axis.2,
                 color = Location,
                 size = 4,
                 shape = Depth_ICR)) +
  labs(title = 'HILIC PCoA (BC) Surface only',
       x = pcoa1_HILIC_Surf_all,
       y = pcoa2_HILIC_Surf_all) +
  scale_color_manual(values = c('2_Mellersta' = '#4eb3d3', '4_Inre_Low' = '#b26ec4','3_Inre_High' = '#dd3300', '1_stream' = '#008000' )) +
  scale_shape_manual(values = c(surface =  16, transition_zone = 10)) +
  theme(plot.title = element_text(face = 'bold', hjust = 0.5))+
  theme_bw()#+
#  geom_text_repel(aes(x = Axis.1,
#                      y = Axis.2, 
#                      color = Location,
#                      #size = 4,
#                      label = Depth_ori))

pcoa_HILIC_Surf_plot_all

ggsave('Plots/HILIC_Surface_PCoA.svg', dpi = 300, height = 7, width = 8.5)  
