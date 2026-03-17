# Libraries ----

library(tidyverse)
library(readxl)
library(KEGGREST)
library(ggplot2)
library(patchwork)
library(reshape2)
library(pheatmap)
# load data -----

Stream_metadata <- read_csv("Raw_data/Metadata.csv") %>% 
  filter(!str_detect(Depth_ICR, 'surface')) %>% 
  filter(!str_detect(Depth_ICR, 'transition_zone')) %>% 
  filter(str_detect(Location, '1_stream')) 

Stream_RP_data <- read_csv("Preprocessed_data/RP_normalized.csv")%>%
  column_to_rownames(var="Feature") %>% 
  t()

Stream_HILIC_data <- read_csv("Preprocessed_data/HILIC_normalized.csv")%>%
  column_to_rownames(var="Feature") %>% 
  t()

Inre_LW_metadata <- read_csv("Raw_data/Metadata.csv") %>% 
  filter(!str_detect(Depth_ICR, 'surface')) %>% 
  filter(!str_detect(Depth_ICR, 'transition_zone')) %>% 
  filter(str_detect(Location, '4_Inre_Low')) 

Inre_LW_RP_data <- read_csv("Preprocessed_data/RP_normalized.csv")%>%
  column_to_rownames(var="Feature") %>% 
  t()

Inre_LW_HILIC_data <- read_csv("Preprocessed_data/HILIC_normalized.csv")%>%
  column_to_rownames(var="Feature") %>% 
  t()

# Stream RP Filtering data ----

Stream_RP_data <- as.data.frame(Stream_RP_data) %>% 
  rownames_to_column(var="Feature")

Stream_Deep1_RP <- Stream_metadata %>% 
  filter(str_detect(Depth_ICR, 'deep_1')) %>% 
  left_join(Stream_RP_data, by = 'Feature') %>% 
  column_to_rownames(var = 'Feature') %>% 
  select(contains('FT_')) %>% 
  as.data.frame() %>% 
  t()
  

Stream_Deep1_RP <- 10^Stream_Deep1_RP

Stream_Deep2_RP <- Stream_metadata %>% 
  filter(str_detect(Depth_ICR, 'deep_2')) %>% 
  left_join(Stream_RP_data, by = 'Feature') %>% 
  column_to_rownames(var = 'Feature') %>% 
  select(contains('FT_')) %>% 
  as.data.frame() %>% 
  t()
  

Stream_Deep2_RP <- 10^Stream_Deep2_RP

Stream_da_res_RP <- tibble(FeatureID = NA, comp_abundance = NA,Log2FC = NA, p.value=NA, .rows = nrow(Stream_Deep1_RP))

# Stream RP differential metabolites ----

for(i in 1:nrow(Stream_da_res_RP)){
  
  Stream_da_res_RP$FeatureID[i] <- rownames(Stream_Deep1_RP)[i]
  
  if(mean(Stream_Deep1_RP[i,])> mean(Stream_Deep2_RP[i,])){
    Stream_da_res_RP$comp_abundance[i] <- 'Deep1_abundant'
  } else {
    Stream_da_res_RP$comp_abundance[i] <- 'Deep2_abundant'
  }
}


for(i in 1:nrow(Stream_da_res_RP)){
  
  mean_stream_Deep1_i <- mean(Stream_Deep1_RP[i,])
  mean_stream_Deep2_i <- mean(Stream_Deep2_RP[i,])
  
  log2FC_i <- log2(mean_stream_Deep1_i /mean_stream_Deep2_i )
  
  Stream_da_res_RP$FeatureID[i] <- rownames(Stream_Deep1_RP)[i]
  Stream_da_res_RP$Log2FC[i] <- log2FC_i
  
}
  
for(i in 1:nrow(Stream_da_res_RP)){
  
  ttest_res <- t.test(Stream_Deep1_RP[i,], Stream_Deep2_RP[i,])
  Stream_da_res_RP$FeatureID[i] <- rownames(Stream_Deep1_RP)[i]
  Stream_da_res_RP$p.value[i] <- ttest_res$p.value
  
}  

Stream_deep_RP_res <- Stream_da_res_RP %>% 
  mutate(pval_adj = p.adjust(p.value, method = 'fdr')) %>% 
  mutate (signature = case_when(
    Log2FC > 1 & pval_adj < 0.05 ~ 1,
    Log2FC < -1 & pval_adj < 0.05 ~ 2,
    TRUE~ 0
  )
)


# Stream HILIC Filtering data ----

Stream_HILIC_data <- as.data.frame(Stream_HILIC_data) %>% 
  rownames_to_column(var="Feature")

Stream_Deep1_HILIC <- Stream_metadata %>% 
  filter(str_detect(Depth_ICR, 'deep_1')) %>% 
  left_join(Stream_HILIC_data, by = 'Feature') %>% 
  column_to_rownames(var = 'Feature') %>% 
  select(contains('FT_')) %>% 
  as.data.frame() %>% 
  t()


Stream_Deep1_HILIC <- 10^Stream_Deep1_HILIC

Stream_Deep2_HILIC <- Stream_metadata %>% 
  filter(str_detect(Depth_ICR, 'deep_2')) %>% 
  left_join(Stream_HILIC_data, by = 'Feature') %>% 
  column_to_rownames(var = 'Feature') %>% 
  select(contains('FT_')) %>% 
  as.data.frame() %>% 
  t()


Stream_Deep2_HILIC <- 10^Stream_Deep2_HILIC

Stream_da_res_HILIC <- tibble(FeatureID = NA, comp_abundance = NA,Log2FC = NA, p.value=NA, .rows = nrow(Stream_Deep1_HILIC))


# Stream HILIC differential metabolites ----

for(i in 1:nrow(Stream_da_res_HILIC)){
  
  Stream_da_res_HILIC$FeatureID[i] <- rownames(Stream_Deep1_HILIC)[i]
  
  if(mean(Stream_Deep1_HILIC[i,])> mean(Stream_Deep2_HILIC[i,])){
    Stream_da_res_HILIC$comp_abundance[i] <- 'Deep1_abundant'
  } else {
    Stream_da_res_HILIC$comp_abundance[i] <- 'Deep2_abundant'
  }
}


for(i in 1:nrow(Stream_da_res_HILIC)){
  
  mean_stream_Deep1_i <- mean(Stream_Deep1_HILIC[i,])
  mean_stream_Deep2_i <- mean(Stream_Deep2_HILIC[i,])
  
  log2FC_i <- log2(mean_stream_Deep1_i /mean_stream_Deep2_i )
  
  Stream_da_res_HILIC$FeatureID[i] <- rownames(Stream_Deep1_HILIC)[i]
  Stream_da_res_HILIC$Log2FC[i] <- log2FC_i
  
}

for(i in 1:nrow(Stream_da_res_HILIC)){
  
  ttest_res <- t.test(Stream_Deep1_HILIC[i,], Stream_Deep2_HILIC[i,])
  Stream_da_res_HILIC$FeatureID[i] <- rownames(Stream_Deep1_HILIC)[i]
  Stream_da_res_HILIC$p.value[i] <- ttest_res$p.value
  
}  

Stream_deep_HILIC_res <- Stream_da_res_HILIC %>% 
  mutate(pval_adj = p.adjust(p.value, method = 'fdr')) %>% 
  mutate (signature = case_when(
    Log2FC > 1 & pval_adj < 0.05 ~ 1,
    Log2FC < -1 & pval_adj < 0.05 ~ 2,
    TRUE~ 0
  )
  )

# Stream deep Volcano plots ----

Stream_deep_final <- rbind(Stream_deep_RP_res,Stream_deep_HILIC_res)

Stream_deep_final$signature [Stream_deep_final$signature == '1'] <- 'Deep_1'
Stream_deep_final$signature [Stream_deep_final$signature == '2'] <- 'Deep_2'
Stream_deep_final$signature [Stream_deep_final$signature == '0'] <- 'no_change'

# Stream volcano plots ----

ggplot(data = Stream_deep_final, aes(x = Log2FC,y = -log10(pval_adj), colour=signature,label = FeatureID)) +
  geom_point(alpha=0.5, size=2, stroke = 0.25) +
  scale_color_manual(values=c("#0000FF", "#FF0000","#E0E0E0"))+
  xlim(c(-6, 6)) + ylim(c(0, 4))+
  geom_vline(xintercept=c(-1,1),lty=4,col="black",lwd=0.8) +
  geom_hline(yintercept = 1.301,lty=4,col="black",lwd=0.8) +
  labs(x="log2(fold change)", y="-log10 (p-value)", title="Differential metabolites Stream Deep1 vs Deep2") +
  theme_bw()+ 
  theme(plot.title = element_text(hjust = 0.5), legend.position="right",legend.title = element_blank())

ggsave('Plots/Volcano_Stream_deep1_vs_deep2.svg', dpi = 300, height = 6, width = 7.5)  

################################################################################

# Inre_LW RP Filtering data ----

Inre_LW_RP_data <- as.data.frame(Inre_LW_RP_data) %>% 
  rownames_to_column(var="Feature")

Inre_LW_Deep1_RP <- Inre_LW_metadata %>% 
  filter(str_detect(Depth_ICR, 'deep_1')) %>% 
  left_join(Inre_LW_RP_data, by = 'Feature') %>% 
  column_to_rownames(var = 'Feature') %>% 
  select(contains('FT_')) %>% 
  as.data.frame() %>% 
  t()


Inre_LW_Deep1_RP <- 10^Inre_LW_Deep1_RP

Inre_LW_Deep2_RP <- Inre_LW_metadata %>% 
  filter(str_detect(Depth_ICR, 'deep_2')) %>% 
  left_join(Inre_LW_RP_data, by = 'Feature') %>% 
  column_to_rownames(var = 'Feature') %>% 
  select(contains('FT_')) %>% 
  as.data.frame() %>% 
  t()


Inre_LW_Deep2_RP <- 10^Inre_LW_Deep2_RP

Inre_LW_da_res_RP <- tibble(FeatureID = NA, comp_abundance = NA,Log2FC = NA, p.value=NA, .rows = nrow(Inre_LW_Deep1_RP))

# Inre_LW RP differential metabolites ----

for(i in 1:nrow(Inre_LW_da_res_RP)){
  
  Inre_LW_da_res_RP$FeatureID[i] <- rownames(Inre_LW_Deep1_RP)[i]
  
  if(mean(Inre_LW_Deep1_RP[i,])> mean(Inre_LW_Deep2_RP[i,])){
    Inre_LW_da_res_RP$comp_abundance[i] <- 'Deep1_abundant'
  } else {
    Inre_LW_da_res_RP$comp_abundance[i] <- 'Deep2_abundant'
  }
}


for(i in 1:nrow(Inre_LW_da_res_RP)){
  
  mean_Inre_LW_Deep1_i <- mean(Inre_LW_Deep1_RP[i,])
  mean_Inre_LW_Deep2_i <- mean(Inre_LW_Deep2_RP[i,])
  
  log2FC_i <- log2(mean_Inre_LW_Deep1_i /mean_Inre_LW_Deep2_i )
  
  Inre_LW_da_res_RP$FeatureID[i] <- rownames(Inre_LW_Deep1_RP)[i]
  Inre_LW_da_res_RP$Log2FC[i] <- log2FC_i
  
}

for(i in 1:nrow(Inre_LW_da_res_RP)){
  
  ttest_res <- t.test(Inre_LW_Deep1_RP[i,], Inre_LW_Deep2_RP[i,])
  Inre_LW_da_res_RP$FeatureID[i] <- rownames(Inre_LW_Deep1_RP)[i]
  Inre_LW_da_res_RP$p.value[i] <- ttest_res$p.value
  
}  

Inre_LW_deep_RP_res <- Inre_LW_da_res_RP %>% 
  mutate(pval_adj = p.adjust(p.value, method = 'fdr')) %>% 
  mutate (signature = case_when(
    Log2FC > 1 & pval_adj < 0.05 ~ 1,
    Log2FC < -1 & pval_adj < 0.05 ~ 2,
    TRUE~ 0
  )
  )


# Inre_LW HILIC Filtering data ----

Inre_LW_HILIC_data <- as.data.frame(Inre_LW_HILIC_data) %>% 
  rownames_to_column(var="Feature")

Inre_LW_Deep1_HILIC <- Inre_LW_metadata %>% 
  filter(str_detect(Depth_ICR, 'deep_1')) %>% 
  left_join(Inre_LW_HILIC_data, by = 'Feature') %>% 
  column_to_rownames(var = 'Feature') %>% 
  select(contains('FT_')) %>% 
  as.data.frame() %>% 
  t()


Inre_LW_Deep1_HILIC <- 10^Inre_LW_Deep1_HILIC

Inre_LW_Deep2_HILIC <- Inre_LW_metadata %>% 
  filter(str_detect(Depth_ICR, 'deep_2')) %>% 
  left_join(Inre_LW_HILIC_data, by = 'Feature') %>% 
  column_to_rownames(var = 'Feature') %>% 
  select(contains('FT_')) %>% 
  as.data.frame() %>% 
  t()


Inre_LW_Deep2_HILIC <- 10^Inre_LW_Deep2_HILIC

Inre_LW_da_res_HILIC <- tibble(FeatureID = NA, comp_abundance = NA,Log2FC = NA, p.value=NA, .rows = nrow(Inre_LW_Deep1_HILIC))


# Inre_LW HILIC differential metabolites ----

for(i in 1:nrow(Inre_LW_da_res_HILIC)){
  
  Inre_LW_da_res_HILIC$FeatureID[i] <- rownames(Inre_LW_Deep1_HILIC)[i]
  
  if(mean(Inre_LW_Deep1_HILIC[i,])> mean(Inre_LW_Deep2_HILIC[i,])){
    Inre_LW_da_res_HILIC$comp_abundance[i] <- 'Deep1_abundant'
  } else {
    Inre_LW_da_res_HILIC$comp_abundance[i] <- 'Deep2_abundant'
  }
}


for(i in 1:nrow(Inre_LW_da_res_HILIC)){
  
  mean_Inre_LW_Deep1_i <- mean(Inre_LW_Deep1_HILIC[i,])
  mean_Inre_LW_Deep2_i <- mean(Inre_LW_Deep2_HILIC[i,])
  
  log2FC_i <- log2(mean_Inre_LW_Deep1_i /mean_Inre_LW_Deep2_i )
  
  Inre_LW_da_res_HILIC$FeatureID[i] <- rownames(Inre_LW_Deep1_HILIC)[i]
  Inre_LW_da_res_HILIC$Log2FC[i] <- log2FC_i
  
}

for(i in 1:nrow(Inre_LW_da_res_HILIC)){
  
  ttest_res <- t.test(Inre_LW_Deep1_HILIC[i,], Inre_LW_Deep2_HILIC[i,])
  Inre_LW_da_res_HILIC$FeatureID[i] <- rownames(Inre_LW_Deep1_HILIC)[i]
  Inre_LW_da_res_HILIC$p.value[i] <- ttest_res$p.value
  
}  

Inre_LW_deep_HILIC_res <- Inre_LW_da_res_HILIC %>% 
  mutate(pval_adj = p.adjust(p.value, method = 'fdr')) %>% 
  mutate (signature = case_when(
    Log2FC > 1 & pval_adj < 0.05 ~ 1,
    Log2FC < -1 & pval_adj < 0.05 ~ 2,
    TRUE~ 0
  )
  )

# Inre_LW deep Volcano plots ----

Inre_LW_deep_final <- rbind(Inre_LW_deep_RP_res,Inre_LW_deep_HILIC_res)

Inre_LW_deep_final$signature [Inre_LW_deep_final$signature == '1'] <- 'Deep_1'
Inre_LW_deep_final$signature [Inre_LW_deep_final$signature == '2'] <- 'Deep_2'
Inre_LW_deep_final$signature [Inre_LW_deep_final$signature == '0'] <- 'no_change'

# Inre_LW volcano plots ----

ggplot(data = Inre_LW_deep_final, aes(x = Log2FC,y = -log10(pval_adj), colour=signature,label = FeatureID)) +
  geom_point(alpha=0.5, size=2, stroke = 0.25) +
  scale_color_manual(values=c("#E0E0E0", "#FF0000","#E0E0E0"))+
  xlim(c(-6, 6)) + ylim(c(0, 4))+
  geom_vline(xintercept=c(-1,1),lty=4,col="black",lwd=0.8) +
  geom_hline(yintercept = 1.301,lty=4,col="black",lwd=0.8) +
  labs(x="log2(fold change)", y="-log10 (p-value)", title="Differential metabolites Inre_LW Deep1 vs Deep2") +
  theme_bw()+ 
  theme(plot.title = element_text(hjust = 0.5), legend.position="right",legend.title = element_blank())

ggsave('Plots/Volcano_Inre_LW_deep1_vs_deep2.svg', dpi = 300, height = 6, width = 7.5)  


write_csv(Stream_deep_final, 'Discriminatory_analyses/Stream_deep1_vs_deep2.csv')


