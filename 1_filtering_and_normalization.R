# libraries ----

library(readxl)
library(tidyverse)

# loading data ----

RP_raw_data <- read_csv("Raw_data/RP_raw_data.csv")
Hilic_raw_data <- read_csv("Raw_data/HILIC_raw_data.csv")

# RP normalization ----

Rp_long <- RP_raw_data %>% 
  pivot_longer(!Feature, names_to = 'SampleID', 
               values_to = 'abundance') 

RP_normalized <- Rp_long %>%  
  mutate(normalized_abundance = log10(abundance))

# RP Scaling ----

Rp_scaled <- RP_normalized %>% 
  select(Feature, SampleID, normalized_abundance) %>% 
  group_by(SampleID) %>% 
  mutate(median = median(normalized_abundance)) %>% 
  ungroup() %>% 
  mutate(scaled_normalized_abundance = 
           normalized_abundance  / median * mean(median)) %>% 
  select(-median, -normalized_abundance)

Rp_boxplot <- Rp_scaled %>% 
  ggplot() +
  geom_boxplot(aes(x = SampleID,
                   y = scaled_normalized_abundance)) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

Rp_boxplot

Rp_scaled_wider <- Rp_scaled %>% 
  pivot_wider(names_from = 'SampleID', 
              values_from = 'scaled_normalized_abundance')

write_csv(Rp_scaled_wider, 'Preprocessed_data//RP_normalized.csv')


# HILIC normalization ----

Hilic_long <- Hilic_raw_data %>% 
  pivot_longer(!Feature, names_to = 'SampleID', 
               values_to = 'abundance') 

Hilic_normalized <- Hilic_long %>%  
  mutate(normalized_abundance = log10(abundance))

# HILIC Scaling ----

Hilic_scaled <- Hilic_normalized %>% 
  select(Feature, SampleID, normalized_abundance) %>% 
  group_by(SampleID) %>% 
  mutate(median = median(normalized_abundance)) %>% 
  ungroup() %>% 
  mutate(scaled_normalized_abundance = 
           normalized_abundance  / median * mean(median)) %>% 
  select(-median, -normalized_abundance)

Hilic_boxplot <- Hilic_scaled %>% 
  ggplot() +
  geom_boxplot(aes(x = SampleID,
                   y = scaled_normalized_abundance)) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

Hilic_boxplot

Hilic_scaled_wider <- Hilic_scaled %>% 
  pivot_wider(names_from = 'SampleID', 
              values_from = 'scaled_normalized_abundance')

write_csv(Hilic_scaled_wider, 'Preprocessed_data/HILIC_normalized.csv')