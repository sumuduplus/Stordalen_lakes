# Load necessary libraries
library(dplyr)
library(tidyr)
library(ggplot2)
library(readr)
library(readxl)


# load data -----

metadata <- read_csv("Raw_data/Metadata.csv")
HILIC_metabolite_data <- read_csv("Preprocessed_data/HILIC_normalized.csv")

# Ensure sample IDs match between metadata and metabolite data

sample_ids <- intersect(colnames(HILIC_metabolite_data)[-1], metadata$Feature)  # Exclude first column (feature names)

# Identify groups
transition_zone_samples <- metadata %>% filter(Depth_ICR == "transition_zone") %>% pull(Feature)
surface_samples <- metadata %>% filter(Depth_ICR == "surface") %>% pull(Feature)
deep_1_samples <- metadata %>% filter(Depth_ICR == "deep_1") %>% pull(Feature)

# Subset metabolite data for selected samples
HILIC_metabolite_data_filtered <- HILIC_metabolite_data %>%
  select(Feature, all_of(c(surface_samples, transition_zone_samples, deep_1_samples)))

# Function to perform t-tests and log2 fold change calculation
perform_analysis <- function(group1, group2) {
  results <- apply(HILIC_metabolite_data_filtered[-1], 1, function(feature_values) {
    group1_values <- feature_values[match(group1, colnames(HILIC_metabolite_data_filtered))]
    group2_values <- feature_values[match(group2, colnames(HILIC_metabolite_data_filtered))]
    
    # Ensure we have enough data for a t-test
    if (length(group1_values) > 1 & length(group2_values) > 1) {
      t_test <- t.test(group1_values, group2_values, var.equal = FALSE)
      p_value <- t_test$p.value
      
      # Compute log2 fold change
      mean_g1 <- mean(group1_values, na.rm = TRUE)
      mean_g2 <- mean(group2_values, na.rm = TRUE)
      log2FC <- (mean_g1 - mean_g2) * log2(10)  # Convert from log10 to log2 scale
      
      return(c(p_value, log2FC))
    } else {
      return(c(NA, NA))
    }
  })
  
  # Convert results to dataframe
  results_df <- data.frame(
    Feature = HILIC_metabolite_data_filtered$Feature,
    p_value = results[1, ],
    log2FC = results[2, ],
    stringsAsFactors = FALSE
  )
  
  # Adjust p-values using BH correction
  results_df$p_adj <- p.adjust(results_df$p_value, method = "BH")
  
  # Apply significance filter
  significant_results <- results_df %>%
    filter(p_adj < 0.05, abs(log2FC) > 1) %>%
    arrange(p_adj)
  
  return(significant_results)
}


# Filter metadata for Inre_Low and Inre_High
Stream_metadata <-metadata %>% filter(Location == "1_stream")
inre_low_metadata <- metadata %>% filter(Location == "4_Inre_Low")
inre_high_metadata <- metadata %>% filter(Location == "3_Inre_High")

# Identify sample groups for Stream0
surface_samples_Stream <- Stream_metadata %>% filter(Depth_ICR == "surface") %>% pull(Feature)
deep1_samples_Stream <- Stream_metadata %>% filter(Depth_ICR == "deep_1") %>% pull(Feature)
transition_samples_Stream <-Stream_metadata %>% filter(Depth_ICR == "transition_zone") %>% pull(Feature)

# Identify sample groups for Inre_Low
surface_samples_inre_low <- inre_low_metadata %>% filter(Depth_ICR == "surface") %>% pull(Feature)
deep1_samples_inre_low <- inre_low_metadata %>% filter(Depth_ICR == "deep_1") %>% pull(Feature)
transition_samples_inre_low <- inre_low_metadata %>% filter(Depth_ICR == "transition_zone") %>% pull(Feature)

# Identify sample groups for Inre_High
surface_samples_inre_high <- inre_high_metadata %>% filter(Depth_ICR == "surface") %>% pull(Feature)
deep1_samples_inre_high <- inre_high_metadata %>% filter(Depth_ICR == "deep_1") %>% pull(Feature)
transition_samples_inre_high <- inre_high_metadata %>% filter(Depth_ICR == "transition_zone") %>% pull(Feature)


# Perform analysis for Stream (Surface vs Deep_1)
Surf_v_Deep1_HILIC_Stream <- perform_analysis(surface_samples_Stream, deep1_samples_Stream)

# Perform analysis for Inre_Low (Surface vs Deep_1)
Surf_v_Deep1_HILIC_Inre_low <- perform_analysis(surface_samples_inre_low, deep1_samples_inre_low)

# Perform analysis for Inre_High (Surface vs Deep_1)
Surf_v_Deep1_HILIC_Inre_high <- perform_analysis(surface_samples_inre_high, deep1_samples_inre_high)



# Function to compute averages and transition zone values
add_average_and_transition <- function(significant_table, surface_samples, deep1_samples, transition_sample) {
  
  # Compute mean for surface and deep1 samples
  avg_surface <- apply(HILIC_metabolite_data_filtered %>%
                         filter(Feature %in% significant_table$Feature) %>%
                         select(all_of(surface_samples)), 1, mean, na.rm = TRUE)
  
  avg_deep1 <- apply(HILIC_metabolite_data_filtered %>%
                       filter(Feature %in% significant_table$Feature) %>%
                       select(all_of(deep1_samples)), 1, mean, na.rm = TRUE)
  
  # Get transition zone value (assumes one transition sample per location)
  transition_value <- HILIC_metabolite_data_filtered %>%
    filter(Feature %in% significant_table$Feature) %>%
    select(all_of(transition_sample)) %>%
    unlist(use.names = FALSE)
  
  # Add to the table
  significant_table <- significant_table %>%
    mutate(avg_surface = avg_surface,
           avg_deep1 = avg_deep1,
           transition_abundance = transition_value)
  
  return(significant_table)
}

# Function to categorize metabolites based on transition abundance
add_range_category <- function(significant_table) {
  significant_table <- significant_table %>%
    mutate(range = case_when(
      transition_abundance >= pmin(avg_surface, avg_deep1) & transition_abundance <= pmax(avg_surface, avg_deep1) ~ "trans",
      TRUE ~ "beyond"
    ))
  
  return(significant_table)
}

# Add averages and transition values for Stream location
Surf_v_Deep1_HILIC_Stream <- add_average_and_transition(Surf_v_Deep1_HILIC_Stream, surface_samples_Stream, deep1_samples_Stream, transition_samples_Stream)
Surf_v_Deep1_HILIC_Stream <- add_range_category(Surf_v_Deep1_HILIC_Stream)

# Add averages and transition values for Inre_Low location
Surf_v_Deep1_HILIC_Inre_low <- add_average_and_transition(Surf_v_Deep1_HILIC_Inre_low, surface_samples_inre_low, deep1_samples_inre_low, transition_samples_inre_low)
Surf_v_Deep1_HILIC_Inre_low <- add_range_category(Surf_v_Deep1_HILIC_Inre_low)

# Add averages and transition values for Inre_High location
Surf_v_Deep1_HILIC_Inre_high <- add_average_and_transition(Surf_v_Deep1_HILIC_Inre_high, surface_samples_inre_high, deep1_samples_inre_high, transition_samples_inre_high)
Surf_v_Deep1_HILIC_Inre_high <- add_range_category(Surf_v_Deep1_HILIC_Inre_high)

# adding annotations

annotation_table <- read_excel("Preprocessed_data/Master_file_with_annotations.xlsx", sheet = "Combined")
# Select relevant columns
annotation_table <- annotation_table %>%
  select(Feature, Name, Annotation_level)

# Merge annotation table with each dataset
Surf_v_Deep1_HILIC_Stream <- Surf_v_Deep1_HILIC_Stream %>%
  left_join(annotation_table, by = "Feature")

Surf_v_Deep1_HILIC_Inre_low <- Surf_v_Deep1_HILIC_Inre_low %>%
  left_join(annotation_table, by = "Feature")

Surf_v_Deep1_HILIC_Inre_high <- Surf_v_Deep1_HILIC_Inre_high %>%
  left_join(annotation_table, by = "Feature")

# Add origin column to each table
Surf_v_Deep1_HILIC_Stream <- Surf_v_Deep1_HILIC_Stream %>%
  mutate(origin = "Stream")

Surf_v_Deep1_HILIC_Inre_low <- Surf_v_Deep1_HILIC_Inre_low %>%
  mutate(origin = "Inre_Low")

Surf_v_Deep1_HILIC_Inre_high <- Surf_v_Deep1_HILIC_Inre_high %>%
  mutate(origin = "Inre_High")

Final_Combined_Table <- bind_rows(Surf_v_Deep1_HILIC_Stream, Surf_v_Deep1_HILIC_Inre_low, Surf_v_Deep1_HILIC_Inre_high)


write_csv(Final_Combined_Table, 'Discriminatory_analyses/HILIC_transition_metabolites.csv')
