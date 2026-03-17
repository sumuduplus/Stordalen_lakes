library(dplyr)
library(ggplot2)
library(reshape2)
library(pheatmap)
library(tidyverse)


RP <- read.csv("Preprocessed_data/Orange_input_RP_normalized all deep ML.csv")
HILIC <- read.csv("Preprocessed_data/Orange_input_HILIC_normalized all deep ML.csv") %>% 
  select(contains('FT'))

df_first <- cbind(RP,HILIC) %>% 
  column_to_rownames(var="Sample")

df_second <- read.csv("Discriminatory_analyses/All_deep_ML_combined.csv",check.names = FALSE)

features_with_annotations <- df_second %>%
  filter(!str_detect(Annotation, '#N/A')) %>% 
  pull(Feature) # Extract the 'Feature' column

# Ensure the heatmap respects the order of features in df_second
df_filtered <- df_first[, features_with_annotations]

# Reorder columns of df_filtered to match the order in df_second
df_filtered <- df_filtered[, features_with_annotations]

df_normalized <- as.data.frame(scale(df_filtered)) 

colnames(df_normalized) <- df_second$Annotation[match(colnames(df_normalized), df_second$Feature)]

# Create heat map without dendrograms and respecting feature order

svg("Plots/heatmap_output.svg", width = 16, height = 14)

my_pheatmap<- pheatmap(
  t(df_normalized),
  cluster_rows = FALSE,  # Disable row clustering
  cluster_cols = FALSE,  # Disable column clustering
  gaps_row = c(12, 26, 39, 51),
  gaps_col = c(7, 13, 21, 33),
  main = "Heatmap",
  color = colorRampPalette(c("red","white", "blue"))(50)
)

dev.off()

my_pheatmap

# Add the grouping variable to df_filtered
df_filtered$Group <- RP$For_ML[match(rownames(df_filtered), RP$Sample)]

# Initialize an empty data frame to store ANOVA results
anova_results <- data.frame(Feature = character(),
                            Annotation = character(),
                            F_value = numeric(),
                            P_value = numeric(),
                            Significance = character(),
                            Sample_Size = numeric(),
                            stringsAsFactors = FALSE)

# Perform ANOVA for each feature in df_filtered
for (feature in colnames(df_filtered)[-ncol(df_filtered)]) { # Exclude the "Group" column
  # Perform ANOVA
  aov_model <- aov(df_filtered[[feature]] ~ Group, data = df_filtered)
  
  # Extract results
  summary_res <- summary(aov_model)
  F_value <- summary_res[[1]][["F value"]][1]
  P_value <- summary_res[[1]][["Pr(>F)"]][1]
  
  # Determine significance level
  if (P_value <= 0.001) {
    significance <- '***'
  } else if (P_value <= 0.01) {
    significance <- '**'
  } else if (P_value <= 0.05) {
    significance <- '*'
  } else {
    significance <- ''
  }
  
  # Calculate the sample size (total non-NA values per group)
  sample_size <- sum(!is.na(df_filtered[[feature]]))
  
  # Get the corresponding annotation for the feature
  annotation <- df_second$Annotation[match(feature, df_second$Feature)]
  
  # Append results to the data frame
  anova_results <- rbind(anova_results, data.frame(Feature = feature,
                                                   Annotation = annotation,
                                                   F_value = F_value,
                                                   P_value = P_value,
                                                   Significance = significance,
                                                   Sample_Size = sample_size,
                                                   stringsAsFactors = FALSE))
}
