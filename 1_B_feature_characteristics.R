library(tidyverse)
library(readxl)
library(ggh4x)
library(ggridges)
library(dplyr)
library(stringr)
library(patchwork)


data <- read_csv('Preprocessed_data/metabolites_featurewise.csv') #%>% 
  #column_to_rownames(var = 'Feature')



# histogram ----

hist_plot <- ggplot(data, aes(x = `m/z`, fill = Method)) + 
  geom_histogram(binwidth = 10, color = "black", alpha = 0.3, position = "identity") + 
  
  labs(title = "Overlapping Histograms of m/z values by Method", x = "m/z", y = "Frequency") +
  theme_minimal() +
  scale_fill_manual(values = c("RP" = "salmon", 
                               "FTICR" = "lightgreen", 
                               "HILIC" = "purple")) +  # Specify custom colors for each 'Method'
  theme(legend.title = element_blank())


# Ridgeline plot ----

method_counts <- data %>%
  group_by(Method) %>%
  summarise(count = n())


ridgeline_plot <- ggplot(data, aes(x = `m/z`, y = Method, fill = Method)) + 
  geom_density_ridges(alpha = 0.6) + 
  labs(title = "Ridgeline Plot of m/z values by Method", x = "m/z", y = "Method") +
  theme_minimal() +
  scale_fill_manual(values = c("RP" = "salmon", 
                               "FTICR" = "lightgreen",
                               "HILIC" = "purple")) +
  theme(legend.title = element_blank()) +
  geom_text(data = method_counts, 
            aes(x = Inf, y = Method, label = paste("n =", count)), 
            hjust = 1.2, vjust = 0, color = "black", size = 4)


combined_plot <- hist_plot + ridgeline_plot+
  plot_layout(guides = "collect") 

combined_plot

ggsave("Plots/combined_hist_and_redgeline.svg", width = 10, height = 6, dpi = 300)

