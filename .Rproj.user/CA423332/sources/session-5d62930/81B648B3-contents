# libraries ----
library(dplyr)
library(tidyr)
library(ggplot2)
library(RColorBrewer)
library(patchwork)
library(readxl)

RP_data <- read_xlsx('Preprocessed_data/Combined_Norm_data.xlsx', sheet = 1)
HI_data <- read_xlsx('Preprocessed_data/Combined_Norm_data.xlsx', sheet = 2)

manual_colors <- c(
  "1_stream_deep_1" = "lightgreen",
  "1_stream_deep_2" = "darkgreen",
  "4_Inre_Low_deep_1" = "pink",
  "4_Inre_Low_deep_2" = "purple"
)

#RP ----

RP_average_data <- RP_data %>%
  group_by(Location, Depth_ICR) %>%
  summarise(across(starts_with("FT_"), mean, na.rm = TRUE)) %>% 
  filter(Location == "1_stream" | Location == "4_Inre_Low")

RP_average_data_long <- RP_average_data %>%
  pivot_longer(cols = starts_with("FT_"), names_to = "Feature", values_to = "Intensity")


RP_average_data_long <- RP_average_data_long %>%
  mutate(Location_Depth = paste(Location, Depth_ICR, sep = "_"))


P_RP <- ggplot(RP_average_data_long, aes(x = Intensity, color = Location_Depth)) +
  geom_density(aes(y = ..count..), size = 1) +
  labs(title = "Normal Curves for RP metabolites",
       x = "Metabolite Intensity",
       y = "Frequency") +
  scale_color_manual(values = manual_colors) + 
  ylim(0,1200) + # Apply manual colors
  theme_minimal() +
  theme(legend.position = "right")

P_RP

#HILIC ----

HI_average_data <- HI_data %>%
  group_by(Location, Depth_ICR) %>%
  summarise(across(starts_with("FT_"), mean, na.rm = TRUE)) %>% 
  filter(Location == "1_stream" | Location == "4_Inre_Low")

HI_average_data_long <- HI_average_data %>%
  pivot_longer(cols = starts_with("FT_"), names_to = "Feature", values_to = "Intensity")


HI_average_data_long <- HI_average_data_long %>%
  mutate(Location_Depth = paste(Location, Depth_ICR, sep = "_"))


P_HILIC <- ggplot(HI_average_data_long, aes(x = Intensity, color = Location_Depth)) +
  geom_density(aes(y = ..count..), size = 1) +  # Use ..count.. for frequency
  labs(title = "Normal Curves for HILIC metabolites",
       x = "Metabolite Intensity",
       y = "Frequency") +
  scale_color_manual(values = manual_colors) +
  ylim(0,1200) +
  theme_minimal() +
  theme(legend.position = "right")

P_HILIC


Normal_curves <- P_RP + P_HILIC+
  plot_layout(guides = "collect") 

Normal_curves

ggsave("Plots/combined_deep_normal_curves.svg", width = 10, height = 6, dpi = 300)


# Normlaity check ----
shapiro_results <- HI_average_data_long %>%
  group_by(Location_Depth) %>%
  summarise(shapiro_p_value = shapiro.test(Intensity)$p.value)

print(shapiro_results)

# Kruskal-Wallis Test for median comparison ----

RP_kruskal_results <- kruskal.test(Intensity ~ Location_Depth, data = RP_average_data_long)
summary(RP_kruskal_results)

RP_pairwise_results <- pairwise.wilcox.test(RP_average_data_long$Intensity, 
                                            RP_average_data_long$Location_Depth, 
                                            p.adjust.method = "BH")
RP_pairwise_results


HI_kruskal_results <- kruskal.test(Intensity ~ Location_Depth, data = HI_average_data_long)
summary(HI_kruskal_results)

HI_pairwise_results <- pairwise.wilcox.test(HI_average_data_long$Intensity, 
                                         HI_average_data_long$Location_Depth, 
                                         p.adjust.method = "BH")
HI_pairwise_results

