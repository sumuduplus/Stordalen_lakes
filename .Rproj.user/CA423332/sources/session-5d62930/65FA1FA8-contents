#libraries ----
library(dplyr)
library(tidyr)
library(ggplot2)
library(readr)
library(patchwork)

# load data -----

gas_measurements <- read_csv("Raw_data/Isotope_data.csv")
gas_clean <- gas_measurements %>%
  rename(
    depth = `Depth (cm)`,
    co2_avg = `CO2_DIC_Avg del`,
    ch4_avg = `CH4_mud_Avg del`
  ) %>%
  arrange(Location, depth) %>%
  mutate(Location = factor(Location,
                           levels = c("Stream", "Mellersta", "Inre_Low", "Inre_High")))

location_colors <- c(
  "Stream"    = "#0F8140",
  "Mellersta" = "#4EB3D3",
  "Inre_Low"  = "#AB70AF",
  "Inre_High" = "#DC3926" 
)

depth_zones <- data.frame(
  ymin  = c(0,   10,  15),
  ymax  = c(6,   11,  80),
  zone  = c("Surface", "Transition", "Deep"),
  fill  = c("#E3F2FD", "#FFF9C4", "#F3E5F5")  # light blue, yellow, lilac
)

zone_rects <- function() {
  list(
    geom_rect(
      data = depth_zones,
      aes(ymin = ymin, ymax = ymax, xmin = -Inf, xmax = Inf, fill = zone),
      alpha = 0.25,
      inherit.aes = FALSE
    ),
    scale_fill_manual(
      name   = "Zone",
      values = setNames(depth_zones$fill, depth_zones$zone),
      guide  = guide_legend(order = 2)
    )
  )
}

theme_depth <- function() {
  theme_classic() +
    theme(
      axis.title      = element_text(size = 11),
      axis.text       = element_text(size = 10),
      legend.title    = element_text(size = 10),
      legend.text     = element_text(size = 9),
      legend.position = "right",
      panel.grid.major.y = element_line(color = "grey90", linewidth = 0.3)
    )
}

gas_alpha <- gas_clean %>%
  filter(!is.na(co2_avg) & !is.na(ch4_avg)) %>%
  mutate(
    alpha = (co2_avg - ch4_avg)
  )

# Plot 1: Epsilon vs Depth ----
p1 <- ggplot(gas_alpha, aes(x = alpha, y = depth)) +
  zone_rects() +
  geom_point(aes(color = Location), size = 2.5, alpha = 0.85) +
  geom_path(aes(color = Location, group = Location), linewidth = 0.7, alpha = 0.7) +
  scale_y_reverse(
    name   = "Depth (cm)",
    breaks = seq(0, 80, by = 10),
    limits = c(80, 0)
  ) +
  scale_x_continuous(
    name     = expression(epsilon~"(‰)"),
    position = "top"
  ) +
  scale_color_manual(
    name   = "Location",
    values = location_colors,
    guide  = guide_legend(order = 1)
  ) +
  theme_depth()

# Plot 2: CH4 vs Depth ----
p2 <- ggplot(gas_clean %>% filter(!is.na(ch4_avg)),
             aes(x = ch4_avg, y = depth)) +
  zone_rects() +
  geom_point(aes(color = Location), size = 2.5, alpha = 0.85) +
  geom_path(aes(color = Location, group = Location), linewidth = 0.7, alpha = 0.7) +
  scale_y_reverse(
    name   = NULL,
    breaks = seq(0, 80, by = 10),
    limits = c(80, 0)
  ) +
  scale_x_continuous(
    name     = expression(δ^13*C[CH4]~"(‰)"),
    position = "top"
  ) +
  scale_color_manual(
    name   = "Location",
    values = location_colors,
    guide  = guide_legend(order = 1)
  ) +
  theme_depth()

# Plot 3: DIC vs Depth ----
p3 <- ggplot(gas_clean %>% filter(!is.na(co2_avg)),
             aes(x = co2_avg, y = depth)) +
  zone_rects() +
  geom_point(aes(color = Location), size = 2.5, alpha = 0.85) +
  geom_path(aes(color = Location, group = Location), linewidth = 0.7, alpha = 0.7) +
  scale_y_reverse(
    name   = NULL,
    breaks = seq(0, 80, by = 10),
    limits = c(80, 0)
  ) +
  scale_x_continuous(
    name     = expression(δ^13*C[DIC]~"(‰)"),
    position = "top"
  ) +
  scale_color_manual(
    name   = "Location",
    values = location_colors,
    guide  = guide_legend(order = 1)
  ) +
  theme_depth()

combined_plot <- p1 + p2 + p3 +
  plot_layout(guides = "collect", ncol = 3) +
  plot_annotation(
    caption = "Figure SX. Depth-resolved carbon isotope profiles across Stordalen Mire water bodies.\nShaded zones indicate surface (0–6 cm), transition (10–11 cm), and deep (≥15 cm) layers.",
    theme = theme(
      plot.caption = element_text(size = 9, hjust = 0, margin = margin(t = 10))
    )
  ) &
  theme(legend.position = "right")

ggsave("Plots/isotope_depth_profiles.png",
       combined_plot,
       width = 12, height = 8,
       dpi = 300)

combined_plot
