rm(list = ls())

library(ggplot2)
library(dplyr)
library(patchwork)
library(scales)
library(grid)

setwd("C:/Users/dario/Desktop/ResearchProject/Research-Project/figures/scripts")

# ============================================================
# Load data
# ============================================================

metrics <- read.csv(
  "C:\\Users\\dario\\Desktop\\ResearchProject\\Research-Project\\figures\\data\\derived\\exact_sequence_test_metrics_long_for_R.csv",
  sep = ",",
  header = TRUE
)

# ============================================================
# Settings
# ============================================================

metrics_keep <- c("mae", "rmse", "spearman", "r2")

# ============================================================
# Individual models
# ============================================================

individual <- metrics %>%
  filter(
    result_type == "individual_model",
    context %in% c("none", "gram", "species"),
    tolower(metric) %in% metrics_keep
  )

# ============================================================
# Selected ensembles
# only for species row
# ============================================================

selected_ensembles <- metrics %>%
  filter(
    model_id %in% c("E043", "ridge_stack_species"),
    tolower(metric) %in% metrics_keep
  ) %>%
  mutate(context = "species")

# ============================================================
# Combine
# ============================================================

d <- bind_rows(individual, selected_ensembles)

# ============================================================
# Clean names
# ============================================================

d <- d %>%
  mutate(
    metric = tolower(metric),
    
    metric_label = case_when(
      metric == "mae"      ~ "MAE",
      metric == "rmse"     ~ "RMSE",
      metric == "spearman" ~ "Spearman",
      metric == "r2"       ~ "R²",
      TRUE ~ metric
    ),
    
    metric_label = factor(
      metric_label,
      levels = c("MAE", "RMSE", "Spearman", "R²")
    ),
    
    model_base = gsub("_(none|gram|species)$", "", model_id),
    
    model_base = case_when(
      model_id == "E043" ~ "selected_equal_weight",
      model_id == "ridge_stack_species" ~ "ridge_stacking",
      TRUE ~ model_base
    ),
    
    model_label = gsub("_", " ", model_base),
    
    model_label = case_when(
      model_base == "selected_equal_weight" ~ "Selected equal-weight",
      model_base == "ridge_stacking" ~ "Ridge stacking",
      model_base == "mean" ~ "Mean baseline",
      TRUE ~ model_label
    ),
    
    value = as.numeric(value)
  )

# ============================================================
# Manual colour palette
# Inspired by your master thesis plot:
# muted brown / orange / olive / green / teal / blue / violet / pink
# ============================================================

all_models <- sort(unique(d$model_base))

master_palette <- c(
  "#9C4F0F",  # brown
  "#D8A86A",  # sand/orange
  "#C9B458",  # mustard
  "#B7C96B",  # light olive
  "#93B45A",  # olive green
  "#4FA000",  # green
  "#7FB77E",  # muted green
  "#5CB85C",  # fresh green
  "#4DB6AC",  # teal
  "#6FA8DC",  # soft blue
  "#8E7CC3",  # violet
  "#C27BA0",  # mauve
  "#D66FD6",  # magenta pastel
  "#E57373",  # muted red
  "#B7B7B7",  # grey
  "#CFCFCF"   # light grey
)

# If there are more models than colours, extend palette
if (length(all_models) > length(master_palette)) {
  extra_cols <- hue_pal(h = c(0, 360), c = 60, l = 70)(length(all_models) - length(master_palette))
  model_colours <- c(master_palette, extra_cols)
} else {
  model_colours <- master_palette[1:length(all_models)]
}

names(model_colours) <- all_models

# Optional: force special colours for ensembles
if ("ridge_stacking" %in% names(model_colours)) {
  model_colours["ridge_stacking"] <- "#E754C6"
}
if ("selected_equal_weight" %in% names(model_colours)) {
  model_colours["selected_equal_weight"] <- "#F06292"
}
if ("mean" %in% names(model_colours)) {
  model_colours["mean"] <- "#9C6ADE"
}

# ============================================================
# Plot function for one context row
# ============================================================

make_context_plot <- function(data, context_name, row_title) {
  
  z <- data %>%
    filter(context == context_name)
  
  model_order <- z %>%
    distinct(model_base, model_label) %>%
    arrange(model_label)
  
  z$model_base <- factor(
    z$model_base,
    levels = model_order$model_base
  )
  
  ggplot(
    z,
    aes(
      x = model_base,
      y = value,
      fill = model_base
    )
  ) +
    geom_col(width = 0.78) +
    facet_wrap(
      ~ metric_label,
      nrow = 1,
      scales = "free_y"
    ) +
    scale_fill_manual(
      values = model_colours,
      breaks = model_order$model_base,
      labels = model_order$model_label,
      drop = TRUE
    ) +
    labs(
      title = row_title,
      x = NULL,
      y = NULL,
      fill = "Model"
    ) +
    theme_bw(base_size = 11) +
    theme(
      legend.position = "right",
      legend.title = element_text(face = "bold", size = 10),
      legend.text = element_text(size = 7),
      legend.key.height = unit(0.35, "cm"),
      legend.key.width  = unit(0.35, "cm"),
      legend.spacing.y = unit(0.08, "cm"),
      
      strip.background = element_rect(fill = "grey90", colour = "grey30"),
      strip.text = element_text(face = "bold", size = 11),
      
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.y = element_text(size = 9),
      
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      
      plot.title = element_text(face = "bold", size = 13, hjust = 0),
      
      plot.margin = margin(5, 8, 5, 5)
    )
}

# ============================================================
# Make rows
# ============================================================

p_none <- make_context_plot(d, "none", "No context")
p_gram <- make_context_plot(d, "gram", "Gram")
p_species <- make_context_plot(d, "species", "Species")

# ============================================================
# Combine
# ============================================================

p_validation <- (
  p_none /
    p_gram /
    p_species
) +
  plot_annotation(
    title = "Validation performance",
    theme = theme(
      plot.title = element_text(face = "bold", size = 18)
    )
  )

print(p_validation)

# ============================================================
# Save
# Important: make output wider so legend is not cut off
# ============================================================

ggsave(
  filename = "validation_performance_masterstyle.png",
  plot = p_validation,
  width = 18,
  height = 10,
  dpi = 300,
  bg = "white"
)

ggsave(
  filename = "validation_performance_masterstyle.pdf",
  plot = p_validation,
  width = 18,
  height = 10,
  bg = "white"
)