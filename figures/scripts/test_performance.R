rm(list = ls())

# ============================================================
# Working directory
# ============================================================

setwd("C:/Users/dario/Desktop/ResearchProject/Research-Project/figures")

library(ggplot2)
library(dplyr)
library(patchwork)
library(scales)
library(grid)

# ============================================================
# Load TEST metrics
# ============================================================

metrics <- read.csv(
  "../data/derived/exact_sequence_test_metrics_long_for_R.csv",
  sep = ",",
  header = TRUE
)

# ============================================================
# Metrics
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
# Only added to Species
# ============================================================

selected_ensembles <- metrics %>%
  filter(
    model_id %in% c(
      "E043",
      "ridge_stack_species"
    ),
    tolower(metric) %in% metrics_keep
  ) %>%
  mutate(
    context = "species"
  )

# ============================================================
# Combine
# ============================================================

d <- bind_rows(
  individual,
  selected_ensembles
)

# ============================================================
# Clean labels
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
      levels = c(
        "MAE",
        "RMSE",
        "Spearman",
        "R²"
      )
    ),
    
    # Remove none / gram / species suffix
    # so the same underlying model gets the same colour
    model_base = gsub(
      "_(none|gram|species)$",
      "",
      model_id
    ),
    
    # Special ensemble names
    model_base = case_when(
      model_id == "E043" ~ "selected_equal_weight",
      model_id == "ridge_stack_species" ~ "ridge_stacking",
      TRUE ~ model_base
    ),
    
    # Human-readable names
    model_label = gsub(
      "_",
      " ",
      model_base
    ),
    
    model_label = case_when(
      model_base == "selected_equal_weight" ~ "Selected equal-weight",
      model_base == "ridge_stacking" ~ "Ridge stacking",
      model_base == "mean" ~ "Mean baseline",
      TRUE ~ model_label
    ),
    
    value = as.numeric(value)
  )

# ============================================================
# Colour palette
# Same muted style as validation / master thesis
# ============================================================

all_models <- sort(unique(d$model_base))

master_palette <- c(
  "#9C4F0F",  # brown
  "#D8A86A",  # sand
  "#C9B458",  # mustard
  "#B7C96B",  # light olive
  "#93B45A",  # olive green
  "#4FA000",  # green
  "#7FB77E",  # muted green
  "#5CB85C",  # green
  "#4DB6AC",  # teal
  "#6FA8DC",  # blue
  "#8E7CC3",  # violet
  "#C27BA0",  # mauve
  "#D66FD6",  # magenta
  "#E57373",  # muted red
  "#B7B7B7",  # grey
  "#CFCFCF"   # light grey
)

if (length(all_models) > length(master_palette)) {
  
  extra_cols <- hue_pal(
    h = c(0, 360),
    c = 60,
    l = 70
  )(
    length(all_models) - length(master_palette)
  )
  
  model_colours <- c(
    master_palette,
    extra_cols
  )
  
} else {
  
  model_colours <- master_palette[
    seq_along(all_models)
  ]
}

names(model_colours) <- all_models

# Highlight selected models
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
# Function for one context
# ============================================================

make_context_plot <- function(
    data,
    context_name,
    row_title
) {
  
  z <- data %>%
    filter(
      context == context_name
    )
  
  # Model order
  model_order <- z %>%
    distinct(
      model_base,
      model_label
    ) %>%
    arrange(
      model_label
    )
  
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
    
    geom_col(
      width = 0.78
    ) +
    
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
    
    theme_bw(
      base_size = 11
    ) +
    
    theme(
      
      # Legend
      legend.position = "right",
      
      legend.title = element_text(
        face = "bold",
        size = 10
      ),
      
      legend.text = element_text(
        size = 6.5
      ),
      
      legend.key.height = unit(
        0.30,
        "cm"
      ),
      
      legend.key.width = unit(
        0.30,
        "cm"
      ),
      
      legend.spacing.y = unit(
        0.03,
        "cm"
      ),
      
      legend.box.margin = margin(
        0, 0, 0, 0
      ),
      
      legend.margin = margin(
        0, 0, 0, 0
      ),
      
      # Facet headers
      strip.background = element_rect(
        fill = "grey90",
        colour = "grey30"
      ),
      
      strip.text = element_text(
        face = "bold",
        size = 11
      ),
      
      # Axes
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      
      axis.text.y = element_text(
        size = 9
      ),
      
      # Grid
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      
      # Row title
      plot.title = element_text(
        face = "bold",
        size = 13,
        hjust = 0
      ),
      
      # Extra space for legend
      plot.margin = margin(
        5.5,
        35,
        5.5,
        5.5
      )
    )
}

# ============================================================
# Individual rows
# ============================================================

p_none <- make_context_plot(
  d,
  "none",
  "No context"
)

p_gram <- make_context_plot(
  d,
  "gram",
  "Gram"
)

p_species <- make_context_plot(
  d,
  "species",
  "Species"
)

# ============================================================
# Combine rows
# ============================================================

p_test <- (
  p_none /
    p_gram /
    p_species
) +
  plot_annotation(
    
    title = "Test performance",
    
    theme = theme(
      plot.title = element_text(
        face = "bold",
        size = 18
      )
    )
  )

# ============================================================
# Display
# ============================================================

print(p_test)

# ============================================================
# Save to figures/
# ============================================================

ggsave(
  filename = "../test_performance.png",
  plot = p_test,
  width = 20,
  height = 10,
  dpi = 300,
  bg = "white",
  limitsize = FALSE
)

ggsave(
  filename = "../test_performance.pdf",
  plot = p_test,
  width = 20,
  height = 10,
  bg = "white",
  limitsize = FALSE
)