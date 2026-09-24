#R script to visualize test results
rm(list=ls())
library(ggplot2)

metrics = read.csv("C:\\Users\\dario\\Desktop\\ResearchProject\\Research-Project\\figures\\data\\derived\\exact_sequence_test_metrics_long_for_R.csv", sep = ",", header = TRUE)
d <- subset(metrics, result_type == "individual_model" |
              model_id %in% c("E043", "ridge_stack_species"))


library(ggplot2)

# Bei Long-Format nur MAE auswählen
if (all(c("metric", "value") %in% names(d))) {
  d <- subset(d, tolower(metric) == "mae")
  d$mae <- as.numeric(d$value)
}

stopifnot("mae" %in% names(d), !anyDuplicated(d$model_id))

# Farbgruppen
d$group <- ifelse(
  d$model_id == "mean_none", "Mean baseline",
  ifelse(
    d$model_id %in% c("E043", "ridge_stack_species"), "Ensemble",
    ifelse(d$context == "none", "No context",
           ifelse(d$context == "gram", "Gram", "Species"))
  )
)

# Modellnamen
d$label <- gsub("_", " ", d$model_id)
d$label[d$model_id == "E043"] <- "E043 | equal-weight ensemble"
d$label[d$model_id == "ridge_stack_species"] <- "Ridge stacking | species"

# Aufsteigend nach MAE sortieren
d <- d[order(d$mae), ]
d$label <- factor(d$label, levels = d$label)

colours <- c(
  "No context"    = "#9CA3AF",
  "Gram"          = "#56B4E9",
  "Species"       = "#0072B2",
  "Ensemble"      = "#D55E00",
  "Mean baseline" = "#484848"
)

p <- ggplot(d, aes(x = label, y = mae, fill = group)) +
  geom_col(width = 0.75) +
  geom_text(
    aes(label = sprintf("%.3f", mae)),
    angle = 50,
    hjust = 0,
    vjust = -0.3,
    size = 4.5
  ) +
  scale_fill_manual(values = colours, breaks = names(colours)) +
  scale_y_continuous(
    limits = c(0, max(d$mae, na.rm = TRUE) * 1.13),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    title = "AMP activity prediction: test MAE",
    subtitle = "Individual models, E043 and Ridge stacking ",
    x = NULL,
    y = expression("MAE on " * log[10] * "(MIC / [µg/mL])"),
    fill = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "top",
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    axis.title.y = element_text(size = 18),
    legend.text = element_text(size = 16),
    legend.key.size = grid::unit(0.8, "cm"),
    axis.text.x = element_text(
    angle = 90, hjust = 1, vjust = 0.5, size = 15
    ),
    plot.title = element_text(face = "bold", size = 25),
    plot.margin = margin(15, 15, 15, 15)
  )

p <- p + theme(
  axis.title.y = element_text(size = 18),
  axis.text.y = element_text(size = 14),
  axis.text.x = element_text(
    size = 10,
    angle = 45,
    hjust = 1,
    vjust = 1
  ),
  legend.text = element_text(size = 16),
  legend.key.size = grid::unit(0.8, "cm")
)

print(p)


print(p)

# Speichern im aktuellen Arbeitsverzeichnis
ggsave(
  "../MAE_comparison.png", plot = p,
  width = 20, height = 11, dpi = 300, bg = "white"
)

ggsave(
  "../MAE_comparison.pdf", plot = p,
  width = 20, height = 11, device = cairo_pdf
)


# 
# # Select ensembles
# e <- subset(
#   metrics,
#   result_type == "equal_weight_ensemble" |
#     model_id == "ridge_stack_species"
# )
# 
# # Long-format support
# if (all(c("metric", "value") %in% names(e))) {
#   e <- subset(e, tolower(metric) == "mae")
#   e$mae <- as.numeric(e$value)
# }
# 
# stopifnot("mae" %in% names(e), !anyDuplicated(e$model_id))
# 
# # Colours and labels
# e$group <- ifelse(
#   e$model_id == "E043", "E043",
#   ifelse(e$model_id == "ridge_stack_species",
#          "Ridge stacking", "Equal-weight ensemble")
# )
# 
# e$label <- e$model_id
# e$label[e$model_id == "ridge_stack_species"] <- "Ridge stacking"
# 
# # Sort by MAE
# e <- e[order(e$mae), ]
# e$label <- factor(e$label, levels = e$label)
# 
# p_ensembles <- ggplot(e, aes(x = label, y = mae, fill = group)) +
#   geom_col(width = 0.75) +
#   geom_text(
#     aes(label = sprintf("%.3f", mae)),
#     angle = 45,
#     hjust = 0,
#     vjust = -0.3,
#     size = 3.5
#   ) +
#   scale_fill_manual(
#     values = c(
#       "Equal-weight ensemble" = "#9CA3AF",
#       "E043" = "#D55E00",
#       "Ridge stacking" = "#0072B2"
#     ),
#     breaks = c("Equal-weight ensemble", "E043", "Ridge stacking")
#   ) +
#   scale_y_continuous(
#     limits = c(0, max(e$mae, na.rm = TRUE) * 1.15),
#     expand = expansion(mult = c(0, 0))
#   ) +
#   labs(
#     title = "AMP activity prediction: ensemble test MAE",
#     subtitle = "50 equal-weight ensembles and Ridge stacking | Lower is better",
#     x = NULL,
#     y = expression("MAE on " * log[10] * "(MIC / [µg/mL])"),
#     fill = NULL
#   ) +
#   theme_minimal(base_size = 12) +
#   theme(
#     legend.position = "top",
#     legend.text = element_text(size = 16),
#     legend.key.size = grid::unit(0.8, "cm"),
#     panel.grid.major.x = element_blank(),
#     panel.grid.minor = element_blank(),
#     axis.title.y = element_text(size = 18),
#     axis.text.y = element_text(size = 14),
#     axis.text.x = element_text(
#       angle = 45, hjust = 1, vjust = 1, size = 10
#     ),
#     plot.title = element_text(face = "bold", size = 18),
#     plot.margin = margin(15, 25, 15, 15)
#   )
# 
# print(p_ensembles)
# 
# ggsave(
#   "../MAE_overview.png", plot = p_ensembles,
#   width = 20, height = 10, dpi = 300, bg = "white"
# )
# 
# ggsave(
#   "../MAE_overview.pdf", plot = p_ensembles,
#   width = 20, height = 10, device = cairo_pdf)
#   
#   
#   
#   
#   
  
############################## 2nd plot with 50 ensempbles

# Select ensembles
e <- subset(
  metrics,
  result_type == "equal_weight_ensemble" |
    model_id == "ridge_stack_species")

# Long-format support
if (all(c("metric", "value") %in% names(e))) {
  e <- subset(e, tolower(metric) == "mae")
  e$mae <- as.numeric(e$value)
}

stopifnot("mae" %in% names(e), !anyDuplicated(e$model_id))

# Colours and labels
e$group <- ifelse(
  e$model_id == "E043", "E043",
  ifelse(e$model_id == "ridge_stack_species",
         "Ridge stacking", "Equal-weight ensemble")
)

e$label <- e$model_id
e$label[e$model_id == "ridge_stack_species"] <- "Ridge stacking"

# Sort by MAE
e <- e[order(e$mae), ]
e$label <- factor(e$label, levels = e$label)

p_ensembles <- ggplot(e, aes(x = label, y = mae, fill = group)) +
  geom_col(width = 0.75) +
  geom_text(
    aes(label = sprintf("%.3f", mae)),
    angle = 45,
    hjust = 0,
    vjust = -0.3,
    size = 3.5
  ) +
  scale_fill_manual(
    values = c(
      "Equal-weight ensemble" = "#9CA3AF",
      "E043" = "#D55E00",
      "Ridge stacking" = "#0072B2"
    ),
    breaks = c("Equal-weight ensemble", "E043", "Ridge stacking")
  ) +
  scale_y_continuous(
    limits = c(0, max(e$mae, na.rm = TRUE) * 1.15),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    title = "AMP activity prediction: ensemble test MAE",
    subtitle = "50 equal-weight ensembles and Ridge stacking | Lower is better",
    x = NULL,
    y = expression("MAE on " * log[10] * "(MIC / [µg/mL])"),
    fill = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "top",
    legend.text = element_text(size = 16),
    legend.key.size = grid::unit(0.8, "cm"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    axis.title.y = element_text(size = 18),
    axis.text.y = element_text(size = 14),
    axis.text.x = element_text(
      angle = 45, hjust = 1, vjust = 1, size = 10
    ),
    plot.title = element_text(face = "bold", size = 18),
    plot.margin = margin(15, 25, 15, 15)
  )

print(p_ensembles)

ggsave(
  "../MAE_ensembles.png", plot = p_ensembles,
  width = 20, height = 10, dpi = 300, bg = "white"
)

ggsave(
  "../MAE_ensembles.pdf", plot = p_ensembles,
  width = 20, height = 10, device = cairo_pdf
)


###########print remaining metrics
library(ggplot2)

# Long- und Wide-Format unterstützen
get_metric <- function(data, metric_name) {
  if (all(c("metric", "value") %in% names(data))) {
    out <- data[tolower(data$metric) == metric_name, ]
    out$score <- as.numeric(out$value)
  } else {
    if (!metric_name %in% names(data)) {
      stop(paste("Missing metric:", metric_name))
    }
    out <- data
    out$score <- as.numeric(out[[metric_name]])
  }
  
  out <- out[is.finite(out$score), ]
  
  if (nrow(out) == 0) stop(paste("No values for:", metric_name))
  stopifnot(!anyDuplicated(out$model_id))
  
  out
}

metric_settings <- list(
  rmse = list(
    title = "RMSE",
    axis = "RMSE on log10(MIC / [µg/mL])",
    higher = FALSE
  ),
  r2 = list(
    title = "R²",
    axis = "R²",
    higher = TRUE
  ),
  spearman = list(
    title = "Spearman",
    axis = "Spearman rank correlation",
    higher = TRUE
  ),
  error_factor = list(
    title = "Error factor",
    axis = "Error factor (10^MAE)",
    higher = FALSE
  ),
  twofold_dilutions = list(
    title = "Twofold dilutions",
    axis = "MAE in twofold dilution steps",
    higher = FALSE
  )
)

make_metric_plot <- function(data, setting, ensembles = FALSE) {
  
  if (ensembles) {
    z <- subset(
      data,
      result_type == "equal_weight_ensemble" |
        model_id == "ridge_stack_species"
    )
    
    z$group <- ifelse(
      z$model_id == "E043", "E043",
      ifelse(z$model_id == "ridge_stack_species",
             "Ridge stacking", "Equal-weight ensemble")
    )
    
    z$label <- z$model_id
    z$label[z$model_id == "ridge_stack_species"] <- "Ridge stacking"
    
    colours <- c(
      "Equal-weight ensemble" = "#9CA3AF",
      "E043" = "#D55E00",
      "Ridge stacking" = "#0072B2"
    )
    
    subtitle <- "50 equal-weight ensembles and Ridge stacking"
    
  } else {
    z <- subset(
      data,
      result_type == "individual_model" |
        model_id %in% c("E043", "ridge_stack_species")
    )
    
    z$group <- ifelse(
      z$model_id == "mean_none", "Mean baseline",
      ifelse(
        z$model_id %in% c("E043", "ridge_stack_species"), "Ensemble",
        ifelse(z$context == "none", "No context",
               ifelse(z$context == "gram", "Gram", "Species"))
      )
    )
    
    z$label <- gsub("_", " ", z$model_id)
    z$label[z$model_id == "E043"] <- "E043 | equal-weight ensemble"
    z$label[z$model_id == "ridge_stack_species"] <-
      "Ridge stacking | species"
    
    colours <- c(
      "No context" = "#9CA3AF",
      "Gram" = "#56B4E9",
      "Species" = "#0072B2",
      "Ensemble" = "#D55E00",
      "Mean baseline" = "#484848"
    )
    
    subtitle <- "Individual models, E043 and Ridge stacking"
  }
  
  # Best performance on the left
  z <- z[order(z$score, decreasing = setting$higher), ]
  z$label <- factor(z$label, levels = z$label)
  
  direction <- if (setting$higher) "Higher is better" else "Lower is better"
  
  ggplot(z, aes(x = label, y = score, fill = group)) +
    geom_col(width = 0.75) +
    geom_text(
      aes(label = sprintf("%.3f", score)),
      angle = 45,
      hjust = 0,
      vjust = -0.3,
      size = 3.5
    ) +
    scale_fill_manual(values = colours, breaks = names(colours)) +
    scale_y_continuous(
      # Keep zero visible and allow negative R² values
      limits = c(
        min(0, min(z$score)) -
          ifelse(any(z$score < 0), 0.03 * max(abs(z$score)), 0),
        max(z$score) + 0.15 * max(abs(z$score))
      ),
      expand = expansion(mult = c(0, 0))
    ) +
    labs(
      title = paste("AMP activity prediction: test", setting$title),
      subtitle = paste(subtitle, direction, sep = " | "),
      x = NULL,
      y = setting$axis,
      fill = NULL
    ) +
    theme_minimal(base_size = 12) +
    theme(
      legend.position = "top",
      legend.text = element_text(size = 16),
      legend.key.size = grid::unit(0.8, "cm"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      axis.title.y = element_text(size = 18),
      axis.text.y = element_text(size = 14),
      axis.text.x = element_text(
        angle = 45, hjust = 1, vjust = 1, size = 10
      ),
      plot.title = element_text(face = "bold", size = 18),
      plot.margin = margin(15, 25, 15, 15)
    )
}

# Relative to getwd(): figures/scripts -> figures
output_dir <- ".."
plots <- list()

for (metric_name in names(metric_settings)) {
  
  metric_data <- get_metric(metrics, metric_name)
  
  for (ensemble_plot in c(FALSE, TRUE)) {
    
    plot_type <- if (ensemble_plot) "ensembles" else "comparison"
    plot_name <- paste(metric_name, plot_type, sep = "_")
    
    p <- make_metric_plot(
      metric_data,
      metric_settings[[metric_name]],
      ensembles = ensemble_plot
    )
    
    plots[[plot_name]] <- p
    
    plot_height <- if (ensemble_plot) 10 else 11
    
    ggsave(
      file.path(output_dir, paste0(plot_name, ".png")),
      plot = p,
      width = 20, height = plot_height,
      dpi = 300, bg = "white"
    )
    
    ggsave(
      file.path(output_dir, paste0(plot_name, ".pdf")),
      plot = p,
      width = 20, height = plot_height,
      device = cairo_pdf
    )
  }
}

# Einzelne Plots anzeigen
print(plots[["rmse_comparison"]])
print(plots[["r2_ensembles"]])