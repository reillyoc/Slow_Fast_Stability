# Recreate the body-size-corrected PCA from Beccari et al. (2024)

# Author(s): Reilly O'Connor
# Version: 2026-08-11

# Load packages
library(tidyverse)
library(patchwork)

# Data paths assume that the script is run from the project R/src directory.
beccari_dir <- "../Slow_Fast_IS_Stability/R/Data/Beccari et al 2024"

# Raw, log-transformed and imputed mammal life-history traits.
# The first column contains species names separated by whitespace.
df_beccari <- read.table(
  file = file.path(beccari_dir, "mammalTraitsImputed.txt"),
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE
) %>%
  rownames_to_column("species")

# Beccari et al.'s saved body-size regressions and residual/PCA output are
# retained below for validation of the reconstruction.
df_lms <- readRDS(file.path(beccari_dir, "Regressions_Life_history_space.rds"))
df_beccari_published <- read.table(
  file = file.path(beccari_dir, "Mammal_BMcor_Def copy.txt"),
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE
) %>%
  rownames_to_column("species")

# Traits used to construct the body-size-corrected life-history space.
life_history_traits <- c("ls", "ly", "long", "gest", "wea", "fmat")

# Regress each log-transformed trait against log-transformed body mass and
# retain the residuals. This reproduces the size correction used by Beccari
# et al. (2024).
df_body_mass_corrected <- df_beccari %>%
  dplyr::select(species, all_of(life_history_traits), bm, General_system) %>%
  mutate(
    across(
      all_of(life_history_traits),
      ~ residuals(lm(.x ~ bm)),
      .names = "{.col}_residual"
    )
  )

# PCA is performed on standardized residual traits. PCA signs are arbitrary;
# the sign orientation below is chosen to match Beccari et al.'s published PC1
# and PC2 columns (slow species toward positive PC1).
pca_residuals <- df_body_mass_corrected %>%
  dplyr::select(ends_with("_residual"))

beccari_pca <- prcomp(
  pca_residuals,
  center = TRUE,
  scale. = TRUE
)

df_pca_recreated <- df_body_mass_corrected %>%
  dplyr::select(species, bm, General_system) %>%
  bind_cols(
    as_tibble(beccari_pca$x[, 1:2], .name_repair = "minimal") %>%
      setNames(c("PC1_raw", "PC2_raw"))
  ) %>%
  mutate(
    PC1 = -PC1_raw,
    PC2 = -PC2_raw
  )

# Confirm that the reconstruction matches the supplied Beccari residuals and
# PCA scores up to numerical precision and the arbitrary PCA sign convention.
residual_check <- map_dfr(life_history_traits, function(trait) {
  tibble(
    trait = trait,
    max_abs_difference = max(abs(
      df_body_mass_corrected[[paste0(trait, "_residual")]] -
        df_beccari_published[[trait]]
    ))
  )
})

pca_check <- tibble(
  PC1_correlation = cor(df_pca_recreated$PC1, df_beccari_published$PC1),
  PC2_correlation = cor(df_pca_recreated$PC2, df_beccari_published$PC2),
  PC1_variance_explained = summary(beccari_pca)$importance[2, 1],
  PC2_variance_explained = summary(beccari_pca)$importance[2, 2]
)

print(residual_check)
print(pca_check)

# Loadings provide the interpretation of the recreated axes.
pca_loadings <- as.data.frame(beccari_pca$rotation[, 1:2]) %>%
  rownames_to_column("trait") %>%
  mutate(
    PC1 = -PC1,
    PC2 = -PC2
  )

print(pca_loadings)

pca_variance <- summary(beccari_pca)$importance[2, 1:2]

# -------------------------------------------------------------------------
# Recreate the four-panel life-history-space figure (Figure 1a-d).
#
# Beccari et al. estimate a species-level bivariate normal distribution around
# each species' PC1/PC2 score and then aggregate those distributions within the
# global mammal set and each environmental realm. The implementation below
# reproduces that probabilistic-density logic without requiring the TPD package.
# -------------------------------------------------------------------------

pc_data <- df_pca_recreated %>%
  dplyr::select(species, PC1, PC2, General_system)

# Match the common per-axis uncertainty used by Beccari et al. (2024): the
# diagonal of ks::Hpi.diag applied to the global PC scores. This is the same
# bandwidth selector used internally by TPDsMean. If ks is unavailable, fall
# back to the empirical standard deviations so the PCA figure remains usable.
pc_sd <- if (requireNamespace("ks", quietly = TRUE)) {
  sqrt(diag(ks::Hpi.diag(as.matrix(pc_data[, c("PC1", "PC2")]))))
} else {
  sqrt(diag(cov(pc_data[, c("PC1", "PC2")])))
}

grid_n <- 200
grid_x <- seq(min(pc_data$PC1) - 0.75, max(pc_data$PC1) + 0.75,
              length.out = grid_n)
grid_y <- seq(min(pc_data$PC2) - 0.75, max(pc_data$PC2) + 0.75,
              length.out = grid_n)
grid <- expand_grid(PC1 = grid_x, PC2 = grid_y)

# Calculate the equally weighted mixture of species-level bivariate normal
# distributions for a selected set of species.
mixture_density <- function(data, grid, pc_sd) {
  density_matrix <- matrix(0, nrow = nrow(grid), ncol = nrow(data))
  for (i in seq_len(nrow(data))) {
    density_matrix[, i] <-
      dnorm(grid$PC1, mean = data$PC1[i], sd = pc_sd[1]) *
      dnorm(grid$PC2, mean = data$PC2[i], sd = pc_sd[2])
  }

  density <- rowMeans(density_matrix)
  out <- grid %>% mutate(density = density)
  cell_area <- diff(grid_x)[1] * diff(grid_y)[1]
  out %>%
    mutate(probability = density * cell_area / sum(density * cell_area))
}

# Convert a probability distribution on the grid into 50% and 99% probability
# contour thresholds, following the highest-density-region logic used by TPD.
contour_thresholds <- function(density_data) {
  ordered <- density_data %>% arrange(desc(density))
  cumulative <- cumsum(ordered$probability)
  tibble(
    probability_level = c(0.50, 0.99),
    threshold = c(
      ordered$density[which(cumulative >= 0.50)[1]],
      ordered$density[which(cumulative >= 0.99)[1]]
    )
  )
}

realm_labels <- c(
  ALL = "All mammals",
  F = "Aerial",
  T = "Terrestrial",
  W = "Aquatic"
)

realm_data <- map_dfr(names(realm_labels), function(realm) {
  subset_data <- if (realm == "ALL") {
    pc_data
  } else {
    filter(pc_data, General_system == realm)
  }

  density_data <- mixture_density(subset_data, grid, pc_sd)
  thresholds <- contour_thresholds(density_data)

  density_data %>%
    mutate(
      realm = realm,
      contour50 = thresholds$threshold[1],
      contour99 = thresholds$threshold[2]
    )
})

loading_data <- pca_loadings %>%
  transmute(
    trait = recode(
      str_remove(trait, "_residual"),
      ls = "ls",
      ly = "ly",
      long = "long",
      gest = "gest",
      wea = "wea",
      fmat = "fmat"
    ),
    PC1, PC2
  )

# Scale loading arrows to a visually useful length while preserving their
# direction in the PC1-PC2 space.
arrow_scale <- 0.65 * min(
  diff(range(pc_data$PC1)) / max(abs(loading_data$PC1)),
  diff(range(pc_data$PC2)) / max(abs(loading_data$PC2))
)

loading_data <- loading_data %>%
  mutate(
    xend = PC1 * arrow_scale,
    yend = PC2 * arrow_scale,
    label_x = xend * 1.12,
    label_y = yend * 1.12
  )

figure1_panel <- function(realm, show_loadings = FALSE) {
  panel_data <- filter(realm_data, realm == !!realm)

  p <- ggplot(panel_data, aes(x = PC1, y = PC2)) +
    geom_raster(aes(fill = density), interpolate = TRUE) +
    geom_contour(
      aes(z = density),
      breaks = c(unique(panel_data$contour99)[1], unique(panel_data$contour50)[1]),
      colour = "black",
      linewidth = 0.6
    ) +
    scale_fill_gradientn(
      colours = c("white", "#FDD49E", "#FC8D59", "#B30000"),
      guide = "none"
    ) +
    coord_equal() +
    labs(
      title = realm_labels[[realm]],
      x = "PC1 (fast-slow continuum)",
      y = "PC2 (reproductive strategy)"
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      axis.title = element_text(size = 10)
    )

  if (show_loadings) {
    p <- p +
      geom_segment(
        data = loading_data,
        aes(x = 0, y = 0, xend = xend, yend = yend),
        inherit.aes = FALSE,
        arrow = arrow(length = unit(0.18, "cm")),
        linewidth = 0.45,
        colour = "black"
      ) +
      geom_text(
        data = loading_data,
        aes(x = label_x, y = label_y, label = trait),
        inherit.aes = FALSE,
        size = 3
      )
  }

  p
}

figure1_recreated <- patchwork::wrap_plots(
  figure1_panel("ALL", show_loadings = TRUE),
  figure1_panel("F"),
  figure1_panel("T"),
  figure1_panel("W"),
  ncol = 2
) +
  patchwork::plot_annotation(tag_levels = "a")

print(figure1_recreated)

# -------------------------------------------------------------------------
# Simple PCA biplot: raw species scores and trait loading vectors.
# This is the conventional PCA visualization, without probabilistic density
# surfaces or TPD contours.
# -------------------------------------------------------------------------

regular_loading_scale <- 0.75 * min(
  diff(range(df_pca_recreated$PC1)) / max(abs(pca_loadings$PC1)),
  diff(range(df_pca_recreated$PC2)) / max(abs(pca_loadings$PC2))
)

regular_loadings <- pca_loadings %>%
  transmute(
    trait = recode(
      str_remove(trait, "_residual"),
      ls = "ls",
      ly = "ly",
      long = "long",
      gest = "gest",
      wea = "wea",
      fmat = "fmat"
    ),
    xend = PC1 * regular_loading_scale,
    yend = PC2 * regular_loading_scale,
    label_x = xend * 1.08,
    label_y = yend * 1.08,
    label_hjust = if_else(label_x < 0, 1, 0)
  )

regular_pca_plot <- ggplot(
  df_pca_recreated,
  aes(x = PC1, y = PC2)
) +
  geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.35) +
  geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.35) +
  geom_point(colour = "black", alpha = 0.35, size = 1.2) +
  geom_segment(
    data = regular_loadings,
    aes(x = 0, y = 0, xend = xend, yend = yend),
    inherit.aes = FALSE,
    arrow = arrow(length = unit(0.18, "cm")),
    linewidth = 0.45,
    colour = "black"
  ) +
  geom_text(
    data = regular_loadings,
    aes(x = label_x, y = label_y, label = trait, hjust = label_hjust),
    inherit.aes = FALSE,
    colour = "black",
    size = 3.5
  ) +
  scale_x_continuous(expand = expansion(mult = c(0.18, 0.22))) +
  scale_y_continuous(expand = expansion(mult = c(0.18, 0.18))) +
  coord_equal() +
  labs(
    x = sprintf("PC1 (%.1f%% variance)", 100 * pca_variance[1]),
    y = sprintf("PC2 (%.1f%% variance)", 100 * pca_variance[2])
  ) +
  theme_classic(base_size = 13)

print(regular_pca_plot)

# Optional outputs for downstream analyses.
# write.csv(df_pca_recreated, "../Outputs/Beccari_PCA_recreated.csv", row.names = FALSE)
# write.csv(pca_loadings, "../Outputs/Beccari_PCA_loadings.csv", row.names = FALSE)
ggsave("../Outputs/Beccari_Figure1_recreated.jpg", figure1_recreated,
       width = 12, height = 3.2, units = "in", dpi = 300)
ggsave("../Slow_Fast_IS_Stability/R/Figures/Figure S3 Beccari_PCA_regular.jpg", regular_pca_plot,
       width = 7, height = 6, units = "in", dpi = 300)
