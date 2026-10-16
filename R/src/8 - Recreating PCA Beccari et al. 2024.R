# Recreate body-size-corrected PCA from Beccari et al. (2024)

# Author(s): Reilly O'Connor
# Version: 2026-08-11

# Load packages
library(tidyverse)
library(cowplot)

# Load Data
df_beccari <- read.table("../Slow_Fast_Stability/R/Data/Beccari et al 2024/mammalTraitsImputed.txt", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE) %>%
  rownames_to_column("species")

#Load Beccari et al.'s saved body-size regressions and residual/PCA output
df_lms <- readRDS("../Slow_Fast_Stability/R/Data/Beccari et al 2024/Regressions_Life_history_space.rds")

df_beccari_published <- read.table("../Slow_Fast_Stability/R/Data/Beccari et al 2024/Mammal_BMcor_Def copy.txt", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE) %>%
  rownames_to_column("species")

#Traits used to construct the body-size-corrected life-history space...
life_history_traits <- c("ls", "ly", "long", "gest", "wea", "fmat")

#Regress each log-transformed trait against log-transformed body mass and pull out residuals, reproduces the size correction used by Beccari and Colleagues...
df_body_mass_corrected <- df_beccari %>%
  dplyr::select(species, all_of(life_history_traits), bm, General_system) %>%
  mutate(
    across(
      all_of(life_history_traits),
      ~ residuals(lm(.x ~ bm)),
      .names = "{.col}_residual"
    )
  )

#Perform PCA...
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

#Double check that reconstruction matches original PCA from Beccari
cor(df_pca_recreated$PC1, df_beccari_published$PC1)
plot(df_pca_recreated$PC1, df_beccari_published$PC1)
cor(df_pca_recreated$PC2, df_beccari_published$PC2)
plot(df_pca_recreated$PC2, df_beccari_published$PC2)

#Loadings provide the interpretation of the recreated axes.
pca_loadings <- as.data.frame(beccari_pca$rotation[, 1:2]) %>%
  rownames_to_column("trait") %>%
  mutate(
    PC1 = -PC1,
    PC2 = -PC2
  )

print(pca_loadings)

pca_variance <- summary(beccari_pca)$importance[2, 1:2]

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

gg_pca_plot <- ggplot(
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

gg_pca_plot

# ggsave("../Slow_Fast_Stability/R/Figures/Figure S3 Beccari_PCA_regular.jpg", gg_pca_plot, width = 7, height = 6, dpi = 300)
