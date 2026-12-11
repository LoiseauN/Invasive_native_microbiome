#======== PROJECT COM2LIFE ========
## Boxplots of alpha diversity (taxo_q0, taxo_q1, phylo_q0, phylo_q1)
## per species and per lake
library(dplyr)
library(tidyr)
library(ggplot2)

#out_dir <- here::here("output", "boxplots")
#dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

responses <- c("taxo_q0", "taxo_q1", "phylo_q0", "phylo_q1")
resp_labels <- c(taxo_q0  = "Taxonomic diversity (q = 0)",
                 taxo_q1  = "Taxonomic diversity (q = 1)",
                 phylo_q0 = "Phylogenetic diversity (q = 0)",
                 phylo_q1 = "Phylogenetic diversity (q = 1)")

metadata_alpha <- readRDS(here::here("data", "metadata_alpha.rds")) |>
  mutate(species = factor(origin), lake = factor(lake))

# ---- Lake abbreviations and order (decreasing Chla, left to right) ---------
# LEFT side must match the values of `lake` in your data
# (check with: unique(metadata_alpha$lake)); unmatched names are kept as is.
lake_abbr <- c("Cergy Large"         = "CERL",
               "Cergy Small"         = "CERS",
               "Créteil"             = "CRE",
               "Verneuil-sur-Seine"  = "VSS",
               "La Grande-Paroisse"  = "LGP",
               "Champs-sur-Marne"    = "CSS")
lake_expected <- c("CERL", "CERS", "CRE", "VSS", "LGP", "CSS")  # order you gave

abbr <- function(x) {
  x <- as.character(x)
  unname(ifelse(x %in% names(lake_abbr), lake_abbr[x], x))
}

# order computed from the data: decreasing median Chla per lake
lake_levels <- metadata_alpha |>
  group_by(lake) |>
  summarise(chla = median(Chla_median, na.rm = TRUE), .groups = "drop") |>
  arrange(desc(chla)) |>
  mutate(lake = abbr(lake)) |>
  pull(lake)
print(lake_levels)
if (!identical(lake_levels, lake_expected))
  warning("Chla order in the data (", paste(lake_levels, collapse = " > "),
          ") differs from the expected order (",
          paste(lake_expected, collapse = " > "), ")")

metadata_alpha <- metadata_alpha |>
  mutate(lake = factor(abbr(lake), levels = lake_levels))

# long format: one row per sample x metric
long <- metadata_alpha |>
  select(lake, species, all_of(responses)) |>
  pivot_longer(all_of(responses), names_to = "metric", values_to = "value") |>
  filter(!is.na(value)) |>
  mutate(metric = factor(metric, levels = responses, labels = resp_labels[responses]))

pal <- scale_fill_viridis_d(option = "D", end = 0.85, name = "Species")

theme_box <- theme_bw(base_size = 12) +
  theme(panel.grid.major.x = element_blank(),
        panel.grid.minor   = element_blank(),
        strip.background   = element_rect(fill = "grey95", colour = "grey60"),
        strip.text         = element_text(face = "bold"),
        legend.position    = "bottom")

# ---- 1. Per species -------------------------------------------------------
p_species <- ggplot(long, aes(species, value, fill = species)) +
  geom_boxplot(width = 0.6, outlier.shape = NA, alpha = 0.8) +
  geom_jitter(width = 0.12, size = 1.2, alpha = 0.45, colour = "grey20") +
  facet_wrap(~ metric, scales = "free_y", nrow = 2) +
  pal + labs(x = NULL, y = "Alpha diversity") +
  theme_box + theme(legend.position = "none")

ggsave(file.path(out_dir, "boxplot_by_species.png"), p_species,
       width = 9, height = 7, dpi = 300)

# ---- 2. Per lake, coloured by species --------------------------------------
n_lake <- nlevels(long$lake)

p_lake <- ggplot(long, aes(lake, value, fill = species)) +
  geom_boxplot(position = position_dodge2(preserve = "single"),
               outlier.shape = NA, alpha = 0.8, linewidth = 0.4) +
  geom_point(position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.75),
             size = 0.9, alpha = 0.45, colour = "grey20") +
  facet_wrap(~ metric, scales = "free_y", ncol = 1) +
  pal + labs(x = "Lake", y = "Alpha diversity") +
  theme_box +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(out_dir, "boxplot_by_lake_and_species.png"), p_lake,
       width = max(8, 0.55 * n_lake + 3), height = 12, dpi = 300,
       limitsize = FALSE)