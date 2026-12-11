#======== PROJECT COM2LIFE ========
## Phylum-level stacked barplots: fish (by species) and water, side by side, ONE shared legend

library(phyloseq)
library(tidyverse)

physeq <- readRDS(here::here("Data", "mon_objet_physeq_17_06.rds"))

# ---- 1. Subsets ------------------------------------------------------------
physeq_fish  <- prune_samples(!grepl("BOI|JAB|VAI|SED|ADN", sample_names(physeq)), physeq)
physeq_water <- prune_samples(!grepl("BOI|JAB|VAI|SED|PER|LEP|GAR", sample_names(physeq)), physeq)
physeq_fish  <- prune_taxa(taxa_sums(physeq_fish)  > 0, physeq_fish)
physeq_water <- prune_taxa(taxa_sums(physeq_water) > 0, physeq_water)

# ---- 2. Lake renaming (same rules as code 1) -------------------------------
rename_sample <- function(x) {
  x |> gsub("CHA", "CSM", x = _) |> gsub("CRJ", "CERL", x = _) |>
    gsub("TRI", "CERS", x = _) |> gsub("CTL", "CRE", x = _) |>
    gsub("GDP", "LGP", x = _) |> gsub("VER", "VSS", x = _)
}
rename_lake <- function(x) {
  x |> gsub("CHA", "CSM", x = _) |> gsub("CRJ1", "CERL", x = _) |>
    gsub("CRJ2", "CERS", x = _) |> gsub("CTL", "CRE", x = _) |>
    gsub("GDP", "LGP", x = _) |> gsub("VER", "VSS", x = _)
}
prep_physeq <- function(ps) {
  sample_names(ps) <- rename_sample(sample_names(ps))
  sd <- data.frame(sample_data(ps), check.names = FALSE)
  for (col in c("lake", "lake_origin"))
    if (col %in% colnames(sd)) sd[[col]] <- rename_lake(as.character(sd[[col]]))
  if ("samples" %in% colnames(sd)) sd$samples <- rename_sample(as.character(sd$samples))
  sd$lake_grp <- sub("_.*", "", as.character(sd[["lake"]]))
  sample_data(ps) <- sample_data(sd)
  ps
}
physeq_fish  <- prep_physeq(physeq_fish)
physeq_water <- prep_physeq(physeq_water)

# ---- 3. Phylum-level helpers -------------------------------------------------
rank_phylum <- rank_names(physeq_fish)[2]          # same as code 1

# Relative abundance per group (agglomerate -> relative -> merge -> relative)
phylum_table <- function(ps, group_var) {
  p <- tax_glom(ps, taxrank = rank_phylum, NArm = FALSE)
  p <- transform_sample_counts(p, function(x) x / sum(x))
  p <- merge_samples(p, group_var)
  p <- transform_sample_counts(p, function(x) x / sum(x))
  psmelt(p) |>
    mutate(Phylum = as.character(.data[[rank_phylum]]),
           group  = as.character(Sample)) |>
    group_by(Phylum, group) |>
    summarise(Abundance = sum(Abundance), .groups = "drop")
}

# ---- 4. Top 10 phyla: determined exactly as in code 1 (on fish samples) ------
phyla_fish <- tax_glom(physeq_fish, taxrank = rank_phylum, NArm = FALSE)
phyla_fish <- transform_sample_counts(phyla_fish, function(x) x / sum(x))
TopASV_p   <- names(sort(taxa_sums(phyla_fish), TRUE)[1:10])
top10_p    <- prune_species(TopASV_p, phyla_fish)
top10_p    <- prune_taxa(taxa_sums(top10_p) > 0, top10_p)
top_phyla  <- as.data.frame(tax_table(top10_p))

keep_phyla <- top_phyla$Phylum[!(top_phyla$Phylum %in% c("", " p__uncultured", NA, "Unknown Phylum"))]

# ---- 5. Tables for fish and water --------------------------------------------
panel_levels <- c("Perca fluviatilis", "Lepomis gibbosus", "Water")

fish_tab <- phylum_table(physeq_fish, "lake_origin") |>
  mutate(lake  = sub("_.*", "", group),
         panel = recode(sub(".*_", "", group),
                        PER = "Perca fluviatilis", LEP = "Lepomis gibbosus")) |>
  filter(panel %in% panel_levels)

water_tab <- phylum_table(physeq_water, "lake_grp") |>
  mutate(lake = group, panel = "Water")

all_tab <- bind_rows(fish_tab, water_tab) |>
  mutate(Phylum = ifelse(Phylum %in% keep_phyla, Phylum, "Other")) |>
  group_by(Phylum, lake, panel) |>
  summarise(Abundance = sum(Abundance), .groups = "drop") |>
  mutate(panel = factor(panel, levels = panel_levels))
# Phylum is left as a character so ggplot orders the legend alphabetically,
# exactly as in code 1 (that is what makes the colours match).

# ---- 6. Palette and order: identical to code 1 -------------------------------
color_palette <- c(
  "#3C5488",
  "#4DBBD5",
  "#B0E0E6",
  "#8491B4",
  "#cab2d6",
  "#AD002A",
  "lightgrey",
  "#F39B7F",
  "#fdbf6f",
  "#B09C85"
)

custom_order <- c("CSM", "LGP", "VSS", "CRE", "CERS", "CERL")

# ---- 7. Plot: 3 panels in one row, single legend -----------------------------
barplot_phylum <- ggplot2::ggplot(data = all_tab,
                                  ggplot2::aes(x = lake, y = Abundance, fill = Phylum)) +
  ggplot2::geom_bar(stat = "identity", position = "stack") +
  ggplot2::scale_x_discrete(limits = custom_order) +
  ggplot2::scale_fill_manual(values = color_palette) +
  ggplot2::theme_bw() +
  ggplot2::labs(y = "Relative Abundance") +
  ggplot2::theme(
    axis.title.x = ggplot2::element_text(size = 12),
    axis.title.y = ggplot2::element_text(size = 12),
    axis.text.x  = ggplot2::element_text(size = 10, angle = 45, hjust = 1),
    axis.text.y  = ggplot2::element_text(size = 10),
    legend.title = ggplot2::element_text(size = 14),
    legend.text  = ggplot2::element_text(size = 12),
    legend.position = "right",
    panel.border     = ggplot2::element_blank(),
    panel.grid.major = ggplot2::element_blank(),
    panel.grid.minor = ggplot2::element_blank(),
    axis.line        = ggplot2::element_line(colour = "black"),
    strip.text       = ggplot2::element_text(face = "italic", size = 11)
  ) +
  ggplot2::facet_wrap(ggplot2::vars(panel), nrow = 1)

barplot_phylum

ggplot2::ggsave(here::here("figures", "figure_1_revision.png"),
                plot = barplot_phylum, device = "png",
                width = 10, height = 5, dpi = 300)
