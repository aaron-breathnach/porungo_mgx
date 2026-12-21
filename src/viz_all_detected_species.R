source("src/analysis_common.R")

inputs <- read_inputs()
meta <- inputs$meta
original <- inputs$original12

# Abbreviate genus names for plotting
abbreviated_species_label <- function(x) {
  sub("^([A-Za-z])[^ ]* ", "\\1. ", species_label(x))
}

# Shared formatting for species labels
species_axis_theme <- theme(
  axis.text.y.right = element_text(
    face = "italic",
    hjust = 0,
    margin = margin(l = 4)
  )
)

# Prepare species profiles
species <- original[
  , colnames(original) != "Unclassified", drop = FALSE
]

long <- long_matrix(species) %>%
  left_join(meta, by = "sample_id")

positive <- long %>%
  filter(abundance > 0)


# ============================================================
# Species detection frequency
# ============================================================

counts <- positive %>%
  count(species, group, name = "n")

species_order <- counts %>%
  group_by(species) %>%
  summarise(n = sum(n), .groups = "drop") %>%
  arrange(n, species) %>%
  pull(species)

counts$species <- factor(
  counts$species,
  levels = species_order
)

plot_counts <- ggplot(counts, aes(n, species, fill = group)) +
  geom_col(color = "black", width = 1) +
  scale_x_reverse(
    expand = expansion(mult = c(0.1, 0))
  ) +
  scale_y_discrete(
    position = "right",
    labels = abbreviated_species_label
  ) +
  scale_fill_manual(values = source_colors) +
  theme_classic(base_size = 12) +
  species_axis_theme +
  theme(
    legend.position = "left"
  ) +
  labs(
    x = "Number of samples",
    y = NULL,
    fill = "Source"
  )

save_plot("all_detected_species", plot_counts, 8, 10)


# ============================================================
# Screening for species of potential food-safety relevance
# ============================================================

pathogens <- read.delim("data/CZ_ID_pathogen_list_2024.txt")

if (!"taxon_name" %in% names(pathogens) ||
    anyNA(pathogens$taxon_name)) {
  stop("Invalid pathogen list.")
}

screened <- colnames(species)[
  species_label(colnames(species)) %in% unique(pathogens$taxon_name) &
    species_label(colnames(species)) != "Saccharomyces cerevisiae"
]

detected_species <- screened[
  colSums(species[, screened, drop = FALSE] > 0) > 0
]

detections <- positive %>%
  filter(species %in% detected_species) %>%
  transmute(
    sample_id,
    group,
    producer,
    species = species_label(species),
    estimated_relative_abundance_percent = abundance
  )

write_table(detections, "food_safety_positive_detections")

if (!length(detected_species)) {
  stop("No screened species detected; a detection heatmap cannot be drawn.")
}


# ============================================================
# Potential pathogen detection heatmap
# ============================================================

tiles <- long %>%
  filter(species %in% detected_species) %>%
  mutate(
    sample_label = factor(
      paste(producer, group),
      levels = paste(meta$producer, meta$group)
    ),
    detection = factor(
      ifelse(abundance > 0, "Detected", "Not detected"),
      levels = c("Detected", "Not detected")
    )
  )

stopifnot(
  nrow(tiles) == nrow(meta) * length(detected_species),
  length(unique(tiles$sample_label)) == 12
)

plot_tiles <- ggplot(
  tiles,
  aes(sample_label, species, fill = detection)
) +
  geom_tile(color = "white") +
  geom_text(
    data = filter(tiles, abundance > 0),
    aes(label = sprintf("%.2f", abundance)),
    color = "white",
    size = 3
  ) +
  scale_x_discrete(
    drop = FALSE,
    expand = expansion(mult = c(0, 0))
  ) +
  scale_y_discrete(
    position = "right",
    labels = species_label,
    expand = expansion(mult = c(0, 0))
  ) +
  scale_fill_manual(
    values = c(
      "Detected" = "#C93312",
      "Not detected" = "#899DA4"
    )
  ) +
  theme_minimal(base_size = 12) +
  species_axis_theme +
  theme(
    legend.position = "left",
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  labs(
    x = NULL,
    y = NULL,
    fill = NULL,
    subtitle = "Taxonomic DNA detection; not evidence of viability or risk"
  ) +
  coord_equal()

save_plot("pathogenic_species", plot_tiles, 9, 5)

capture.output(
  sessionInfo(),
  file = file.path(out_dir, "sessionInfo_detection.txt")
)