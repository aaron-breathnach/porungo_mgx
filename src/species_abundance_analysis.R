source("src/analysis_common.R")
library(tidyverse)

get_pal <- function(x) {
  pals <- list()

  pals[["source"]] <- c("#FBA72A", "#5785C1")
  names(pals[["source"]]) <- c("Cheese", "Whey")

  pals[["producer"]] <- RColorBrewer::brewer.pal(6, "Dark2")
  names(pals[["producer"]]) <- paste0("P", 1:6)

  pals[[x]]
}

tidy_species_name <- function(x) {
  if (grepl("s__", x)) {
    strings <- x %>%
      str_replace("s__", "") %>%
      str_split("_") %>%
      unlist()
    part_1 <- str_sub(strings[1], 1, 1)
    part_2 <- strings[2]
    sprintf("*%s. %s*", part_1, part_2)
  } else {
    x
  }
}

get_top_spp <- function(mpa, abundance = 1, prevalence = 0.1) {
  mpa %>%
    pivot_longer(!sample_id, names_to = "species", values_to = "relab") %>%
    filter(relab > abundance) %>%
    group_by(species) %>%
    tally() %>%
    filter(n > prevalence * nrow(mpa)) %>%
    pull(species)
}

all_permutations <- function(x) {
  if (length(x) == 1) return(matrix(x, nrow = 1))
  do.call(rbind, lapply(seq_along(x), function(i) cbind(x[i], all_permutations(x[-i]))))
}

spearman_exact <- function(x, y, assignments) {
  if (length(unique(x)) < 2 || length(unique(y)) < 2)
    return(c(rho = NA_real_, p = NA_real_))

  rho <- cor(x, y, method = "spearman")
  permuted <- apply(assignments, 1, function(a) cor(x, y[a], method = "spearman"))
  c(rho = rho, p = mean(abs(permuted) >= abs(rho) - 1e-12))
}

inputs <- read_inputs()
meta <- inputs$meta
relative_abundance <- inputs$original12[, colnames(inputs$original12) != "Unclassified", drop = FALSE]
profile_table <- as.data.frame(relative_abundance, check.names = FALSE) %>%
  rownames_to_column("sample_id")

producers <- sort(unique(meta$producer))
cheese <- match(producers, meta$producer[meta$group == "Cheese"])
whey <- match(producers, meta$producer[meta$group == "Whey"])
pairs <- list(
  producers = producers,
  cheese = which(meta$group == "Cheese")[cheese],
  whey = which(meta$group == "Whey")[whey]
)
stopifnot(
  nrow(meta) == 12,
  length(producers) == 6,
  !anyNA(unlist(pairs)),
  identical(rownames(relative_abundance), meta$sample_id)
)

assignments <- all_permutations(seq_along(producers))
stopifnot(nrow(assignments) == 720)
stopifnot(all(is.na(spearman_exact(rep(0, 6), seq_len(6), assignments))))

correlation_species <- get_top_spp(profile_table, abundance = 1, prevalence = 0.1)
correlation_results <- lapply(correlation_species, function(species) {
  result <- spearman_exact(
    relative_abundance[pairs$cheese, species],
    relative_abundance[pairs$whey, species],
    assignments
  )
  data.frame(
    species = species_label(species),
    rho = unname(result["rho"]),
    p_value = unname(result["p"]),
    n_pairs = length(producers),
    n_permutations = nrow(assignments)
  )
}) %>%
  bind_rows()
correlation_results$p_adjusted <- p.adjust(correlation_results$p_value, method = "BH")
correlation_results <- correlation_results %>%
  select(species, rho, p_value, p_adjusted, n_pairs, n_permutations)
write_table(correlation_results, "species_correlations")

correlation_plot_data <- lapply(correlation_species, function(species) {
  data.frame(
    species = tidy_species_name(species),
    producer = pairs$producers,
    Cheese = unname(relative_abundance[pairs$cheese, species]),
    Whey = unname(relative_abundance[pairs$whey, species])
  )
}) %>%
  bind_rows()
correlation_plot_stats <- correlation_results %>%
  mutate(
    species = vapply(correlation_species, tidy_species_name, character(1)),
    label = ifelse(
      is.na(rho),
      "\U03C1=NA",
      paste0("\U03C1=", format(round(rho, 3), trim = TRUE))
    )
  )

correlation_plot <- ggplot(correlation_plot_data, aes(x = Cheese, y = Whey)) +
  facet_wrap(~species, scales = "free") +
  geom_smooth(method = "lm", colour = "darkblue") +
  geom_point(pch = 21, size = 2, fill = "darkred") +
  geom_text(
    data = correlation_plot_stats,
    aes(x = -Inf, y = Inf, label = label),
    hjust = -0.25,
    vjust = 1.5
  ) +
  labs(
    x = "**Relative abundance in Cheese (%)**",
    y = "**Relative abundance in Whey (%)**"
  ) +
  theme_bw(base_size = 12.5) +
  theme(
    axis.title.x = ggtext::element_markdown(),
    axis.title.y = ggtext::element_markdown(),
    panel.grid = element_blank(),
    strip.text.x = ggtext::element_markdown(face = "bold")
  )
save_plot("correlation", correlation_plot, 10, 7.5)

##------------------------------------------------------------------------------
## species abundance heatmap
##------------------------------------------------------------------------------

heatmap_species <- get_top_spp(
  profile_table, abundance = 0.01, prevalence = 0.25
)

heatmap_data <- t(relative_abundance[, heatmap_species, drop = FALSE])

heatmap_table <- data.frame(
  species = species_label(rownames(heatmap_data)),
  as.data.frame(heatmap_data, check.names = FALSE),
  check.names = FALSE
)
write_table(heatmap_table, "species_abundance_heatmap")

# Transform relative abundances for visualisation
heatmap_data_log <- log1p(heatmap_data)

annotation_col <- data.frame(
  sample_id = meta$sample_id,
  group = meta$group,
  producer = meta$producer
) %>%
  column_to_rownames("sample_id") %>%
  rename(Source = group, Producer = producer) %>%
  select(Producer, Source)

annotation_colors <- list(
  Source = get_pal("source"),
  Producer = get_pal("producer")
)

heatmap_max <- max(heatmap_data)
stopifnot(length(heatmap_species) > 0, heatmap_max > 0)

# Evenly spaced legend breaks on the log-transformed scale
legend_breaks <- seq(0, log1p(heatmap_max), length.out = 6)

# Back-transform legend labels to percentages
legend_labels <- paste0(
  signif(expm1(legend_breaks), 2),
  "%"
)

# Remove taxonomic prefixes and replace underscores
species_names <- species_label(rownames(heatmap_data))

# Abbreviate genus names
species_names <- sub(
  "^([A-Za-z])[^ ]* ",
  "\\1. ",
  species_names
)

# Italicise species names
species_labels <- as.expression(lapply(
  species_names,
  function(x) bquote(italic(.(x)))
))

heatmap <- pheatmap::pheatmap(
  heatmap_data_log,
  silent = TRUE,
  show_colnames = FALSE,
  labels_row = species_labels,
  annotation_col = annotation_col,
  annotation_colors = annotation_colors,
  color = viridis::viridis(100),
  breaks = seq(0, log1p(heatmap_max), length.out = 101),
  legend_breaks = legend_breaks,
  legend_labels = legend_labels
)

heatmap_plot <- ggplotify::as.ggplot(heatmap)
save_plot("heatmap", heatmap_plot, 7.5, 3.75)

capture.output(sessionInfo(), file = file.path(out_dir, "sessionInfo_species_abundance.txt"))
