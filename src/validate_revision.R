source("src/analysis_common.R")
library(vegan)

inputs <- read_inputs()
meta <- inputs$meta
x <- inputs$classified
tables <- file.path(out_dir, "tables")
read_result <- function(name) read.delim(file.path(tables, paste0(name, ".tsv")), check.names = FALSE)
result <- read_result("statistical_comparison")
revised <- result[result$profile == "classified_only", ]
checks <- read_result("input_abundance_checks")
stopifnot(nrow(meta) == 12, all(checks$unclassified[checks$sample_id %in%
            inputs$metadata$sample_id[inputs$metadata$group == "Milk"]] >= 99),
          all(abs(rowSums(x) - 100) < 1e-8), !("Unclassified" %in% colnames(x)),
          all(colSums(x) > 0), identical(rownames(x), meta$sample_id))

distance <- as.matrix(vegdist(x, method = "bray"))
center <- diag(12) - matrix(1 / 12, 12, 12)
gower <- -0.5 * center %*% (distance^2) %*% center
projection <- function(formula, data) {
  design <- model.matrix(formula, data)
  design %*% solve(crossprod(design), t(design))
}
trace <- function(a) sum(diag(a))
reduced <- projection(~ producer, meta)
full <- projection(~ producer + group, meta)
ss_group <- trace((full - reduced) %*% gower)
ss_residual <- trace((diag(12) - full) %*% gower)
observed_f <- ss_group / (ss_residual / 5)
swaps <- expand.grid(rep(list(0:1), 6))
producers <- sort(unique(meta$producer))
permuted_f <- apply(swaps, 1, function(bits) {
  altered <- meta
  for (i in which(bits == 1)) {
    rows <- which(meta$producer == producers[i])
    altered$group[rows] <- rev(altered$group[rows])
  }
  h <- projection(~ producer + group, altered)
  trace((h - reduced) %*% gower) / (trace((diag(12) - h) %*% gower) / 5)
})
independent_p <- mean(permuted_f >= observed_f - 1e-10)
stopifnot(abs(independent_p - revised$group_p_within_producer) < 1e-12,
          abs(ss_group / trace(gower) - revised$group_R2) < 1e-12)

permanova <- read_result("permanova_marginal")
producer_p <- permanova$`Pr(>F)`[permanova$term == "producer"]
group_p <- permanova$`Pr(>F)`[permanova$term == "group"]
stopifnot(length(producer_p) == 1, !is.na(producer_p), producer_p >= 0, producer_p <= 1,
          producer_p == revised$producer_p_blocks,
          length(group_p) == 1, !is.na(group_p), abs(group_p - independent_p) < 1e-12,
          all(permanova$p_interpretable[permanova$term %in% c("producer", "group")]))

matching <- read_result("producer_matching_permutations")
observed <- sum(vapply(producers, function(p) {
  rows <- which(meta$producer == p)
  distance[rows[1], rows[2]]^2
}, numeric(1)))
grid <- as.matrix(expand.grid(rep(list(seq_len(6)), 6)))
valid <- rep(TRUE, nrow(grid))
for (i in seq_len(5)) for (j in (i + 1):6) valid <- valid & grid[, i] != grid[, j]
grid <- grid[valid, , drop = FALSE]
cheese <- match(producers, meta$producer[meta$group == "Cheese"])
whey <- match(producers, meta$producer[meta$group == "Whey"])
cheese <- which(meta$group == "Cheese")[cheese]
whey <- which(meta$group == "Whey")[whey]
independent_matching <- apply(grid, 1, function(a) sum(distance[cbind(cheese, whey[a])]^2))
stopifnot(nrow(matching) == 720,
          nrow(grid) == 720,
          max(abs(sort(matching$sum_squared_distance) - sort(independent_matching))) < 1e-12,
          abs(mean(matching$sum_squared_distance <= observed + 1e-12) - revised$producer_matching_p) < 1e-12)

shannon <- read_result("shannon_individual")
stopifnot(identical(shannon$sample_id, meta$sample_id),
          max(abs(shannon$shannon - diversity(x))) < 1e-12)

detections <- read_result("food_safety_positive_detections")
pos <- which(inputs$original12[, colnames(inputs$original12) != "Unclassified", drop = FALSE] > 0, arr.ind = TRUE)
species <- inputs$original12[, colnames(inputs$original12) != "Unclassified", drop = FALSE]
names_list <- unique(read.delim("data/CZ_ID_pathogen_list_2024.txt")$taxon_name)
expected <- data.frame(sample_id = rownames(species)[pos[, 1]],
                       species = species_label(colnames(species)[pos[, 2]]),
                       abundance = species[pos])
expected <- expected[expected$species %in% names_list & expected$species != "Saccharomyces cerevisiae", ]
key <- function(d) paste(d$sample_id, d$species, sep = "|")
stopifnot(setequal(key(detections), key(expected)), nrow(detections) == nrow(expected),
          max(abs(detections$estimated_relative_abundance_percent -
                    expected$abundance[match(key(detections), key(expected))])) < 1e-12)

correlation_species <- names(which(colSums(species > 1) > 0.1 * nrow(species)))
heatmap_species <- names(which(colSums(species > 0.01) > 0.25 * nrow(species)))
species_correlations <- read_result("species_correlations")
species_abundance_heatmap <- read_result("species_abundance_heatmap")
all_permutations <- function(x) {
  if (length(x) == 1) return(matrix(x, nrow = 1))
  do.call(rbind, lapply(seq_along(x), function(i) cbind(x[i], all_permutations(x[-i]))))
}
species_assignments <- all_permutations(seq_len(6))
expected_correlations <- lapply(sort(correlation_species), function(taxon) {
  q <- species[cheese, taxon]
  w <- species[whey, taxon]
  if (length(unique(q)) < 2 || length(unique(w)) < 2) {
    return(data.frame(species = species_label(taxon), rho = NA_real_, p_value = NA_real_))
  }
  rho <- cor(q, w, method = "spearman")
  permuted <- apply(species_assignments, 1, function(a) cor(q, w[a], method = "spearman"))
  data.frame(species = species_label(taxon), rho = rho,
             p_value = mean(abs(permuted) >= abs(rho) - 1e-12))
}) %>% bind_rows()
same_numeric <- function(actual, expected) {
  all((is.na(actual) & is.na(expected)) |
        (is.finite(actual) & is.finite(expected) & abs(actual - expected) < 1e-12))
}
species_correlations <- species_correlations[
  match(expected_correlations$species, species_correlations$species), ]
expected_adjusted <- p.adjust(expected_correlations$p_value, method = "BH")
heatmap_matrix <- t(species[, sort(heatmap_species), drop = FALSE])
species_abundance_heatmap <- species_abundance_heatmap[
  match(species_label(rownames(heatmap_matrix)), species_abundance_heatmap$species), ]
stopifnot(
  nrow(species_correlations) == length(correlation_species),
  identical(species_correlations$species, expected_correlations$species),
  all(species_correlations$n_pairs == 6),
  all(species_correlations$n_permutations == 720),
  same_numeric(species_correlations$rho, expected_correlations$rho),
  same_numeric(species_correlations$p_value, expected_correlations$p_value),
  same_numeric(species_correlations$p_adjusted, expected_adjusted),
  nrow(species_abundance_heatmap) == length(heatmap_species),
  identical(names(species_abundance_heatmap)[-1], meta$sample_id),
  max(abs(as.matrix(species_abundance_heatmap[, meta$sample_id]) - heatmap_matrix)) < 1e-12
)

figures <- file.path(out_dir, "figures",
                     paste0(c("composition", "all_detected_species", "pathogenic_species",
                              "correlation", "heatmap"), ".png"))
stopifnot(all(file.exists(figures)), all(file.info(figures)$size > 10000))
cat("Validation passed: existing analyses, exact species correlations, raw abundance heatmap, detections, and five figures.\n")
