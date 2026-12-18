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
figures <- file.path(out_dir, "figures",
                     paste0(c("composition", "all_detected_species", "pathogenic_species"), ".png"))
stopifnot(all(file.exists(figures)), all(file.info(figures)$size > 10000))
cat("Validation passed: alignment, totals, producer p-value, exhaustive group test, matching, detections, and three figures.\n")
