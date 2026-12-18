source("src/analysis_common.R")
library(vegan)
library(ape)
library(patchwork)
library(permute)

set.seed(20251218)
inputs <- read_inputs()
meta <- inputs$meta
original <- inputs$original12
classified <- inputs$classified
write_table(data.frame(sample_id = rownames(inputs$original), total = inputs$totals,
                       unclassified = inputs$original[, "Unclassified"]), "input_abundance_checks")
write_table(cbind(sample_id = rownames(original), as.data.frame(original, check.names = FALSE)),
            "original_species_profiles")
write_table(cbind(sample_id = rownames(classified), as.data.frame(classified, check.names = FALSE)),
            "classified_species_profiles")

pair_indices <- function(meta) {
  producers <- sort(unique(meta$producer))
  cheese <- match(producers, meta$producer[meta$group == "Cheese"])
  whey <- match(producers, meta$producer[meta$group == "Whey"])
  list(producers = producers, cheese = which(meta$group == "Cheese")[cheese],
       whey = which(meta$group == "Whey")[whey])
}
pairs <- pair_indices(meta)
stopifnot(!anyNA(unlist(pairs)))

# All 2^6 label swaps, with identity excluded because adonis2 adds it back.
swaps <- as.matrix(expand.grid(rep(list(0:1), 6)))
perms <- t(apply(swaps, 1, function(bits) {
  idx <- seq_len(nrow(meta))
  for (i in which(bits == 1)) idx[c(pairs$cheese[i], pairs$whey[i])] <- idx[c(pairs$whey[i], pairs$cheese[i])]
  idx
}))
perms <- perms[rowSums(swaps) != 0, , drop = FALSE]
stopifnot(nrow(perms) == 63, all(apply(perms, 1, function(x) all(meta$producer[x] == meta$producer))))

all_permutations <- function(x) {
  if (length(x) == 1) return(matrix(x, nrow = 1))
  do.call(rbind, lapply(seq_along(x), function(i) cbind(x[i], all_permutations(x[-i]))))
}
assignments <- all_permutations(seq_len(6))
stopifnot(nrow(assignments) == 720, !anyDuplicated(as.data.frame(assignments)))

spearman_exact <- function(x, y) {
  if (sd(x) == 0 || sd(y) == 0) return(c(rho = NA_real_, p = NA_real_))
  rho <- cor(x, y, method = "spearman")
  permuted <- apply(assignments, 1, function(a) cor(x, y[a], method = "spearman"))
  c(rho = rho, p = mean(abs(permuted) >= abs(rho) - 1e-12))
}

compute_stats <- function(x, label) {
  shannon <- vegan::diversity(x, index = "shannon")
  q <- shannon[pairs$cheese]; w <- shannon[pairs$whey]
  wilcox <- wilcox.test(q, w, paired = TRUE, alternative = "two.sided", exact = TRUE)
  spearman <- spearman_exact(q, w)
  distance <- vegan::vegdist(x, method = "bray")
  model <- vegan::adonis2(distance ~ producer + group, data = meta,
                          permutations = perms, by = "margin")
  d <- as.matrix(distance)
  matching <- apply(assignments, 1, function(a) sum(d[cbind(pairs$cheese, pairs$whey[a])]^2))
  observed <- sum(d[cbind(pairs$cheese, pairs$whey)]^2)
  matching_p <- mean(matching <= observed + 1e-12)
  summary <- data.frame(profile = label, producer_R2 = model["producer", "R2"],
                        group_R2 = model["group", "R2"],
                        group_p_within_producer = model["group", "Pr(>F)"],
                        producer_matching_sum_squares = observed,
                        producer_matching_p = matching_p, wilcoxon_V = unname(wilcox$statistic),
                        wilcoxon_p = wilcox$p.value, shannon_spearman_rho = unname(spearman["rho"]),
                        shannon_spearman_p = unname(spearman["p"]), cheese_higher_pairs = sum(q > w))
  list(shannon = shannon, distance = distance, model = model, summary = summary,
       matching = data.frame(sum_squared_distance = matching, observed = abs(matching - observed) < 1e-12))
}

original_stats <- compute_stats(original, "original_including_unclassified")
stats <- compute_stats(classified, "classified_only")
write_table(stats$matching, "producer_matching_permutations")
write_table(cbind(meta, shannon = unname(stats$shannon)), "shannon_individual")
shannon_df <- cbind(meta, shannon = unname(stats$shannon))
shannon_summary <- shannon_df %>% group_by(group) %>%
  summarise(n = n(), median = median(shannon), q1 = quantile(shannon, .25),
            q3 = quantile(shannon, .75), .groups = "drop")
write_table(shannon_summary, "shannon_summary")
shannon_pairs <- data.frame(producer = pairs$producers,
                            Cheese = unname(stats$shannon[pairs$cheese]),
                            Whey = unname(stats$shannon[pairs$whey]))
write_table(shannon_pairs, "shannon_pairs")
permanova <- as.data.frame(stats$model)
permanova$term <- rownames(permanova)
set.seed(20251218)
producer_model <- vegan::adonis2(stats$distance ~ producer + group, data = meta, by = "margin",
                                 permutations = how(blocks = factor(meta$group), nperm = 9999))
# Group uses within-producer swaps; producer uses within-group permutations.
# The producer model's group p-value is not interpretable because group is fixed within blocks.
permanova["producer", "Pr(>F)"] <- producer_model["producer", "Pr(>F)"]
permanova$p_interpretable <- permanova$term %in% c("producer", "group")
original_stats$summary$producer_p_blocks <- NA_real_
stats$summary$producer_p_blocks <- permanova["producer", "Pr(>F)"]
write_table(rbind(original_stats$summary, stats$summary), "statistical_comparison")
write_table(permanova, "permanova_marginal")
set.seed(20251218)

ordination <- ape::pcoa(stats$distance)
coords <- data.frame(sample_id = rownames(ordination$vectors), ordination$vectors[, 1:2], row.names = NULL) %>%
  left_join(meta, by = "sample_id")
write_table(coords, "pcoa_coordinates")
disp <- vegan::betadisper(stats$distance, group = meta$group, type = "median")
disp_df <- data.frame(sample_id = names(disp$distances), group = meta$group,
                      distance_to_group_spatial_median = unname(disp$distances))
write_table(disp_df, "dispersion_diagnostic")
capture.output(anova(disp), file = file.path(out_dir, "tables", "dispersion_anova_exploratory.txt"))

dmat <- as.matrix(stats$distance)
ij <- which(upper.tri(dmat), arr.ind = TRUE)
distances <- data.frame(sample1 = rownames(dmat)[ij[, 1]], sample2 = colnames(dmat)[ij[, 2]],
                        group1 = meta$group[ij[, 1]], group2 = meta$group[ij[, 2]],
                        producer1 = meta$producer[ij[, 1]], producer2 = meta$producer[ij[, 2]],
                        distance = dmat[ij])
write_table(distances, "bray_curtis_pairs")
dist_plot <- distances %>% mutate(type = case_when(
  producer1 == producer2 ~ "Cheese-Whey\nsame producer",
  group1 == "Cheese" & group2 == "Cheese" ~ "Cheese-Cheese\ndifferent producers",
  group1 == "Whey" & group2 == "Whey" ~ "Whey-Whey\ndifferent producers",
  TRUE ~ NA_character_)) %>% filter(!is.na(type))

top_bar <- colnames(original)[colnames(original) != "Unclassified" &
                               colSums(original > 1) > .1 * nrow(original)]
bar <- long_matrix(original) %>% left_join(meta, by = "sample_id") %>%
  mutate(species = ifelse(species %in% c(top_bar, "Unclassified"), species, "Other")) %>%
  group_by(sample_id, group, producer, species) %>% summarise(abundance = sum(abundance), .groups = "drop")
bar$species <- ifelse(bar$species %in% c("Other", "Unclassified"), bar$species, species_label(bar$species))
bar_palette <- setNames(grDevices::hcl.colors(length(unique(bar$species)), "Dark 3"), sort(unique(bar$species)))
bar_palette[c("Other", "Unclassified")] <- c("lightgrey", "darkgrey")
p_bar <- ggplot(bar, aes(group, abundance, fill = species)) + geom_col(color = "black", width = 1) +
  facet_grid(~producer) + scale_fill_manual(values = bar_palette) +
  labs(x = "Source", y = "Abundance (%)", fill = "Species") + theme_bw(base_size = 12)
p_alpha <- ggplot(shannon_df, aes(group, shannon)) + geom_boxplot(outlier.shape = NA) +
  geom_line(aes(group = producer), color = "grey70", linetype = "dashed") +
  geom_point(aes(fill = producer), shape = 21, size = 3) + scale_fill_manual(values = producer_colors) +
  labs(x = "Source", y = "Shannon index", fill = "Producer",
       subtitle = sprintf("Paired Wilcoxon p = %.4f", stats$summary$wilcoxon_p)) + theme_classic(base_size = 12)
p_alpha_cor <- ggplot(shannon_pairs, aes(Cheese, Whey)) +
  geom_point(aes(fill = producer), shape = 21, size = 3) + scale_fill_manual(values = producer_colors) +
  labs(x = "Shannon index of cheese", y = "Shannon index of whey", fill = "Producer",
       subtitle = sprintf("Spearman rho = %.3f", stats$summary$shannon_spearman_rho)) + theme_classic(base_size = 12)
p_pcoa <- ggplot(coords, aes(Axis.1, Axis.2)) + geom_point(aes(fill = producer, shape = group), size = 3) +
  scale_fill_manual(values = producer_colors) + scale_shape_manual(values = c(Cheese = 21, Whey = 23)) +
  guides(fill = guide_legend(override.aes = list(shape = 21))) +
  labs(x = sprintf("PCoA1 (%.2f%%)", 100 * ordination$values$Relative_eig[1]),
       y = sprintf("PCoA2 (%.2f%%)", 100 * ordination$values$Relative_eig[2]),
       fill = "Producer", shape = "Source",
       subtitle = sprintf("Producer R2 = %.3f, p = %.4f; source R2 = %.3f, p = %.4f",
                          stats$summary$producer_R2, stats$summary$producer_p_blocks,
                          stats$summary$group_R2, stats$summary$group_p_within_producer)) +
  theme_classic(base_size = 12)
p_dists <- ggplot(dist_plot, aes(type, distance)) + geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = .2, color = "steelblue", alpha = .5) +
  labs(x = "Measurement", y = "Bray-Curtis distance", subtitle = "Descriptive; distances are not independent") +
  theme_classic(base_size = 12)
save_plot("composition", p_bar / (p_alpha | p_alpha_cor) / (p_pcoa | p_dists) +
            plot_annotation(tag_levels = "A"), 14, 15)

capture.output(sessionInfo(), file = file.path(out_dir, "sessionInfo.txt"))
