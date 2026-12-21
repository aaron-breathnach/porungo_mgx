library(ggplot2)
library(dplyr)
library(tidyr)

source_colors <- c(Cheese = "#FBA72A", Whey = "#5785C1")
producer_colors <- setNames(RColorBrewer::brewer.pal(6, "Dark2"), paste0("P", 1:6))
out_dir <- file.path("report", "revised")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "tables"), recursive = TRUE, showWarnings = FALSE)

write_table <- function(x, name) {
  write.table(x, file.path(out_dir, "tables", paste0(name, ".tsv")),
              sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}

read_inputs <- function() {
  metadata <- read.delim("data/metadata.tsv", check.names = FALSE)
  raw <- read.delim("data/merged_metaphlan_tables.txt", skip = 1, check.names = FALSE)

  if (!identical(names(metadata), c("sample_id", "group", "producer")) ||
      anyNA(metadata) || anyDuplicated(metadata$sample_id) ||
      anyDuplicated(metadata[c("group", "producer")])) stop("Invalid or duplicated metadata.")

  ids <- sub("_.*", "", sub("^Natan_", "", names(raw)[-1]))
  if (anyDuplicated(ids) || !setequal(ids, metadata$sample_id)) stop("Sample identifiers do not match.")

  taxa <- raw[[1]]
  keep <- taxa == "UNCLASSIFIED" | (grepl("s__", taxa, fixed = TRUE) & !grepl("t__", taxa, fixed = TRUE))
  names_taxa <- sub(".*[|]", "", taxa[keep])
  names_taxa[names_taxa == "UNCLASSIFIED"] <- "Unclassified"
  if (anyDuplicated(names_taxa) || sum(names_taxa == "Unclassified") != 1L) stop("Duplicated or missing taxon identifiers.")

  values <- as.matrix(raw[keep, -1, drop = FALSE])
  if (!is.numeric(values) || anyNA(values) || any(!is.finite(values)) || any(values < 0))
    stop("Abundances must be finite, nonnegative numbers.")

  original <- t(values)
  dimnames(original) <- list(ids, names_taxa)
  original <- original[metadata$sample_id, , drop = FALSE]
  totals <- rowSums(original)
  if (any(abs(totals - 100) > 0.01)) stop("Unexpected species plus unclassified abundance total.")

  selected <- metadata$group %in% c("Cheese", "Whey")
  meta <- metadata[selected, , drop = FALSE]
  if (nrow(meta) != 12 || length(unique(meta$producer)) != 6 ||
      any(table(meta$producer, meta$group) != 1)) stop("Expected one cheese and one whey sample for each of six producers.")

  meta <- meta[order(meta$producer, match(meta$group, c("Cheese", "Whey"))), , drop = FALSE]
  rownames(meta) <- meta$sample_id
  original12 <- original[meta$sample_id, , drop = FALSE]
  classified <- original12[, colnames(original12) != "Unclassified", drop = FALSE]
  classified <- classified[, colSums(classified) > 0, drop = FALSE]
  if (any(rowSums(classified) <= 0)) stop("A retained sample has no classified species.")

  classified <- classified / rowSums(classified) * 100
  if (any(abs(rowSums(classified) - 100) > 1e-8)) stop("Renormalization failed.")
  stopifnot(identical(rownames(classified), meta$sample_id))
  list(metadata = metadata, meta = meta, original = original, original12 = original12,
       classified = classified, totals = totals)
}

long_matrix <- function(x, value = "abundance") {
  out <- as.data.frame(x, check.names = FALSE)
  out$sample_id <- rownames(x)
  pivot_longer(out, -sample_id, names_to = "species", values_to = value)
}

species_label <- function(x) gsub("_", " ", sub("^s__", "", x))

save_plot <- function(name, plot, width, height) {
  ggsave(file.path(out_dir, "figures", paste0(name, ".png")), plot,
         width = width, height = height, dpi = 300, bg = "white")
}
