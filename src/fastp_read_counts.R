files <- list.files(file.path("reads", "processed"), pattern = "\\.json$", full.names = TRUE)
if (!length(files)) stop("No fastp JSON reports found in reads/processed.")

counts <- do.call(rbind, lapply(files, function(file) {
  summary <- jsonlite::fromJSON(file)$summary
  version <- summary$fastp_version
  before <- summary$before_filtering$total_reads
  after <- summary$after_filtering$total_reads
  if (length(version) != 1 || is.na(version) || !is.character(version) || !nzchar(version) ||
      length(before) != 1 || !is.numeric(before) || is.na(before) || !is.finite(before) || before < 0 ||
      length(after) != 1 || !is.numeric(after) || is.na(after) || !is.finite(after) || after < 0)
    stop("Missing or invalid fastp summary fields in ", file)
  data.frame(sample = sub("\\.json$", "", basename(file)),
             fastp_version = version, before_filtering_total_reads = before,
             after_filtering_total_reads = after)
}))

write.table(counts, file.path("data", "read_counts.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
