library(tidyverse)

get_pal <- function(x) {
  
  pals <- list()
  
  pals[["source"]] <- c("#FBA72A", "#5785C1")
  names(pals[["source"]]) <- c("Cheese", "Whey")
  
  pals[["producer"]] <- RColorBrewer::brewer.pal(6, "Dark2")
  names(pals[["producer"]]) <- paste0("P", c(1:6))
  
  return(pals[[x]])
  
}

tidy_species_name <- function(x) {
  if (grepl("s__", x)) {
    strings <- x %>%
      str_replace("s__", "") %>%
      str_split("_") %>%
      unlist()
    part_1 <- str_sub(strings[1], 1, 1)
    part_2 <- strings[2]
    species_name <- sprintf("*%s. %s*", part_1, part_2)
  } else {
    species_name <- x
  }
  return(species_name)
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

make_stacked_bar_chart <- function(mpa, metadata) {
  
  top_spp <- get_top_spp(mpa)
  
  dat <- mpa %>%
    pivot_longer(!sample_id, names_to = "species", values_to = "relab") %>%
    mutate(species = ifelse(species %in% top_spp, species, "Other")) %>%
    group_by(sample_id, species) %>%
    summarise(relab = sum(relab)) %>%
    ungroup() %>%
    inner_join(metadata, by = "sample_id") %>%
    filter(group %in% c("Cheese", "Whey")) %>%
    mutate(group = factor(group, levels = c("Cheese", "Whey")))
  
  dat$species <- dat$species %>%
    lapply(tidy_species_name) %>%
    unlist()
  
  other_unclassified <- c("Other", "Unclassified")
  
  tmp <- unique(dat$species)
  spp <- tmp[!tmp %in% other_unclassified]
  species <- c(spp, other_unclassified)
  pal <- c(wesanderson::wes_palettes$Cavalcanti1, "lightgrey", "darkgrey")
  names(pal) <- species
  
  ggplot(dat, aes(x = group, y = relab)) +
    facet_grid(~ producer) +
    geom_bar(
      aes(fill = species),
      stat = "identity",
      position = "stack",
      colour = "black",
      width = 1
    ) +
    theme_bw(base_size = 12.5) +
    theme(
      axis.title = element_text(face = "bold"),
      legend.title = element_text(face = "bold"),
      legend.text = ggtext::element_markdown(),
      strip.text = element_text(face = "bold")
    ) +
    labs(x = "Source", y = "Abundance (%)", fill = "Species") +
    scale_x_discrete(expand = expansion(mult = c(0, 0))) +
    scale_y_continuous(expand = expansion(mult = c(0, 0))) +
    scale_fill_manual(values = pal, breaks = species)
  
}

make_alpha_div_plot <- function(mpa, metadata) {
  
  dat <- mpa %>%
    filter(grepl("Q|S", sample_id)) %>%
    column_to_rownames("sample_id")
  
  p_inp_1 <- vegan::diversity(dat) %>%
    as.data.frame() %>%
    rename(shannon = 1) %>%
    rownames_to_column("sample_id") %>%
    inner_join(metadata, by = "sample_id")
  
  stats <- p_inp_1 %>%
    rstatix::wilcox_test(shannon ~ group, paired = TRUE) %>%
    rstatix::add_xy_position()
  
  p1 <- ggplot(p_inp_1, aes(x = group, y = shannon)) +
    geom_boxplot(outlier.shape = NA) +
    geom_line(
      aes(group = producer),
      colour = "lightgrey",
      linetype = "dashed"
    ) +
    geom_point(aes(fill = producer), pch = 21, size = 3) +
    theme_classic(base_size = 12.5) +
    theme(
      axis.title = element_text(face = "bold"),
      legend.title = element_text(face = "bold")
    ) +
    labs(x = "Source", y = "Shannon index", fill = "Producer") +
    scale_fill_manual(values = get_pal("producer")) +
    ggpubr::stat_pvalue_manual(stats, label = "p")
  
  p_inp_2 <- p_inp_1 %>%
    select(group, shannon, producer) %>%
    pivot_wider(names_from = "group", values_from = "shannon")
  
  ann <- p_inp_2 %>%
    select(-1) %>%
    rstatix::cor_test(method = "spearman") %>%
    mutate(label = sprintf("\U03C1=%s", round(cor, 3))) %>%
    mutate(x = -Inf, y = Inf)
  
  p2 <- ggplot(p_inp_2, aes(x = Cheese, y = Whey)) +
    geom_smooth(method = "lm", colour = "darkblue") +
    geom_point(aes(fill = producer), pch = 21, size = 3) +
    geom_text(
      data = ann,
      aes(x = x, y = y, label = label),
      hjust = -1,
      vjust = +2
    ) +
    theme_classic(base_size = 12.5) +
    theme(
      axis.title = element_text(face = "bold"),
      legend.title = element_text(face = "bold")
    ) +
    scale_fill_manual(values = get_pal("producer")) +
    labs(
      x = "Shannon index of cheese",
      y = "Shannon index of whey",
      fill = "Producer"
    )
  
  patchwork::wrap_plots(p1, p2)
  
}

make_beta_div_plot <- function(mpa, metadata) {
  
  dat <- mpa %>%
    filter(grepl("Q|S", sample_id)) %>%
    column_to_rownames("sample_id")
  
  data <- metadata %>%
    filter(grepl("Q|S", sample_id)) %>%
    column_to_rownames("sample_id")
  
  veg_dis <- vegan::vegdist(dat)
  
  pcoa <- ape::pcoa(veg_dis)
  
  p_inp_1 <- pcoa$vectors[,1:2] %>%
    as.data.frame() %>%
    rownames_to_column("sample_id") %>%
    inner_join(metadata, by = "sample_id")
  
  xlab <- paste0("PCoA1 (", round(100 * pcoa$values[[1, 2]], 2), "%)")
  ylab <- paste0("PCoA1 (", round(100 * pcoa$values[[2, 2]], 2), "%)")
  
  permanova <- vegan::adonis2(
    veg_dis ~ producer + group,
    data = data,
    by = "margin"
  ) %>%
    as.data.frame() %>%
    rownames_to_column("covariate") %>%
    select(1, 4, 6) %>%
    rename(p = 3) %>%
    drop_na() %>%
    mutate(covariate = recode(
      covariate,
      "producer" = "Producer",
      "group" = "Source"
    )) %>%
    mutate(label = sprintf(
      "%s: *R*<sup>2</sup>=%s, *p*=%s",
      covariate,
      round(R2, 3),
      round(p, 3)
    ))
  
  label <- paste0(c("PERMANOVA:", permanova$label), collapse = "<br>")
  
  ann <- tibble(
    x = min(p_inp_1$Axis.1),
    y = max(p_inp_1$Axis.2),
    label = label
  )
  
  p1 <- ggplot(p_inp_1, aes(x = Axis.1, y = Axis.2)) +
    geom_point(aes(fill = producer, shape = group), size = 3) +
    ggtext::geom_richtext(
      data = ann,
      aes(x = x, y = y, label = label),
      fill = NA,
      label.color = NA,
      label.padding = grid::unit(rep(0, 4), "pt"),
      hjust = 0,
      vjust = 1
    ) +
    labs(
      x = xlab,
      y = ylab,
      fill = "Producer",
      shape = "Source"
    ) +
    theme_classic(base_size = 12.5) +
    theme(
      axis.title = element_text(face = "bold"),
      legend.title = element_text(face = "bold")
    ) +
    scale_fill_manual(values = get_pal("producer")) +
    scale_shape_manual(values = c(21, 23)) +
    guides(fill = "none")
  
  dists <- veg_dis %>%
    as.matrix() %>%
    as.data.frame() %>%
    rownames_to_column("sample1") %>%
    pivot_longer(!sample1, names_to = "sample2", values_to = "dist") %>%
    filter(grepl("Q|S", sample1) & grepl("Q|S", sample2) & sample1 < sample2) %>%
    inner_join(metadata[,c(1, 3)], by = c("sample1" = "sample_id")) %>%
    inner_join(metadata[,c(1, 3)], by = c("sample2" = "sample_id"))
  
  lvls <- c(
    "Cheese–Whey\n(same producer)",
    "Cheese–Cheese\n(different producers)",
    "Whey–Whey\n(different producers)"
  )
  
  intra <- dists %>%
    filter(producer.x == producer.y & sample1 != sample2) %>%
    mutate(type = lvls[1]) %>%
    select(type, dist)
  
  inter_cheese <- dists %>%
    filter(producer.x != producer.y & sample1 != sample2) %>%
    filter(grepl("Q", sample1) & grepl("Q", sample2)) %>%
    mutate(type = lvls[2]) %>%
    select(type, dist)
  
  inter_whey <- dists %>%
    filter(producer.x != producer.y & sample1 != sample2) %>%
    filter(grepl("S", sample1) & grepl("S", sample2)) %>%
    mutate(type = lvls[3]) %>%
    select(type, dist)
  
  p_inp_2 <- rbind(intra, inter_cheese, inter_whey) %>%
    mutate(type = factor(type, levels = lvls))
  
  p2 <- ggplot(p_inp_2, aes(x = type, y = dist)) +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(
      colour = "steelblue",
      fill = "steelblue",
      width = 0.25,
      pch = 21,
      alpha = 0.5,
      show.legend = FALSE
    ) +
    theme_classic(base_size = 12.5) +
    theme(axis.title = element_text(face = "bold")) +
    labs(x = "Measurement", y = "Bray-Curtis distance")
  
  patchwork::wrap_plots(p1, p2)
  
}

make_line_plots <- function(mpa, metadata) {
  
  top_spp <- get_top_spp(mpa)[which(grepl("s__", get_top_spp(mpa)))]
  
  clr <- mpa[,-1] %>%
    compositions::clr() %>%
    as.data.frame() %>%
    select(all_of(top_spp)) %>%
    mutate(sample_id = mpa$sample_id) %>%
    pivot_longer(!sample_id, names_to = "species", values_to = "clr") %>%
    inner_join(metadata, by = "sample_id")
  
  clr$species <- clr$species %>%
    lapply(tidy_species_name) %>%
    unlist()
  
  clr_q <- clr %>%
    filter(grepl("Q", sample_id)) %>%
    select(producer, species, clr) %>%
    rename(Cheese = 3)
  
  clr_s <- clr %>%
    filter(grepl("S", sample_id)) %>%
    select(producer, species, clr) %>%
    rename(Whey = 3)
  
  p_inp <- inner_join(clr_q, clr_s, by = c("producer", "species"))
  
  ann <- lapply(unique(p_inp$species), function(sp) {
    
    inp <- p_inp %>%
      filter(species == sp)
    
    p_inp %>%
      filter(species == sp) %>%
      select(Cheese, Whey) %>%
      rstatix::cor_test(method = "spearman") %>%
      mutate(species = sp) %>%
      select(species, cor, p) %>%
      mutate(label = sprintf("\U03C1=%s", round(cor, 3)))
    
  }) %>%
    bind_rows()
  
  ggplot(p_inp, aes(x = Cheese, y = Whey)) +
    facet_wrap(~ species, scales = "free") +
    geom_smooth(method = "lm", colour = "darkblue") +
    geom_point(pch = 21, size = 2, fill = "darkred") +
    geom_text(
      data = ann,
      aes(x = -Inf, y = Inf, label = label),
      hjust = -0.05,
      vjust = +1.05
    ) +
    labs(
      x = "**CLR in Cheese**",
      y = "**CLR in Whey**"
    ) +
    theme_bw(base_size = 12.5) +
    theme(
      axis.title.x = ggtext::element_markdown(),
      axis.title.y = ggtext::element_markdown(),
      panel.grid = element_blank(),
      strip.text.x = ggtext::element_markdown(face = "bold")
    )
  
}

make_heatmap <- function(mpa, metadata) {
  
  spp <- get_top_spp(mpa, abundance = 0.01, prevalence = 0.25) %>%
    lapply(function(x) if (x != "Unclassified") x) %>%
    unlist()
  
  dat <- mpa %>%
    filter(grepl("Q|S", sample_id)) %>%
    column_to_rownames("sample_id") %>%
    compositions::clr() %>%
    {.[,spp]} %>%
    t()
  
  ann <- metadata %>%
    column_to_rownames("sample_id") %>%
    rename(Source = 1, Producer = 2) %>%
    select(2, 1)
  
  pal_1 <- get_pal("source")
  pal_2 <- get_pal("producer")
  
  pal <- list(
    Source = pal_1,
    Producer = pal_2
  )
  
  p <- pheatmap::pheatmap(
    dat,
    show_colnames = FALSE,
    annotation_col = ann,
    annotation_colors = pal,
    color = colorspace::diverge_hcl(100, palette = "Blue-Red3")
  )
  
  ggplotify::as.ggplot(p)
  
}

##########
## main ##
##########

metadata <- read_delim("data/metadata.tsv")

mpa <- read_delim("data/merged_metaphlan_tables.txt", skip = 1) %>%
  setNames(names(.) %>%
             str_replace("Natan_", "") %>%
             str_replace("_.*", "")) %>%
  rename(clade_name = 1) %>%
  filter(grepl("UNCLASSIFIED|s__", clade_name) & !grepl("t__", clade_name)) %>%
  mutate(clade_name = gsub(".*\\|", "", clade_name) %>%
           str_replace("UNCLASSIFIED", "Unclassified")) %>%
  pivot_longer(!clade_name, names_to = "sample_id", values_to = "relab") %>%
  pivot_wider(names_from = "clade_name", values_from = "relab")

p1 <- make_stacked_bar_chart(mpa, metadata)
p2 <- make_alpha_div_plot(mpa, metadata)
p3 <- make_beta_div_plot(mpa, metadata)
p4 <- make_line_plots(mpa, metadata)
p5 <- make_heatmap(mpa, metadata)

p <- patchwork::wrap_plots(
  p1,
  p2,
  p3,
  nrow = 3
) +
  patchwork::plot_annotation(tag_levels = "A") +
  patchwork::plot_layout(guides = "collect")

out_dir <- "report/figures"

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

filenames <- sprintf(
  "%s/%s.png",
  out_dir,
  c("composition", "correlation", "heatmap")
)

ggsave(filenames[1], p, width = 12.5, height = 15)
ggsave(filenames[2], p4, width = 10, height = 7.5)
ggsave(filenames[3], p5, width = 7.5, height = 3.75, bg = "white")
