library(tidyverse)

setwd("/Users/aaron.walsh/Desktop/porungo_mgx/")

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

df <- mpa %>%
  filter(!grepl("L", sample_id)) %>%
  select(-2) %>%
  pivot_longer(!sample_id) %>%
  filter(value > 0) %>%
  mutate(source = ifelse(grepl("Q", sample_id), "Cheese", "Whey")) %>%
  group_by(name, source) %>%
  tally() %>%
  ungroup()

order <- df %>%
  group_by(name) %>%
  summarise(n = sum(n)) %>%
  arrange(n) %>%
  pull(name)

df$name <- factor(df$name, levels = order)

p <- ggplot(df, aes(x = n, y = name)) +
  geom_bar(
    stat = "identity",
    position = "stack",
    aes(fill = source),
    colour = "black",
    width = 1
  ) +
  theme_classic(base_size = 12.5) +
  theme(
    axis.title = element_text(face = "bold"),
    legend.position = "left",
    legend.title = element_text(face = "bold")
  ) +
  scale_x_reverse(expand = expansion(mult = c(0.1, 0))) +
  scale_y_discrete(
    position = "right",
    expand = expansion(mult = c(0, 0))
  ) +
  labs(x = "Number of samples", y = "Species", fill = "Source") +
  scale_fill_manual(values = get_pal("source"))

ggsave("report/figures/all_detected_species.png", p, height = 10, width = 7.5)

## pathogenic species

pathogens <- read_delim("data/CZ_ID_pathogen_list_2024.txt") %>%
  distinct()

bugs <- df %>%
  mutate_if(is.factor, as.character) %>%
  select(name) %>%
  distinct() %>%
  mutate(taxon_name = name %>%
           str_replace("s__", "") %>%
           str_replace("_", " ")
  ) %>%
  inner_join(pathogens, by = "taxon_name") %>%
  filter(taxon_name != "Saccharomyces cerevisiae") %>%
  pull(name)

clr <- mpa %>%
  column_to_rownames("sample_id") %>%
  compositions::clr()

dat <- mpa %>%
  select(sample_id, all_of(bugs)) %>%
  filter(!grepl("L", sample_id)) %>%
  pivot_longer(!sample_id, names_to = "species", values_to = "relab") %>%
  filter(relab > 0) %>%
  mutate(pres_abs = ifelse(relab > 0, "Present", "Absent") %>%
           factor(levels = c("Present", "Absent"))) %>%
  select(-relab) %>%
    pivot_wider(
      names_from = "species",
      values_from = "pres_abs",
      values_fill = "Absent"
    ) %>%
  pivot_longer(!sample_id)

p2 <- ggplot(dat, aes(x = sample_id, y = name)) +
  geom_tile(aes(fill = value)) +
  scale_x_discrete(expand = expansion(mult = c(0, 0))) +
  scale_y_discrete(
    position = "right",
    expand = expansion(mult = c(0, 0))
  ) +
  scale_fill_manual(values = c("#C93312", "#899DA4")) +
  theme(
    axis.title = element_text(face = "bold"),
    legend.position = "left",
    legend.title = element_text(face = "bold")
  ) +
  labs(x = "Sample ID", y = "Species", fill = "") +
  coord_equal()

ggsave("report/figures/pathogenic_species.png", p2, width = 5, height = 5)

