# Porungo cheese metagenomics

Downstream analysis of MetaPhlAn profiles for the shotgun metagenomics manuscript on artisanal Porungo cheese and fermented whey.

## Samples and inputs

Sample codes use `L` for milk, `Q` for cheese and `S` for fermented whey. The digit 1-6 identifies producer P1-P6. Six milk metagenomes were excluded from comparative analyses because at least 99% of their reads were unclassified; six cheese and six whey metagenomes remain.

The inputs in `data/` are:

- `merged_metaphlan_tables.txt`: merged MetaPhlAn relative abundance profiles, including unclassified reads.
- `metadata.tsv`: sample identifiers, sample types and producers.
- `CZ_ID_pathogen_list_2024.txt`: species list used for taxonomic food-safety screening.

## Upstream processing

Reads were quality-filtered with fastp using default filtering parameters, and profiled with MetaPhlAn 4 using the `mpa_vJan25_CHOCOPhlAnSGB_202503` database. The merged table identifies this database; the original report lists fastp 1.0.1 and MetaPhlAn 4.2.2, but upstream logs should be checked to confirm versions and the selected index. The analysis below does not reprocess reads.

`src/run_workflow.py` generates fastp and MetaPhlAn shell commands from `src/config.ini`. Run it from the repository root with `python src/run_workflow.py --db-dir <directory>`, where the directory contains `mpa_vJan25_CHOCOPhlAnSGB_202503`. It creates command scripts but does not execute them.

On the server containing `reads/processed/*.json`, `Rscript src/fastp_read_counts.R` extracts fastp version and before/after filtering read counts into `data/read_counts.tsv`. This optional step is separate from the downstream pipeline and requires jsonlite.

## Reproduce downstream results

Run from the repository root:

```text
Rscript src/compositional_analysis.R
Rscript src/species_abundance_analysis.R
Rscript src/viz_all_detected_species.R
Rscript src/validate_revision.R
Rscript -e "rmarkdown::render('report/report.Rmd', output_file='analysis_report.html', output_dir='report/revised')"
```

Rendering requires Pandoc. If it is installed with RStudio but not on PATH, set `RSTUDIO_PANDOC` to its containing directory.

Required packages and versions used in `report/revised/sessionInfo.txt`: vegan 2.7-2, ape 5.8-1, permute 0.9-8, ggplot2 4.0.1, dplyr 1.1.4, tidyr 1.3.1, patchwork 1.3.2 and RColorBrewer 1.1-3. The species abundance figures additionally use tidyverse 2.0.0, ggtext 0.1.2, pheatmap 1.0.13, colorspace 2.1-2 and ggplotify 0.1.3. The current composition plot also uses wesanderson 0.3.7. Rendering used rmarkdown 2.30 and knitr 1.50; the optional fastp script used jsonlite 2.0.0. The recorded R version is 4.5.2. See the session information files for transitive packages.

`src/species_abundance_analysis.R` independently writes the restored `correlation.png` and `heatmap.png` figures, the exact-permutation `species_correlations.tsv` table, the plotted `species_abundance_heatmap.tsv` matrix, and `sessionInfo_species_abundance.txt` under `report/revised/`. It uses original MetaPhlAn percentages for the 12 cheese and whey samples, excludes unclassified abundance without renormalizing, and does not change the other analysis outputs. See `docs/analysis_revision_log.md` for the audit, statistical choices and limitations. The species correlations are exploratory because there are only six pairs and the measurements are compositional. Pathogen-list hits are taxonomic DNA detections, not evidence of viability, virulence or food-safety risk.
