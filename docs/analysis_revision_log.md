# Downstream analysis revision

This log records the revised downstream analysis and restoration of the species-level correlation and heatmap figures using original MetaPhlAn relative abundances rather than CLR-transformed values. Current results and figures are in `report/revised/`.

## Audit findings

- The 18 profile columns map uniquely to the 18 metadata records. L1-L6, Q1-Q6 and S1-S6 correspond respectively to milk, cheese and whey; each numbered sample maps to producer P1-P6. The original beta-diversity calculation happened to have the same ordering in the current files, but did not explicitly align matrix and metadata; the paired Wilcoxon test likewise depended on row order.
- The original ecological matrix included the unclassified fraction as a species. Species selection for correlations and the heatmap used all 18 samples for prevalence, although only 12 were compared. The original CLR calls did not document zero handling and included milk and unclassified values. The previous report's heatmap description also misstated the actual selection threshold.
- Original PERMANOVA used unrestricted permutations without a seed despite matched sampling. Its producer p-value is not comparable to the separate exact matching test below. The PCoA second axis was mislabeled PCoA1. The original pairwise distance plot is descriptive; distances share samples.
- The original pathogen tile code discarded zero rows before constructing the grid, omitting samples without positive detections. Its script also had a machine-specific working directory and called an undefined `get_pal()`. Species-level plots displayed linear fits despite reporting Spearman correlations.
- The original report identifies fastp 1.0.1 and MetaPhlAn 4.2.2; these version claims cannot be independently confirmed from the merged table. Its database header identifies `mpa_vJan25_CHOCOPhlAnSGB_202503`, also referenced in the MetaPhlAn configuration. A former HUMAnN command referenced a different database and was not used for this downstream analysis. The profile-generation command does not explicitly pin a MetaPhlAn index with `-x`; confirm the actual upstream logs and parameters before submission. No reads were reprocessed.

## Revisions and rationale

The original species-level profiles and unclassified proportions are retained for composition and screening. Ecological analyses instead use only Q/S samples, discard unclassified and globally zero species, and close each remaining sample to 100%. The input contains 43 species rows; 41 occur in the retained samples. Original species plus unclassified totals are within 0.01 percentage points of 100 for all samples; milk unclassified values range from 99.04342% to 100%. Missing, nonfinite, negative or duplicated inputs, mismatched sample IDs, unexpected totals, and incomplete producer pairs cause errors. Metadata are explicitly reordered to match the analysis matrix.

Shannon diversity uses `vegan::diversity`; groups are paired by producer. The Wilcoxon test is two-sided and exact. Spearman rho uses all 720 permutations of the six whey values for a two-sided p-value based on absolute rho, including the observed arrangement. This avoids small-sample asymptotic p-values, including spuriously zero p-values for a perfect rank correlation.

Bray-Curtis distances and `ape::pcoa` use the classified profiles. Marginal `vegan::adonis2` fits producer + sample type. All 63 nonidentity within-producer swaps are supplied to vegan, which includes the observed arrangement, giving 64 arrangements for the sample-type test. A second model uses 9,999 seeded permutations within sample type for the producer test. This assumes within-type exchangeability and does not preserve producer pairs. The group p-value from this second model and producer p-value from the first are not interpreted. Independently, the matching test fixes six cheese profiles, enumerates all 720 assignments of whey profiles, and computes the fraction whose sum of six squared matched Bray-Curtis distances is no greater than observed. This supplementary test assesses a different null hypothesis. Pairwise distances are descriptive.

The restored species-level figures are implemented separately in `src/species_abundance_analysis.R` so they do not overwrite the composition, diversity, PERMANOVA or food-safety outputs. They use the original MetaPhlAn percentages for the 12 cheese and whey samples, exclude milk and `Unclassified`, and do not renormalize the remaining taxa. Selection is recalculated on those 12 samples using the original strict thresholds: >1% abundance in >10% of samples for correlations, and >0.01% in >25% for the heatmap. The heatmap keeps the original pheatmap palette, sample annotations and hierarchical clustering, with legend ticks labeled in relative abundance percent. Its plotted matrix is exported to `report/revised/tables/species_abundance_heatmap.tsv`.

For each selected species, the correlation figure compares original cheese and whey percentages across the six producer-matched pairs. Spearman rho uses average ranks for ties; two-sided exact p-values enumerate all 720 assignments of whey samples to cheese samples. Undefined correlations are reported as `NA`; p-values are adjusted across selected species using Benjamini-Hochberg. The table is `report/revised/tables/species_correlations.tsv`. These correlations are exploratory: six pairs provide little power, and relative abundances are compositional, so correlations do not establish species-level association or causation.

Screening uses exact species-name matches against the supplied CZ ID list, excludes *Saccharomyces cerevisiae*, and defines detection as an original estimate >0, without another cutoff. All 12 retained samples appear in the tile grid. Eight positive sample-species detections across six listed species were found, all in Q1-Q4; the complete original percentages are exported. These are taxonomic DNA detections, not evidence of viability, virulence, pathogenicity of a particular strain, or food-safety risk. Non-detection is not proof of absence.

## Original versus revised results

The original-profile column below is an independent recalculation on the 12 retained samples with unclassified included, using the same explicit pairing and exact permutation procedures as the revised column. It is not necessarily a reproduction of the original script's unseeded p-values. The additional producer PERMANOVA p-value was calculated for the classified profiles only.

| Statistic | Original profiles | Classified species only |
|---|---:|---:|
| Producer marginal R² | 0.830860 | 0.847501 |
| Producer PERMANOVA p, within-sample-type permutations | not calculated | 0.002 |
| Sample-type marginal R² | 0.082034 | 0.089467 |
| Within-producer sample-type permutation p | 0.09375 | 0.03125 |
| Exact producer-matching p | 0.002778 | 0.001389 |
| Shannon Wilcoxon V, p | 21, 0.03125 | 18, 0.15625 |
| Shannon Spearman rho, exact p | 0.942857, 0.016667 | 0.657143, 0.175 |
| Cheese higher Shannon | 6/6 | 5/6 |

These values agree with the supplied benchmarks to their stated precision. For classified profiles, cheese median Shannon was 0.9153 (Q1-Q3: 0.7526-0.9908) and whey median was 0.7591 (0.6587-0.8582). Individual values are in `report/revised/tables/shannon_individual.tsv`. The exact matching statistic was 0.652347; only the observed assignment among 720 was at least as close.

The exploratory spatial-median dispersion analysis gave mean distances 0.315 (cheese) and 0.409 (whey); its ordinary unpaired ANOVA F = 0.422, p = 0.531 is not a paired confirmatory test. `betadisper` warned that negative squared distances from the non-Euclidean Bray-Curtis representation were set to zero. With six pairs, neither this diagnostic nor its p-value rules out dispersion effects.

## Interpretation changes

The previous claim that cheese had higher alpha diversity is not supported by the classified-only paired test. Matched Shannon correlation is weaker than previously reported. Producer-associated composition remains prominent, and observed pairs are unusually close under the separate exact matching test; the sample-type effect is smaller but its paired PERMANOVA p-value is 0.03125. These observational, small-sample results do not establish causality. Milk unclassified reads are consistent with limited microbial profiling but do not by themselves prove low microbial load.

## Revised figures

All current PNGs are in `report/revised/figures/`; the old `report/figures/` directory was removed.

1. `composition.png`: original stacked percentages including unclassified; matched Shannon box/points and matched Shannon scatter; classified Bray-Curtis PCoA with corrected second axis; descriptive distances.
2. `all_detected_species.png`: number of samples with nonzero original species estimates, by source.
3. `pathogenic_species.png`: CZ ID-list species detections across all 12 samples, labeled Detected/Not detected and annotated with rounded original percentages.
4. `heatmap.png`: original relative-abundance percentages for the selected 12-sample species matrix, with unclassified excluded but no renormalization.
5. `correlation.png`: original relative-abundance percentages for the six producer-matched cheese/whey pairs, with Spearman coefficients in each facet.

## Software and reproducibility

Execution used R 4.5.2, vegan 2.7-2, ape 5.8-1, permute 0.9-8, ggplot2 4.0.1, dplyr 1.1.4, tidyr 1.3.1, patchwork 1.3.2, RColorBrewer 1.1-3, tidyverse 2.0.0, ggtext 0.1.2, pheatmap 1.0.13, colorspace 2.1-2, ggplotify 0.1.3 and wesanderson 0.3.7. Separate session information is recorded for the species abundance analysis. The report used rmarkdown 2.30 and knitr 1.50. Fastp and MetaPhlAn versions above are original-report claims, not independently verified executions.

From the repository root, with the listed R packages installed and `Rscript` on PATH:

```text
Rscript src/compositional_analysis.R
Rscript src/species_abundance_analysis.R
Rscript src/viz_all_detected_species.R
Rscript src/validate_revision.R
Rscript -e "rmarkdown::render('report/report.Rmd', output_file='analysis_report.html', output_dir='report/revised')"
```

Rendering also requires Pandoc; when installed with RStudio but not on PATH, set `RSTUDIO_PANDOC` to its containing directory. The scripts use seed 20251218 for jitter and the sampled producer permutations; the sample-type and matching permutations are exhaustive. Outputs are written under `report/revised/` and rerunning replaces only revised outputs.

## Validation and limitations

The downstream analysis, restored species abundance analysis and validation scripts were executed successfully. Validation independently recomputed the 64 sample-type test statistics from the Gower-centered distance matrix and model projections; checked the producer p-value, 720 matching statistics, sample alignment, totals, Shannon indices, exact pathogen matches, exact species correlations, BH adjustments, unnormalized heatmap abundances and all five figures. The restored correlation and heatmap figures were inspected against their Git-history originals; layout and styling were retained while their data and heatmap scale now represent original relative abundances. The updated R Markdown report was rendered with the available RStudio Pandoc. The dispersion warning above remains. The analysis uses only six paired producers, relative profiles, unverified upstream software-version claims and list-dependent taxonomic names; compositional effects, uncertain detection, and potentially influential observations limit inference. The non-Euclidean dispersion diagnostic and pairing should be considered when interpreting PERMANOVA. Original input files were not modified.
