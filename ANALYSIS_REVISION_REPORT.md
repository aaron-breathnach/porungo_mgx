# Downstream analysis revision

## Audit findings

- The 18 profile columns map uniquely to the 18 metadata records. L1-L6, Q1-Q6 and S1-S6 correspond respectively to milk, cheese and whey; each numbered sample maps to producer P1-P6. The original beta-diversity calculation happened to have the same ordering in the current files, but did not explicitly align matrix and metadata; the paired Wilcoxon test likewise depended on row order.
- The original ecological matrix included the unclassified fraction as a species. Species selection for correlations and the heatmap used all 18 samples for prevalence, although only 12 were compared. The original CLR calls did not document zero handling and included milk and unclassified values. The previous report's heatmap description also misstated the actual selection threshold.
- Original PERMANOVA used unrestricted permutations without a seed despite matched sampling. Its producer p-value is not comparable to the separate exact matching test below. The PCoA second axis was mislabeled PCoA1. The original pairwise distance plot is descriptive; distances share samples.
- The original pathogen tile code discarded zero rows before constructing the grid, omitting samples without positive detections. Its script also had a machine-specific working directory and called an undefined `get_pal()`. Species-level plots displayed linear fits despite reporting Spearman correlations.
- The original report identifies fastp 1.0.1 and MetaPhlAn 4.2.2; these version claims cannot be independently confirmed from the merged table. Its database header identifies `mpa_vJan25_CHOCOPhlAnSGB_202503`, also referenced in the MetaPhlAn configuration. The configured HUMAnN command references a different database, `mpa_vJun23_CHOCOPhlAnSGB_202403`; it was not used for this downstream analysis. The profile-generation command does not explicitly pin a MetaPhlAn index with `-x`; confirm the actual upstream logs and parameters before submission. No reads were reprocessed.

## Revisions and rationale

The original species-level profiles and unclassified proportions are retained for composition and screening. Ecological analyses instead use only Q/S samples, discard unclassified and globally zero species, and close each remaining sample to 100%. The input contains 43 species rows; 41 occur in the retained samples. Original species plus unclassified totals are within 0.01 percentage points of 100 for all samples; milk unclassified values range from 99.04342% to 100%. Missing, nonfinite, negative or duplicated inputs, mismatched sample IDs, unexpected totals, and incomplete producer pairs cause errors. Metadata are explicitly reordered to match the analysis matrix.

Shannon diversity uses `vegan::diversity`; groups are paired by producer. The Wilcoxon test is two-sided and exact. Spearman rho uses all 720 permutations of the six whey values for a two-sided p-value based on absolute rho, including the observed arrangement. This avoids small-sample asymptotic p-values, including spuriously zero p-values for a perfect rank correlation.

Bray-Curtis distances and `ape::pcoa` use the classified profiles. Marginal `vegan::adonis2` fits producer + sample type. All 63 nonidentity within-producer swaps are supplied to vegan, which includes the observed arrangement, giving 64 arrangements. Only the sample-type p-value is interpreted. Independently, the matching test fixes six cheese profiles, enumerates all 720 assignments of whey profiles, and computes the fraction whose sum of six squared matched Bray-Curtis distances is no greater than observed. This is a separate test of observed matching, not a producer PERMANOVA p-value. Pairwise distances are descriptive.

For CLR, each zero in the full 41-species classified matrix is replaced by **0.01 percentage points**; the natural log of each entry is centered by its sample's mean log across all 41 species. Explicit reclosure before CLR is mathematically unnecessary because CLR is invariant to common scaling. This simple small-value substitution enables logs without adding a constant to nonzero entries, but is not an empirically measured detection limit; the smallest positive classified abundance is approximately 0.00406%, below the chosen replacement. Of 492 classified entries, 392 are zero. Replacement can therefore strongly affect the geometric mean and results. Sensitivity analyses use 0.001 and 0.1 percentage points. Dominance requires >1% in >10% of the 12 samples (at least two); heatmap inclusion requires >0.01% in >25% (at least four). Thresholds use renormalized classified abundances. Heatmap CLR is computed on all classified species before selection; Euclidean distance and complete linkage are used for both axes.

Screening uses exact species-name matches against the supplied CZ ID list, excludes *Saccharomyces cerevisiae*, and defines detection as an original estimate >0, without another cutoff. All 12 retained samples appear in the tile grid. Eight positive sample-species detections across six listed species were found, all in Q1-Q4; the complete original percentages are exported. These are taxonomic DNA detections, not evidence of viability, virulence, pathogenicity of a particular strain, or food-safety risk. Non-detection is not proof of absence.

## Original versus revised results

The original-profile column below is an independent recalculation on the 12 retained samples with unclassified included, using the same explicit pairing and exact permutation procedures as the revised column. It is not necessarily a reproduction of the original script's unseeded p-values.

| Statistic | Original profiles | Classified species only |
|---|---:|---:|
| Producer marginal R² | 0.830860 | 0.847501 |
| Sample-type marginal R² | 0.082034 | 0.089467 |
| Within-producer sample-type permutation p | 0.09375 | 0.03125 |
| Exact producer-matching p | 0.002778 | 0.001389 |
| Shannon Wilcoxon V, p | 21, 0.03125 | 18, 0.15625 |
| Shannon Spearman rho, exact p | 0.942857, 0.016667 | 0.657143, 0.175 |
| Cheese higher Shannon | 6/6 | 5/6 |

These values agree with the supplied benchmarks to their stated precision. For classified profiles, cheese median Shannon was 0.9153 (Q1-Q3: 0.7526-0.9908) and whey median was 0.7591 (0.6587-0.8582). Individual values are in `report/revised/tables/shannon_individual.tsv`. The exact matching statistic was 0.652347; only the observed assignment among 720 was at least as close.

At the primary replacement, exploratory dominant-species rho values were 0.657 (*Streptococcus thermophilus*), 0.886 (*Lactobacillus delbrueckii*), 0.886 (*Streptococcus infantarius*), 0.657 (*Lactococcus lactis*), and 0.771 (*Lactobacillus helveticus*). Nominal exact p-values and all three replacement settings are exported. For example, *S. infantarius* rho changes from 0.486 to 0.886 across the assessed replacements. These unadjusted, multiple exploratory comparisons with six pairs do not support definitive species-level claims.

The exploratory spatial-median dispersion analysis gave mean distances 0.315 (cheese) and 0.409 (whey); its ordinary unpaired ANOVA F = 0.422, p = 0.531 is not a paired confirmatory test. `betadisper` warned that negative squared distances from the non-Euclidean Bray-Curtis representation were set to zero. With six pairs, neither this diagnostic nor its p-value rules out dispersion effects.

## Interpretation changes

The previous claim that cheese had higher alpha diversity is not supported by the classified-only paired test. Matched Shannon correlation is weaker than previously reported. Producer-associated composition remains prominent, and observed pairs are unusually close under the separate exact matching test; the sample-type effect is smaller but its paired PERMANOVA p-value is 0.03125. These observational, small-sample results do not establish causality. Species correlations are exploratory and replacement-sensitive. Milk unclassified reads are consistent with limited microbial profiling but do not by themselves prove low microbial load.

## Revised figures

All revised PNGs are in `report/revised/figures/`; original figures in `report/figures/` remain unchanged.

1. `composition.png`: original stacked percentages including unclassified; matched Shannon box/points and matched Shannon scatter; classified Bray-Curtis PCoA with corrected second axis; descriptive distances.
2. `heatmap.png`: filtered species CLR heatmap, complete-linkage Euclidean clustering and producer/source annotations.
3. `correlation.png`: dominant-species matched CLR scatterplots and Spearman rho, without regression lines or bands.
4. `all_detected_species.png`: number of samples with nonzero original species estimates, by source.
5. `pathogenic_species.png`: CZ ID-list species detections across all 12 samples, labeled Detected/Not detected.

## Manuscript-ready methods

Existing MetaPhlAn species-level abundance profiles were analyzed in R 4.5.2. The merged table identified the `mpa_vJan25_CHOCOPhlAnSGB_202503` database. Six milk metagenomes with at least 99% unclassified reads were excluded from comparative analyses. The remaining six cheese and six fermented-whey samples were matched by producer. Species-level rows were retained, strain-level rows removed, and sample identifiers aligned explicitly to metadata. For ecology, unclassified reads and species absent from all retained samples were excluded, and species abundances were normalized to 100% within each sample. Original unnormalized-to-classified MetaPhlAn percentages, including the unclassified fraction, were used for composition plots and taxonomic screening.

Shannon diversity was calculated using vegan 2.7-2 and compared between producer-matched sample types using an exact two-sided Wilcoxon signed-rank test. Spearman correlations of matched Shannon indices were assessed by exhaustive two-sided permutation of the six whey values. Bray-Curtis dissimilarities were calculated from normalized classified species profiles, and principal coordinates were obtained using ape 5.8-1. Marginal PERMANOVA used the additive model `distance ~ producer + group`; sample-type significance was evaluated with all 64 possible within-producer arrangements. The producer p-value from this restricted model was not interpreted. Producer matching was assessed separately by fixing cheese samples, enumerating all 720 assignments of whey samples, and calculating the proportion with a sum of squared matched Bray-Curtis dissimilarities no larger than observed. Multivariate dispersion around group spatial medians was examined descriptively.

For centered log-ratio analysis, zeros in the classified species profiles were replaced by 0.01 percentage points, followed by natural-log transformation and subtraction of the sample mean log across all retained species; alternative replacements of 0.001 and 0.1 percentage points assessed sensitivity. Species above 1% in more than 10% of retained samples were evaluated by producer-matched Spearman correlations with nominal two-sided exact permutation p-values. The heatmap included species above 0.01% in more than 25% of retained samples and used Euclidean distances with complete-linkage clustering. Species names were screened against the supplied CZ ID 2024 pathogen list, excluding *Saccharomyces cerevisiae*. A nonzero original MetaPhlAn species estimate was counted as a taxonomic DNA detection; no viability or virulence inference was made.

## Software and reproducibility

Execution used R 4.5.2, vegan 2.7-2, ape 5.8-1, permute 0.9-8, ggplot2 4.0.1, dplyr 1.1.4, tidyr 1.3.1, patchwork 1.3.2, pheatmap 1.0.13, colorspace 2.1-2, and RColorBrewer 1.1-3. Full `sessionInfo()` outputs are in `report/revised/`. The report used rmarkdown 2.30 and knitr 1.50. Fastp and MetaPhlAn versions above are original-report claims, not independently verified executions.

From the repository root, with the listed R packages installed and `Rscript` on PATH:

```text
Rscript src/compositional_analysis.R
Rscript src/viz_all_detected_species.R
Rscript src/validate_revision.R
Rscript -e "rmarkdown::render('report/report.Rmd', output_file='analysis_report.html', output_dir='report/revised')"
```

Rendering also requires Pandoc; when installed with RStudio but not on PATH, set `RSTUDIO_PANDOC` to its containing directory. The scripts use seed 20251218 for jitter; inferential permutations are exhaustive. Outputs are written under `report/revised/` and rerunning replaces only revised outputs.

## Validation and limitations

Both analysis scripts and the validation script were executed successfully. Validation independently recomputed the 64 sample-type test statistics from the Gower-centered distance matrix and model projections, checked the 720 matching statistics, sample alignment, totals, Shannon indices, CLR centering, exact pathogen matches and all five image files. Figures were visually inspected, and the updated R Markdown report was rendered with the available RStudio Pandoc. The dispersion warning above remains. The analysis uses only six paired producers, relative profiles, unverified upstream software-version claims and list-dependent taxonomic names; compositional and zero-replacement effects, uncertain detection, unadjusted exploratory correlations, and potentially influential observations limit inference. The non-Euclidean dispersion diagnostic and pairing should be considered when interpreting PERMANOVA. Original input files and figures were not modified.
