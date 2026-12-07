# DESeq2 + Clipper: FDR control for differential expression in population-scale RNA-seq

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24938808.svg)](https://doi.org/10.5281/zenodo.24938808)

Code and results for the MS project **"Enhancing Statistical Rigor in Differential Expression Analysis in RNA-seq Data Studies"** (Sudipta Barua, Oregon State University, 2025; advisor Dr. Xinzhou Ge).

DESeq2 is run twice on the same samples, once with the true condition labels and once after a balanced permutation of the labels. The negative log10 raw p-values from the two runs are used as Clipper's experimental and background measurements (Ge et al., 2021), and Clipper's Barber–Candès threshold replaces the Benjamini–Hochberg step. The pipeline is compared with DESeq2 alone and with the Wilcoxon rank-sum test on GTEx artery data (aorta vs. tibial), following the evaluation design of Li et al. (2022): a label-permutation check on real data, semi-synthetic data with known DEGs, and pure-null data, at 10, 50 and 100 samples per group with 20 replicates each.

## Repository structure

| File | Contents |
|---|---|
| `R/functions.R` | Settings and all functions (balanced permutation, Clipper scores, BC threshold, Wilcoxon test, semi-synthetic generator, one simulation replicate, metrics) |
| `01_real_data_analysis.R` | Sections 1–11: load GTEx data, sample 100 + 100, filter genes, DESeq2, label permutation, DESeq2+Clipper, Wilcoxon, high-confidence DEGs |
| `02_simulations.R` | Sections 12–16: semi-synthetic and pure-null simulations, combined into result tables |
| `03_figures_tables.R` | Section 17: Figures 1–3 and Tables 1–3, S1, S2 |
| `results/` | All result tables (CSV), `log.txt` (run log with every key number) and `sessionInfo.txt` |
| `figures/` | All figures (PDF and PNG) |

## Data

GTEx Analysis release **v10** gene read counts (dbGaP accession phs000424.v10.p1), downloaded from the GTEx Portal (https://gtexportal.org/home/downloads/adult-gtex/bulk_tissue_expression):

- Artery – Aorta (472 samples)
- Artery – Tibial (691 samples)

Save the two files in `data/` as `gene_reads_artery_aorta.gct` and `gene_reads_artery_tibial.gct`. The raw data are not included in this repository.

## Requirements

R 4.5.0 with DESeq2 1.48.0, edgeR 4.6.1, BiocParallel 1.42.0, Clipper 0.0.0.9000, ggplot2 3.5.2 and scales 1.4.0 (full list in `results/sessionInfo.txt`).

```r
install.packages(c("BiocManager", "remotes", "ggplot2", "scales"))
BiocManager::install(c("DESeq2", "edgeR", "BiocParallel"))
remotes::install_github("JSB-UCLA/Clipper")
```

## How to run

Set the working directory to this repository folder, then run the three scripts in order:

```r
source("01_real_data_analysis.R")   # about 40 minutes
source("02_simulations.R")          # about 4.7 hours with 6 workers
source("03_figures_tables.R")       # about 1 minute
```

Script 02 saves each replicate to `rds/sim/` as soon as it finishes; if it is stopped, running it again continues from the next unfinished replicate. All random seeds are fixed (sample selection 2025; label permutations 3000 and 3001; replicate seeds 10000 + 100n + rep for semi-synthetic data and 20000 + 100n + rep for pure-null data), so the numbers in the paper are reproduced exactly.

## Output files

**Real data (`results/`, scripts section in brackets)**

| File | Contents |
|---|---|
| `s02_metadata.csv` | The 100 aorta and 100 tibial samples used (§2) |
| `s04_genes_kept.txt` | The 20,833 genes kept by `filterByExpr` (§4) |
| `s05_DESeq2_original.csv` | DESeq2 results with the true tissue labels (§5) |
| `s07_DESeq2_permuted.csv` | DESeq2 results after the balanced label permutation (§7) |
| `s08_Clipper_original.csv` | Clipper measurements, contrast scores and calls (§8) |
| `s08_check_package_vs_own.csv` | Number of calls from the Clipper package and from `bc_threshold()` at each target FDR (§8) |
| `s08b_Clipper_permuted_calls.csv` | DESeq2+Clipper false calls on permuted data (§8b) |
| `s09_Wilcoxon_original.csv`, `s09_Wilcoxon_permuted.csv` | Wilcoxon results on real and permuted labels (§9) |
| `s10_True_DEGs.csv` | The 6,889 high-confidence DEGs (§10) |

**Simulations (`results/`)**

| File | Contents |
|---|---|
| `sim_metrics_by_q.csv` | Calls, true and false positives, FDP and power for every method, replicate and target FDR |
| `sim_null_calls_by_q.csv` | False calls on pure-null data |
| `sim_null_pvalue_hist.csv` | Null p-value histograms |
| `sim_auc.csv`, `sim_roc.csv` | AUC and ROC curves for every replicate |
| `sim_design.csv` | Seeds, sample IDs and run time of every replicate |

**Paper tables and figures**

| File | In the paper |
|---|---|
| `results/Table1_synthetic_summary.csv` | Table 1 |
| `results/Table2_pure_null_summary.csv` | Table 2 |
| `results/Table3_AUC_summary.csv` | Table 3 |
| `results/TableS1_score_comparison.csv` | Table 4 (Clipper input statistics) |
| `results/TableS2_all_targets.csv`, `results/Figure2_curves.csv` | True FDR and power at every target FDR (Figure 2) |
| `figures/Figure1A_*`, `figures/Figure1B_*` | Figure 1 |
| `figures/Figure2_*` | Figure 2 |
| `figures/Figure3A_*` to `figures/Figure3F_*` | Figure 3 |

`results/log.txt` records every key number in the order it was produced. Four replicates (n = 10 rep 9; n = 100 reps 3, 5 and 6) hit a parallel-worker connection error and were rerun automatically with the same seeds.

## Main results (target FDR 5%, mean over 20 replicates)

| n per group | Method | Power | True FDR | Pure-null datasets with false calls |
|---|---|---|---|---|
| 10 | DESeq2 | 0.286 | 0.180 | 65% |
| 10 | DESeq2+Clipper | 0.164 | 0.051 | 0% |
| 10 | Wilcoxon | 0.143 | 0.042 | 0% |
| 50 | DESeq2 | 0.849 | 0.149 | 85% |
| 50 | DESeq2+Clipper | 0.751 | 0.050 | 0% |
| 50 | Wilcoxon | 0.863 | 0.042 | 0% |
| 100 | DESeq2 | 0.960 | 0.149 | 95% |
| 100 | DESeq2+Clipper | 0.919 | 0.051 | 5% |
| 100 | Wilcoxon | 0.977 | 0.045 | 0% |

## How to cite

Barua, S. (2026). Code and results for: Enhancing Statistical Rigor in Differential Expression Analysis in RNA-seq Data Studies (v1.0.0). Zenodo. https://doi.org/10.5281/zenodo.24938808

## Authorship and use of AI tools

All code was written by the author, Sudipta Barua, in 2025 with careful advising from Dr. Xinzhou Ge, following the research papers and code repositories referenced below (Ge et al., 2021; Li et al., 2022).

Claude (Anthropic) was used in 2026 to help debug and revise the code, add it to this repository, and format the code files and documentation.

## References

- Ge X, et al. Clipper: p-value-free FDR control on high-throughput data from two conditions. *Genome Biology* 22, 288 (2021). Clipper R package: https://github.com/JSB-UCLA/Clipper
- Li Y, et al. Exaggerated false positives by popular differential expression methods when analyzing human population samples. *Genome Biology* 23, 79 (2022). Wilcoxon tutorial: https://rpubs.com/LiYumei/806213
- Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15, 550 (2014).
- GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. *Science* 369, 1318–1330 (2020).
