# ===================================================================== #
#  01. Real-data analysis: GTEx Artery - Aorta vs Artery - Tibial (v10)
#  Sections 1-11: data, DESeq2, label permutation, DESeq2+Clipper,
#  Wilcoxon, high-confidence DEGs, semi-synthetic data generator.
#  Run from the repository folder: source("01_real_data_analysis.R")
# ===================================================================== #

# === LIBRARIES === #
suppressPackageStartupMessages({
  library(DESeq2); library(edgeR); library(Clipper); library(BiocParallel)
})
source("R/functions.R")
bp <- make_bp(); register(bp)

# === 1. LOAD AND PREPROCESS GTEx DATA === #
aorta_data  <- read.delim("data/gene_reads_artery_aorta.gct",  skip = 2, check.names = FALSE)
tibial_data <- read.delim("data/gene_reads_artery_tibial.gct", skip = 2, check.names = FALSE)

# 1.1) Ensure column consistency: same genes, same order
colnames(aorta_data)[1:2]  <- c("Gene_ID", "Description")
colnames(tibial_data)[1:2] <- c("Gene_ID", "Description")
stopifnot(identical(aorta_data$Gene_ID, tibial_data$Gene_ID),
          !anyDuplicated(aorta_data$Gene_ID))
dim(aorta_data)    # 59033 x 474
dim(tibial_data)   # 59033 x 693

# === 2. SUBSAMPLE 100 Aorta + 100 Tibial and create metadata === #
aorta_ids  <- colnames(aorta_data)[-(1:2)]
tibial_ids <- colnames(tibial_data)[-(1:2)]
set.seed(2025)
sub_aorta  <- sample(aorta_ids, 100)
sub_tibial <- sample(tibial_ids, 100)
selected_samples <- c(sub_aorta, sub_tibial)
metadata <- data.frame(Sample_ID = selected_samples,
                       Tissue = factor(rep(c("Aorta", "Tibial"), each = 100),
                                       levels = c("Aorta", "Tibial")))
rownames(metadata) <- metadata$Sample_ID

# === 3. MERGE Aorta and Tibial DATA === #
counts_all <- as.matrix(cbind(aorta_data[, sub_aorta], tibial_data[, sub_tibial]))
rownames(counts_all) <- aorta_data$Gene_ID
stopifnot(!anyNA(counts_all), all(counts_all >= 0))
storage.mode(counts_all) <- "integer"

# === 4. FILTER GENES AND EXTRACT COUNTS MATRIX === #
# filterByExpr is applied once; the same genes are used by every method and simulation.
n_nonzero_var <- sum(apply(counts_all, 1, var) > 0)
keep <- filterByExpr(DGEList(counts_all), group = metadata$Tissue, min.count = 10)
counts_matrix <- counts_all[keep, ]
stopifnot(all(rownames(metadata) == colnames(counts_matrix)))
dim(counts_matrix)   # 20833 x 200

# full tissue pools (same genes) for the n = 10 / 50 / 100 simulations
aorta_pool  <- as.matrix(aorta_data[keep, -(1:2)])
tibial_pool <- as.matrix(tibial_data[keep, -(1:2)])
rownames(aorta_pool)  <- rownames(counts_matrix)
rownames(tibial_pool) <- rownames(counts_matrix)
storage.mode(aorta_pool)  <- "integer"
storage.mode(tibial_pool) <- "integer"
rm(aorta_data, tibial_data, counts_all); invisible(gc())

save_obj(list(counts_matrix = counts_matrix, metadata = metadata), "s04_cohort")
save_obj(list(aorta_pool = aorta_pool, tibial_pool = tibial_pool), "s04_pools")
save_csv(metadata, "s02_metadata")
writeLines(rownames(counts_matrix), "results/s04_genes_kept.txt")
log_line("S4 genes: nonzero-var=", n_nonzero_var, " filterByExpr=", nrow(counts_matrix),
         " | pools aorta=", ncol(aorta_pool), " tibial=", ncol(tibial_pool))

# === 5. DESeq2 on Real Data === #
# Cook's-distance outlier handling ON (default); independent filtering OFF
# because genes were already filtered in section 4.
dds <- DESeqDataSetFromMatrix(countData = counts_matrix, colData = metadata,
                              design = ~ Tissue)
dds <- DESeq(dds, parallel = TRUE, BPPARAM = bp)
res_deseq2 <- results(dds, contrast = c("Tissue", "Tibial", "Aorta"),
                      independentFiltering = FALSE)
deg_deseq2 <- rownames(res_deseq2)[which(res_deseq2$padj < 0.05)]
length(deg_deseq2)    # DEGs at FDR 5%

save_obj(dds, "s05_dds")
save_obj(res_deseq2, "s05_res_deseq2")
save_csv(as.data.frame(res_deseq2), "s05_DESeq2_original")
writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")
log_line("S5 DESeq2 real: DEGs(q<0.05)=", length(deg_deseq2),
         " NA p-values=", sum(is.na(res_deseq2$pvalue)),
         " | converged=", sum(mcols(dds)$betaConv, na.rm = TRUE), " of ", nrow(dds))

# === 6. PERMUTATION (balanced label permutation) === #
set.seed(3000)
metadata_perm <- metadata
metadata_perm$Tissue <- balanced_permutation(metadata$Tissue)
print(table(Original = metadata$Tissue, Permuted = metadata_perm$Tissue))  # 50 in every cell

# === 7. DESeq2 on Permuted Data (full re-estimation) === #
dds_perm <- DESeqDataSetFromMatrix(countData = counts_matrix, colData = metadata_perm,
                                   design = ~ Tissue)
dds_perm <- DESeq(dds_perm, parallel = TRUE, BPPARAM = bp)
res_perm <- results(dds_perm, contrast = c("Tissue", "Tibial", "Aorta"),
                    independentFiltering = FALSE)
deg_perm_ids <- rownames(res_perm)[which(res_perm$padj < 0.05)]
stopifnot(identical(rownames(res_perm), rownames(res_deseq2)))
length(deg_perm_ids)  # false DEGs

save_obj(metadata_perm, "s06_metadata_perm")
save_obj(res_perm, "s07_res_perm")
save_csv(as.data.frame(res_perm), "s07_DESeq2_permuted")
log_line("S7 DESeq2 on balanced label permutation (seed 3000): false DEGs(q<0.05)=",
         length(deg_perm_ids), " NA p-values=", sum(is.na(res_perm$pvalue)),
         " nonconverged=", sum(!mcols(dds_perm)$betaConv, na.rm = TRUE))

# === 8. Apply Clipper as Add-on to DESeq2 using -log10(raw p) === #
common_genes <- rownames(res_deseq2)
score_exp  <- setNames(clean_score(res_deseq2$pvalue), common_genes)   # real labels
score_back <- setNames(clean_score(res_perm$pvalue),   common_genes)   # permuted labels
contrast   <- score_exp - score_back

re_clipper_orig <- Clipper(score.exp = matrix(score_exp, ncol = 1),
                           score.back = matrix(score_back, ncol = 1),
                           analysis = "enrichment", FDR = q_grid)
i05 <- which(q_grid == 0.05)
deg_clipper_orig <- common_genes[re_clipper_orig$discoveries[[i05]]]

# check: Clipper package vs our BC threshold at every q
check_pkg <- data.frame(q = q_grid,
                        package = sapply(re_clipper_orig$discoveries, length),
                        own = sapply(q_grid, function(q) sum(contrast >= bc_threshold(contrast, q))))
print(check_pkg)

save_obj(list(score_exp = score_exp, score_back = score_back, contrast = contrast,
              re_clipper_orig = re_clipper_orig, q_grid = q_grid), "s08_clipper_real")
save_csv(data.frame(gene = common_genes, score_exp, score_back, contrast,
                    is_DEG_q05 = common_genes %in% deg_clipper_orig, row.names = NULL),
         "s08_Clipper_original")
save_csv(check_pkg, "s08_check_package_vs_own")
log_line("S8 DESeq2+Clipper real: DEGs(q=0.05)=", length(deg_clipper_orig),
         " | package==own at all q: ", all(check_pkg$package == check_pkg$own))

# === 8b. Clipper on PERMUTED data === #
# experimental = permuted run of section 7 (seed 3000); background = a second
# independent balanced permutation (seed 3001). Every call is false.
set.seed(3001)
metadata_perm2 <- metadata
metadata_perm2$Tissue <- balanced_permutation(metadata$Tissue)
dds_perm2 <- DESeqDataSetFromMatrix(counts_matrix, metadata_perm2, design = ~ Tissue)
dds_perm2 <- DESeq(dds_perm2, parallel = TRUE, BPPARAM = bp)
res_perm2 <- results(dds_perm2, contrast = c("Tissue", "Tibial", "Aorta"),
                     independentFiltering = FALSE)
re_clipper_perm <- Clipper(score.exp = matrix(clean_score(res_perm$pvalue), ncol = 1),
                           score.back = matrix(clean_score(res_perm2$pvalue), ncol = 1),
                           analysis = "enrichment", FDR = q_grid)
deg_clipper_perm <- common_genes[re_clipper_perm$discoveries[[i05]]]
perm_calls <- data.frame(q = q_grid, clipper_false = sapply(re_clipper_perm$discoveries, length))
print(perm_calls)

save_obj(list(metadata_perm2 = metadata_perm2, res_perm2 = res_perm2,
              re_clipper_perm = re_clipper_perm), "s08b_clipper_perm")
save_csv(perm_calls, "s08b_Clipper_permuted_calls")
log_line("S8b Clipper on permuted data (exp=perm seed 3000, back=perm seed 3001): false DEGs(q=0.05)=",
         length(deg_clipper_perm))

# === 9. Wilcoxon Rank-sum Test (Li et al. 2022 tutorial) === #
# --- on real data --- #
dge        <- DGEList(counts = counts_matrix, group = metadata$Tissue)
dge        <- calcNormFactors(dge, method = "TMM")
count_norm <- cpm(dge)
pvalues    <- wilcox_genes(count_norm, metadata$Tissue)
fdr        <- p.adjust(pvalues, method = "BH")
levs       <- levels(metadata$Tissue)
foldChanges <- log2(rowMeans(count_norm[, metadata$Tissue == levs[2]]) /
                      rowMeans(count_norm[, metadata$Tissue == levs[1]]))
outRst <- data.frame(log2foldChange = foldChanges, pValues = pvalues, FDR = fdr,
                     row.names = rownames(count_norm))
deg_wilcoxon <- rownames(outRst)[which(outRst$FDR < 0.05)]
stopifnot(identical(rownames(outRst), common_genes))

# --- on permuted data: same balanced label permutation as DESeq2 (seed 3000) --- #
pvalues_null <- wilcox_genes(count_norm, metadata_perm$Tissue)
outRst_null  <- data.frame(pValues = pvalues_null, FDR = p.adjust(pvalues_null, method = "BH"),
                           row.names = rownames(count_norm))
deg_wilcoxon_null <- rownames(outRst_null)[which(outRst_null$FDR < 0.05)]

cat("Real data DEGs (q=0.05)  | DESeq2:", length(deg_deseq2), "| DESeq2+Clipper:",
    length(deg_clipper_orig), "| Wilcoxon:", length(deg_wilcoxon), "\n")
cat("Permuted data false DEGs | DESeq2:", length(deg_perm_ids), "| DESeq2+Clipper:",
    length(deg_clipper_perm), "| Wilcoxon:", length(deg_wilcoxon_null), "\n")

save_obj(list(outRst = outRst, outRst_null = outRst_null), "s09_wilcoxon")
save_csv(outRst, "s09_Wilcoxon_original")
save_csv(outRst_null, "s09_Wilcoxon_permuted")
log_line("S9 Wilcoxon real: DEGs(q=0.05)=", length(deg_wilcoxon),
         " | permuted (seed 3000 labels): false DEGs=", length(deg_wilcoxon_null))

# === 10. True DEGs (Li et al. 2022 definition, Clipper excluded) === #
thr_truth <- 1e-6   # FDR 0.0001%
deg_deseq2_strict   <- rownames(res_deseq2)[which(res_deseq2$padj < thr_truth)]
deg_wilcoxon_strict <- rownames(outRst)[which(outRst$FDR < thr_truth)]
true_degs  <- intersect(deg_deseq2_strict, deg_wilcoxon_strict)
trueDE_idx <- which(rownames(counts_matrix) %in% true_degs)
stopifnot(length(trueDE_idx) == length(true_degs))
cat("DESeq2:", length(deg_deseq2_strict), "| Wilcoxon:", length(deg_wilcoxon_strict),
    "| true_degs (both):", length(true_degs), "\n")

save_obj(list(true_degs = true_degs, trueDE_idx = trueDE_idx, thr_truth = thr_truth), "s10_true_degs")
write.csv(data.frame(Gene = true_degs), "results/s10_True_DEGs.csv", row.names = FALSE)
log_line("S10 true_degs (DESeq2 & Wilcoxon, FDR 1e-6) = ", length(true_degs),
         " | 30% per replicate = ", round(0.3 * length(true_degs)))

# === 11. Synthetic Data Generation: check on one replicate === #
# generate_synthetic() is defined in R/functions.R. This check confirms that
# true DEGs keep a tissue difference and non-DEGs lose it.
set.seed(1000)
test_syn <- generate_synthetic(aorta_pool, tibial_pool, trueDE_idx, n_per_group = 10)
lc <- cpm(calcNormFactors(DGEList(test_syn$counts)), log = TRUE)
d  <- abs(rowMeans(lc[, test_syn$labels$Group == "B"]) - rowMeans(lc[, test_syn$labels$Group == "A"]))
is_true <- rownames(lc) %in% test_syn$true_genes$Gene
log_line("S11 generate_synthetic test (n=10/group, seed 1000): ", nrow(test_syn$true_genes),
         " true DEGs; median |log2 diff| true=", round(median(d[is_true]), 2),
         " non-DEG=", round(median(d[!is_true]), 2))
