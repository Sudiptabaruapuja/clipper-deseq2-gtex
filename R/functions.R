# ===================================================================== #
#  DESeq2 + Clipper on GTEx Aorta vs Tibial
#  Shared settings and functions, sourced by scripts 01, 02 and 03
# ===================================================================== #

# === SETTINGS === #
q_grid   <- c(0.001, 0.005, 0.01, 0.025, 0.05, 0.10, 0.15, 0.20, 0.25)  # target FDRs
sizes    <- c(10, 50, 100)                                               # samples per group
n_reps   <- 20                                                           # replicates per size
fpr_grid <- seq(0, 1, by = 0.01)                                         # ROC grid
n_workers <- 6

# === OUTPUT FOLDERS AND SAVE HELPERS === #
for (d in c("rds", "rds/sim", "results", "figures")) dir.create(d, showWarnings = FALSE)

save_obj <- function(x, name) saveRDS(x, file.path("rds", paste0(name, ".rds")))
save_csv <- function(x, name) write.csv(x, file.path("results", paste0(name, ".csv")))
log_line <- function(...) {
  msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M"), " | ", paste0(...))
  cat(msg, "\n"); cat(msg, "\n", file = "results/log.txt", append = TRUE)
}

# === PARALLEL WORKERS FOR DESeq2 === #
make_bp <- function() {
  if (.Platform$OS.type == "windows") SnowParam(workers = n_workers)
  else MulticoreParam(workers = n_workers)
}

# === §6. Balanced label permutation === #
# Each pseudo-group receives half of the samples of each true group,
# so no true group difference remains.
balanced_permutation <- function(group) {
  lev <- levels(group); n1 <- sum(group == lev[1])
  i1 <- which(group == lev[1]); i2 <- which(group == lev[2])
  take1 <- floor(n1 / 2)
  pick <- c(i1[sample.int(length(i1), take1)], i2[sample.int(length(i2), n1 - take1)])
  out <- rep(lev[2], length(group)); out[pick] <- lev[1]
  factor(out, levels = lev)
}

# === §8. Clipper measurements and BC threshold === #
# Measurement = -log10(raw DESeq2 p-value); NA -> 0; Inf capped above the largest finite value.
clean_score <- function(p) {
  s <- -log10(p)
  s[is.na(s)] <- 0
  if (any(is.infinite(s))) s[is.infinite(s)] <- max(s[is.finite(s)]) + 1
  s
}
# Barber-Candes threshold (Ge et al. 2021, Definition 1, with the +1).
bc_threshold <- function(C, q) {
  pos <- sort(C[C > 0]); neg <- sort(-C[C < 0])
  cand <- sort(unique(c(pos, neg)))
  n_pos <- length(pos) - findInterval(cand, pos, left.open = TRUE)
  n_neg <- length(neg) - findInterval(cand, neg, left.open = TRUE)
  ok <- (1 + n_neg) / pmax(n_pos, 1) <= q
  if (any(ok)) cand[which(ok)[1]] else Inf
}

# === §9. Wilcoxon rank-sum test per gene (Li et al. 2022 tutorial) === #
wilcox_genes <- function(cpm_mat, cond) {
  g1 <- cond == levels(cond)[1]
  apply(cpm_mat, 1, function(x) wilcox.test(x[!g1], x[g1])$p.value)
}

# === §11. Semi-synthetic data (Li et al. 2022 design) === #
generate_synthetic <- function(aorta_pool, tibial_pool, trueDE_idx,
                               n_per_group, prop_deg = 0.3) {
  # a) draw n samples PER GROUP from each tissue (A = Aorta, B = Tibial)
  ia <- sample(ncol(aorta_pool),  n_per_group)
  it <- sample(ncol(tibial_pool), n_per_group)
  sub_cts <- cbind(aorta_pool[, ia, drop = FALSE], tibial_pool[, it, drop = FALSE])
  group   <- factor(rep(c("A", "B"), each = n_per_group), levels = c("A", "B"))
  labels  <- data.frame(Sample = colnames(sub_cts), Group = group,
                        Tissue = rep(c("Aorta", "Tibial"), each = n_per_group))
  # b) true DEGs: a random 30% of the high-confidence DEGs keep their REAL counts
  sel_td <- sample(trueDE_idx, round(length(trueDE_idx) * prop_deg))
  # c) every other gene: counts shuffled across the 2n samples -> no group difference
  non_td <- setdiff(seq_len(nrow(sub_cts)), sel_td)
  sub_cts[non_td, ] <- t(apply(sub_cts[non_td, , drop = FALSE], 1, sample))
  list(counts = sub_cts, labels = labels,
       true_genes = data.frame(Gene = rownames(sub_cts)[sel_td], stringsAsFactors = FALSE))
}

# === §12-15. Methods applied to one dataset === #
run_deseq2_res <- function(cnt, grp) {
  cd  <- data.frame(Group = grp, row.names = colnames(cnt))
  dds <- DESeqDataSetFromMatrix(cnt, cd, design = ~ Group)
  dds <- suppressMessages(DESeq(dds, quiet = TRUE, parallel = TRUE, BPPARAM = bp))
  res <- results(dds, contrast = c("Group", levels(grp)[2], levels(grp)[1]),
                 independentFiltering = FALSE)
  data.frame(log2FC = res$log2FoldChange, stat = res$stat, pvalue = res$pvalue,
             padj = res$padj, row.names = rownames(res))
}
run_wilcox_res <- function(cnt, grp) {
  cn <- cpm(calcNormFactors(DGEList(cnt), method = "TMM"))
  p  <- wilcox_genes(cn, grp)
  data.frame(pvalue = p, padj = p.adjust(p, "BH"), row.names = rownames(cnt))
}
abs0 <- function(x) { x <- abs(x); x[is.na(x)] <- 0; x }

# Clipper contrast scores from four DESeq2 statistics (raw p is the main method)
clipper_scores <- function(obs, bg) list(
  "DESeq2+Clipper" = clean_score(obs$pvalue) - clean_score(bg$pvalue),
  "Clipper_padj"   = clean_score(obs$padj)   - clean_score(bg$padj),
  "Clipper_lfc"    = abs0(obs$log2FC)        - abs0(bg$log2FC),
  "Clipper_z"      = abs0(obs$stat)          - abs0(bg$stat))

# Genes called by every method at every target FDR
calls_by_q <- function(obs, bg, wil) {
  cs <- clipper_scores(obs, bg)
  out <- list(DESeq2   = lapply(q_grid, function(q) which(obs$padj <= q)),
              Wilcoxon = lapply(q_grid, function(q) which(wil$padj <= q)))
  for (m in names(cs)) out[[m]] <- lapply(q_grid, function(q) which(cs[[m]] >= bc_threshold(cs[[m]], q)))
  out
}

# AUC (Mann-Whitney form) and ROC curve on a fixed FPR grid
auc_mw <- function(score, lab) {
  r <- rank(score); n1 <- sum(lab); n0 <- sum(!lab)
  (sum(r[lab]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
roc_on_grid <- function(score, lab) {
  o <- order(score, decreasing = TRUE); s <- score[o]; l <- lab[o]
  last <- c(s[-1] != s[-length(s)], TRUE)
  tpr <- c(0, cumsum(l)[last] / sum(l)); fpr <- c(0, cumsum(!l)[last] / sum(!l))
  vapply(fpr_grid, function(f) max(tpr[fpr <= f + 1e-12]), numeric(1))
}

# === §12-15. One replicate: semi-synthetic + pure null, saved as one checkpoint === #
one_rep <- function(n, rep) {
  f <- sprintf("rds/sim/n%03d_rep%02d.rds", n, rep)
  if (file.exists(f)) return(invisible(NULL))          # resume: skip finished replicates
  t0 <- Sys.time()
  keep_cols <- function(res) res[, c("log2FC", "stat", "pvalue", "padj")]

  ## semi-synthetic data
  seed_semi <- 10000 + 100 * n + rep; set.seed(seed_semi)
  syn <- generate_synthetic(aorta_pool, tibial_pool, trueDE_idx, n_per_group = n, prop_deg = 0.3)
  grp <- syn$labels$Group; grp_bg <- balanced_permutation(grp)
  obs <- run_deseq2_res(syn$counts, grp)       # experimental: true labels
  bg  <- run_deseq2_res(syn$counts, grp_bg)    # background: balanced permutation
  wil <- run_wilcox_res(syn$counts, grp)
  lab <- rownames(obs) %in% syn$true_genes$Gene
  calls <- calls_by_q(obs, bg, wil)
  semi <- do.call(rbind, lapply(names(calls), function(m) {
    R  <- sapply(calls[[m]], length); TP <- sapply(calls[[m]], function(i) sum(lab[i]))
    data.frame(n = n, rep = rep, method = m, q = q_grid, R = R, TP = TP, FP = R - TP,
               FDP = ifelse(R > 0, (R - TP) / R, 0), power = TP / sum(lab))
  }))
  rank_sc <- list(DESeq2 = clean_score(obs$pvalue),
                  "DESeq2+Clipper" = clipper_scores(obs, bg)[["DESeq2+Clipper"]],
                  Wilcoxon = clean_score(wil$pvalue))
  auc <- data.frame(n = n, rep = rep, method = names(rank_sc), AUC = sapply(rank_sc, auc_mw, lab = lab))
  roc <- do.call(rbind, lapply(names(rank_sc), function(m)
    data.frame(n = n, rep = rep, method = m, FPR = fpr_grid, TPR = roc_on_grid(rank_sc[[m]], lab))))

  ## pure null: 2n aorta samples split at random
  seed_null <- 20000 + 100 * n + rep; set.seed(seed_null)
  cnt0 <- aorta_pool[, sample(ncol(aorta_pool), 2 * n)]
  grp0 <- factor(sample(rep(c("A", "B"), each = n)), levels = c("A", "B")); grp0_bg <- balanced_permutation(grp0)
  obs0 <- run_deseq2_res(cnt0, grp0)
  bg0  <- run_deseq2_res(cnt0, grp0_bg)
  wil0 <- run_wilcox_res(cnt0, grp0)
  calls0 <- calls_by_q(obs0, bg0, wil0)
  null <- do.call(rbind, lapply(names(calls0), function(m)
    data.frame(n = n, rep = rep, method = m, q = q_grid, false_calls = sapply(calls0[[m]], length))))
  brk <- seq(0, 1, by = 0.02)
  phist <- data.frame(n = n, rep = rep, bin = brk[-1],
                      DESeq2   = as.vector(table(cut(obs0$pvalue, brk, include.lowest = TRUE))),
                      Wilcoxon = as.vector(table(cut(wil0$pvalue, brk, include.lowest = TRUE))))

  ## save one checkpoint file per replicate
  mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  design <- data.frame(n = n, rep = rep, seed_semi = seed_semi, seed_null = seed_null,
                       n_true = sum(lab), minutes = round(mins, 2),
                       samples = paste(syn$labels$Sample, collapse = ";"),
                       null_samples = paste(colnames(cnt0), collapse = ";"))
  saveRDS(list(semi = semi, auc = auc, roc = roc, null = null, phist = phist, design = design,
               genes = list(true_genes = syn$true_genes$Gene,
                            labels = data.frame(syn$labels, Background_Group = grp_bg),
                            deseq2 = keep_cols(obs), background = keep_cols(bg), wilcoxon = wil,
                            null_labels = data.frame(Sample = colnames(cnt0), Group = grp0, Background_Group = grp0_bg),
                            null_deseq2 = keep_cols(obs0), null_background = keep_cols(bg0), null_wilcoxon = wil0)),
          f, compress = "xz")
  g <- function(tab, m, col) tab[[col]][tab$method == m & tab$q == 0.05]
  log_line(sprintf("S12-15 n=%d rep=%02d %.1f min | FDP/pow q=.05: DESeq2 %.3f/%.3f, Clipper %.3f/%.3f, Wilcoxon %.3f/%.3f | null calls: DESeq2 %d, Clipper %d, Wilcoxon %d",
                   n, rep, mins, g(semi, "DESeq2", "FDP"), g(semi, "DESeq2", "power"),
                   g(semi, "DESeq2+Clipper", "FDP"), g(semi, "DESeq2+Clipper", "power"),
                   g(semi, "Wilcoxon", "FDP"), g(semi, "Wilcoxon", "power"),
                   g(null, "DESeq2", "false_calls"), g(null, "DESeq2+Clipper", "false_calls"), g(null, "Wilcoxon", "false_calls")))
}

# === §12-15. All replicates, with retries if a parallel worker fails === #
# Retry 1 restarts the workers; retry 2 runs serially. Results are identical
# because every replicate sets its own seeds.
run_simulations <- function() {
  for (n in sizes) for (r in seq_len(n_reps)) {
    ok <- FALSE; tries <- 0
    while (!ok && tries < 3) {
      tries <- tries + 1
      ok <- tryCatch({ suppressWarnings(one_rep(n, r)); TRUE },
                     error = function(e) {
                       log_line("ERROR n=", n, " rep=", r, " try ", tries, ": ", conditionMessage(e))
                       FALSE })
      if (!ok) {
        try(bpstop(bp), silent = TRUE)
        if (tries == 1) { bp <<- make_bp(); bpstart(bp) } else bp <<- SerialParam()
        register(bp)
        f <- sprintf("rds/sim/n%03d_rep%02d.rds", n, r); if (file.exists(f)) file.remove(f)
      }
    }
    if (!ok) log_line("SKIPPED n=", n, " rep=", r, " after 3 tries")
  }
  log_line("S12-15 complete: ", length(list.files("rds/sim")), " of ", length(sizes) * n_reps, " replicate files")
}
