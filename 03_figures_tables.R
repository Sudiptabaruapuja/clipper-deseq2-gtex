# ===================================================================== #
#  03. Figures and tables for the manuscript
#  Section 17. Needs the six sim_*.csv files from script 02.
# ===================================================================== #

# === 17. FIGURES AND TABLES FOR THE MANUSCRIPT === #

# === LIBRARIES === #
suppressPackageStartupMessages({ library(ggplot2); library(scales) })
source("R/functions.R")

meth <- c("DESeq2", "DESeq2+Clipper", "Wilcoxon")
cols <- c("DESeq2" = "#D7301F", "DESeq2+Clipper" = "#2171B5", "Wilcoxon" = "#238B45")
nlab <- function(n) factor(paste0("Sample size: ", n), levels = paste0("Sample size: ", sort(unique(n))))
theme_p <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        legend.title = element_blank(), strip.background = element_rect(fill = "grey95"))
save_fig <- function(p, name, w, h) {
  ggsave(file.path("figures", paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path("figures", paste0(name, ".png")), p, width = w, height = h, dpi = 300)
}
sem <- read.csv("results/sim_metrics_by_q.csv")
nul <- read.csv("results/sim_null_calls_by_q.csv")
phs <- read.csv("results/sim_null_pvalue_hist.csv")
auc <- read.csv("results/sim_auc.csv")
roc <- read.csv("results/sim_roc.csv")
summ <- function(df, by, f) do.call(rbind, lapply(split(df, df[by], drop = TRUE), f))

# ---------- Table 1: semi-synthetic, mean power and FDR at target FDR 5% ---------- #
tab1 <- summ(subset(sem, q == 0.05 & method %in% meth), c("n", "method"), function(d)
  data.frame(n = d$n[1], Method = d$method[1], Mean_Power = mean(d$power), SD_Power = sd(d$power),
             Mean_FDR = mean(d$FDP), SD_FDR = sd(d$FDP)))
tab1 <- tab1[order(tab1$n, match(tab1$Method, meth)), ]
write.csv(tab1, "results/Table1_synthetic_summary.csv", row.names = FALSE)
print(format(tab1, digits = 3), row.names = FALSE)

# ---------- Table 2: pure null, false positives and empirical FDR at 5% ---------- #
tab2 <- summ(subset(nul, q == 0.05 & method %in% meth), c("n", "method"), function(d)
  data.frame(n = d$n[1], Method = d$method[1], Mean_FalsePos = mean(d$false_calls),
             SD_FalsePos = sd(d$false_calls), Max_FalsePos = max(d$false_calls),
             Empirical_FDR_pct = 100 * mean(d$false_calls > 0)))
tab2 <- tab2[order(tab2$n, match(tab2$Method, meth)), ]
write.csv(tab2, "results/Table2_pure_null_summary.csv", row.names = FALSE)
print(format(tab2, digits = 3), row.names = FALSE)

# ---------- Table 3: AUC (mean; 2.5th-97.5th percentile over 20 replicates) ---------- #
tab3 <- summ(auc, c("n", "method"), function(d)
  data.frame(n = d$n[1], Method = d$method[1], Mean_AUC = mean(d$AUC),
             P2.5 = quantile(d$AUC, 0.025, names = FALSE), P97.5 = quantile(d$AUC, 0.975, names = FALSE)))
tab3 <- tab3[order(-tab3$n, match(tab3$Method, meth)), ]
write.csv(tab3, "results/Table3_AUC_summary.csv", row.names = FALSE)
print(format(tab3, digits = 3), row.names = FALSE)

# ---------- Table S1: Clipper input score comparison ---------- #
sc <- c("DESeq2+Clipper", "Clipper_z", "Clipper_lfc", "Clipper_padj")
tsa <- summ(subset(sem, q == 0.05 & method %in% sc), c("n", "method"), function(d)
  data.frame(n = d$n[1], Score = d$method[1], Mean_FDR = mean(d$FDP), Mean_Power = mean(d$power)))
tsb <- summ(subset(nul, q == 0.05 & method %in% sc), c("n", "method"), function(d)
  data.frame(n = d$n[1], Score = d$method[1], Null_Empirical_FDR_pct = 100 * mean(d$false_calls > 0),
             Null_Mean_FalsePos = mean(d$false_calls)))
tabS1 <- merge(tsa, tsb); tabS1 <- tabS1[order(tabS1$n, match(tabS1$Score, sc)), ]
write.csv(tabS1, "results/TableS1_score_comparison.csv", row.names = FALSE)
print(format(tabS1, digits = 3), row.names = FALSE)

# ---------- Table S2: true FDR and power at every target FDR ---------- #
tabS2 <- summ(subset(sem, method %in% meth), c("n", "method", "q"), function(d)
  data.frame(n = d$n[1], Method = d$method[1], Target_FDR = d$q[1],
             Mean_True_FDR = mean(d$FDP), SE_True_FDR = sd(d$FDP) / sqrt(nrow(d)),
             Mean_Power = mean(d$power)))
tabS2 <- tabS2[order(tabS2$n, match(tabS2$Method, meth), tabS2$Target_FDR), ]
write.csv(tabS2, "results/TableS2_all_targets.csv", row.names = FALSE)

# ---------- Figure 1A: mean false DEGs under the pure null (± SD) ---------- #
t2 <- tab2; t2$panel <- nlab(t2$n); t2$Method <- factor(t2$Method, meth)
f1a <- ggplot(t2, aes(Method, Mean_FalsePos, fill = Method)) +
  geom_col(width = 0.7) +
  geom_errorbar(aes(ymin = pmax(Mean_FalsePos - SD_FalsePos, 0), ymax = Mean_FalsePos + SD_FalsePos), width = 0.2) +
  facet_wrap(~ panel, nrow = 1) + scale_fill_manual(values = cols) +
  labs(x = NULL, y = "Mean # false DEGs", title = "A. Mean # False DEGs under Pure Null (\u00b1 SD)") +
  theme_p + theme(legend.position = "none", axis.text.x = element_text(angle = 20, hjust = 1))
save_fig(f1a, "Figure1A_false_DEGs", 6, 3.6)

# ---------- Figure 1B: null p-value histograms (DESeq2 top, Wilcoxon bottom) ---------- #
ph <- rbind(data.frame(n = phs$n, bin = phs$bin, method = "DESeq2",   count = phs$DESeq2),
            data.frame(n = phs$n, bin = phs$bin, method = "Wilcoxon", count = phs$Wilcoxon))
ph <- aggregate(count ~ n + bin + method, data = ph, FUN = sum)
ph$uniform <- ave(ph$count, ph$n, ph$method, FUN = function(x) sum(x) / length(x))
ph$panel <- nlab(ph$n); ph$method <- factor(ph$method, c("DESeq2", "Wilcoxon"))
f1b <- ggplot(ph, aes(bin - 0.01, count, fill = method)) +
  geom_col(width = 0.02) + geom_line(aes(y = uniform), linetype = "dashed") +
  facet_grid(method ~ panel, scales = "free_y") + scale_fill_manual(values = cols) +
  scale_y_continuous(labels = comma) +
  labs(x = "p-value", y = "Count (pooled over 20 replicates)", title = "B. P-value Histograms under Pure Null") +
  theme_p + theme(legend.position = "none")
save_fig(f1b, "Figure1B_null_pvalues", 6, 3.6)

# ---------- Figure 2: true FDR (left) and power (right) vs target FDR ---------- #
cv <- aggregate(cbind(FDP, power) ~ n + method + q, data = subset(sem, method %in% meth), FUN = mean)
cv$panel <- nlab(cv$n); cv$method <- factor(cv$method, meth)
write.csv(cv[, c("n", "method", "q", "FDP", "power")], "results/Figure2_curves.csv", row.names = FALSE)
xq <- scale_x_log10(breaks = c(0.001, 0.005, 0.01, 0.025, 0.05, 0.1, 0.25),
                    labels = c("0.1%", "0.5%", "1%", "2.5%", "5%", "10%", "25%"))
diag_df <- expand.grid(q = sort(unique(cv$q)), panel = levels(cv$panel))     # FIX: y = x line on log x-axis
diag_df$FDP <- diag_df$q; diag_df$panel <- factor(diag_df$panel, levels(cv$panel))
f2a <- ggplot(cv, aes(q, FDP, colour = method)) +
  geom_line(data = diag_df, aes(q, FDP), inherit.aes = FALSE, linetype = "dashed", colour = "grey40") +
  geom_line() + geom_point(size = 1.3) + facet_wrap(~ panel, ncol = 1) + xq +
  scale_y_continuous(labels = percent) + scale_colour_manual(values = cols) +
  labs(x = "Target FDR (log scale)", y = "True FDR",
       title = "True FDR vs. Target FDR", subtitle = "Averaged over 20 replicates; dashed line: true = target") + theme_p
f2b <- ggplot(cv, aes(q, power, colour = method)) +
  geom_line() + geom_point(size = 1.3) + facet_wrap(~ panel, ncol = 1) + xq +
  scale_y_continuous(labels = percent, limits = c(0, 1)) + scale_colour_manual(values = cols) +
  labs(x = "Target FDR (log scale)", y = "Power",
       title = "Power vs. Target FDR", subtitle = "Averaged over 20 replicates") + theme_p
save_fig(f2a, "Figure2_left_trueFDR", 4.5, 7)
save_fig(f2b, "Figure2_right_power",  4.5, 7)

# ---------- Figure 3: ROC, A/C/E overlay, B/D/F separate (95% band across replicates) ---------- #
rs <- summ(roc, c("n", "method", "FPR"), function(d)
  data.frame(n = d$n[1], method = d$method[1], FPR = d$FPR[1], TPR = mean(d$TPR),
             lo = quantile(d$TPR, 0.025, names = FALSE), hi = quantile(d$TPR, 0.975, names = FALSE)))
rs$method <- factor(rs$method, meth)
letters_ov <- c("10" = "A", "50" = "C", "100" = "E"); letters_sp <- c("10" = "B", "50" = "D", "100" = "F")
for (nn in sort(unique(rs$n))) {
  d <- subset(rs, n == nn)
  a_txt <- tab3[tab3$n == nn, ]
  lab <- setNames(sprintf("%s (AUC = %.3f)", a_txt$Method, a_txt$Mean_AUC), a_txt$Method)
  ov <- ggplot(d, aes(FPR, TPR, colour = method, fill = method)) +
    geom_abline(linetype = "dotted", colour = "grey50") +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.10, colour = NA) + geom_line(linewidth = 0.8) +
    scale_colour_manual(values = cols, labels = lab) + scale_fill_manual(values = cols, labels = lab) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +                                # FIX: same axes in all panels
    guides(colour = guide_legend(ncol = 1), fill = guide_legend(ncol = 1)) +
    labs(title = sprintf("Mean ROC Curves (n = %d)", nn), x = "False Positive Rate", y = "True Positive Rate") + theme_p
  save_fig(ov, sprintf("Figure3%s_ROC_overlay_n%03d", letters_ov[as.character(nn)], nn), 4, 4.6)
  d$facet <- factor(sprintf("%s ROC (n = %d)\nMean AUC = %.3f", d$method, nn,
                            a_txt$Mean_AUC[match(d$method, a_txt$Method)]))
  d$facet <- factor(d$facet, levels = unique(d$facet[order(d$method)]))
  sp <- ggplot(d, aes(FPR, TPR, colour = method, fill = method)) +
    geom_abline(linetype = "dotted", colour = "grey50") +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.2, colour = NA) + geom_line(linewidth = 0.8) +
    facet_wrap(~ facet, nrow = 1) + scale_colour_manual(values = cols) + scale_fill_manual(values = cols) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +                                # FIX: same axes in all panels
    labs(x = "False Positive Rate", y = "True Positive Rate") +
    theme_p + theme(legend.position = "none")
  save_fig(sp, sprintf("Figure3%s_ROC_separate_n%03d", letters_sp[as.character(nn)], nn), 9, 3.6)
}

print(list.files("figures"))
log_line("S17 figures (1A,1B,2L,2R,3A-F) and tables (1,2,3,S1,S2) written")
