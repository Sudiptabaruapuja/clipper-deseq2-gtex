# ===================================================================== #
#  02. Simulations: semi-synthetic and pure-null data
#  Sections 12-16. n = 10, 50, 100 samples per group, 20 replicates each.
#  Needs rds/s04_pools.rds and rds/s10_true_degs.rds from script 01.
#  Each replicate is saved to rds/sim/ as soon as it finishes, so the run
#  can be stopped and restarted; finished replicates are skipped.
#  Run time: about 4.7 hours with 6 workers.
# ===================================================================== #

# === LIBRARIES === #
suppressPackageStartupMessages({
  library(DESeq2); library(edgeR); library(BiocParallel)
})
source("R/functions.R")

# inputs from script 01
pools <- readRDS("rds/s04_pools.rds")
aorta_pool <- pools$aorta_pool; tibial_pool <- pools$tibial_pool
td <- readRDS("rds/s10_true_degs.rds")
true_degs <- td$true_degs; trueDE_idx <- td$trueDE_idx
cat("Pools:", ncol(aorta_pool), "aorta,", ncol(tibial_pool), "tibial |",
    "genes:", nrow(aorta_pool), "| true_degs:", length(true_degs), "\n")

# start parallel workers once
bp <- make_bp(); bpstart(bp); register(bp)

# === 12-15. RUN SIMULATIONS: semi-synthetic + pure null, n = 10/50/100, 20 replicates === #
run_simulations()

# === 16. COMBINE SIMULATION RESULTS === #
fs <- sort(list.files("rds/sim", pattern = "^n\\d{3}_rep\\d{2}\\.rds$", full.names = TRUE))
cat("Replicate files:", length(fs), "\n")
sims <- lapply(fs, readRDS)
grab <- function(part) do.call(rbind, lapply(sims, `[[`, part))

write.csv(grab("semi"),   "results/sim_metrics_by_q.csv",     row.names = FALSE)
write.csv(grab("null"),   "results/sim_null_calls_by_q.csv",  row.names = FALSE)
write.csv(grab("phist"),  "results/sim_null_pvalue_hist.csv", row.names = FALSE)
write.csv(grab("auc"),    "results/sim_auc.csv",              row.names = FALSE)
write.csv(grab("roc"),    "results/sim_roc.csv",              row.names = FALSE)
write.csv(grab("design"), "results/sim_design.csv",           row.names = FALSE)

# gene-level detail: one file per sample size
for (n in sizes) {
  idx <- grep(sprintf("n%03d_", n), basename(fs))
  saveRDS(lapply(sims[idx], `[[`, "genes"), sprintf("rds/sim_gene_level_n%03d.rds", n), compress = "xz")
}

# quick summary at q = 0.05
m5 <- subset(grab("semi"), q == 0.05 & method %in% c("DESeq2", "DESeq2+Clipper", "Wilcoxon"))
print(aggregate(cbind(FDP, power) ~ n + method, data = m5, FUN = mean))
print(aggregate(AUC ~ n + method, data = grab("auc"), FUN = mean))
log_line("S16 combined ", length(fs), " replicates into 6 CSVs + 3 gene-level RDS")
