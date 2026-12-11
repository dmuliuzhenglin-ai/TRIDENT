R <- "D:/LDAM_Metabolism/results"
pw <- read.csv(file.path(R, "wp13_power.csv"))
me <- read.csv(file.path(R, "wp13_meta.csv"))

cat("=== POWER: full min_detectable_OR (sorted) ===\n")
ord <- order(pw$min_detectable_OR)
print(data.frame(exposure = pw$exposure_id[ord],
                 outcome = pw$outcome_id[ord],
                 n = pw$n_snp[ord],
                 minOR = pw$min_detectable_OR[ord]),
      row.names = FALSE)
cat("range:", min(pw$min_detectable_OR), "to", max(pw$min_detectable_OR), "\n\n")

cat("=== META ===\n")
print(me[, c("exposure_id", "pooled_OR", "p", "I2_percent")], row.names = FALSE)
