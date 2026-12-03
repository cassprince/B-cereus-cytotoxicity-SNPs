# ============================================================
# Random forest regression and classification: publication figures
#
# Run scripts 01 and 02 before running this script.
#
# Figure 5: regression permutation importance, per-SNP classification
# metrics, differences in mean cytotoxicity, and SNP prevalence by panC.
# Figure S1: test-set ROC curve and AUC.
#
# SNP-level summaries use all discovery isolates with an observed SNP
# call. They are descriptive, not independent predictive evaluations.
# SNP selection preceded the training/test split. Classification threshold
# selection uses training out-of-fold probabilities; the test set was
# previously examined during exploratory threshold analysis.
# ============================================================

library(ggplot2)
library(ggtext)
library(svglite)

# 1. Setup and helper functions --------------------------------------------
base_folder <- "/Users/tyler/Library/CloudStorage/OneDrive-ThePennsylvaniaStateUniversity/Tyler's projects - Collaboration and External Projects/Cassidy_analysis/Manuscrtipt_V2/Random_Forest_run_final"

model <- "SNP_status_no_panC"
rf_dir <- file.path(base_folder, "RF_Results")
fig_dir <- file.path(rf_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

n_top <- 15
cytotoxicity_cutoff <- 0.70

# Every figure is saved as PNG and SVG
save_plot <- function(p, name, width, height, dpi = 600) {
  ggsave(file.path(fig_dir, paste0(name, ".png")), p,
         width = width, height = height, dpi = dpi, bg = "white")
  ggsave(file.path(fig_dir, paste0(name, ".svg")), p,
         width = width, height = height, bg = "white")
}

theme_report <- theme_classic(base_size = 12) +
  theme(axis.text = element_text(color = "black"),
        axis.title = element_text(face = "bold"))

# Upstream SNPs (gene names, e.g. nheA_up_418c) are italic; coding SNPs
# (protein names, e.g. HblB_270T) are plain. ggtext renders the <i> tag.
italic_gene_labels <- function(x) {
  sub("^(hbl[A-D]|nhe[A-C]|cytK[12])(?=_up_)", "<i>\\1</i>", x, perl = TRUE)
}

# 2. Load model outputs ----------------------------------------------------

reg_metrics <- read.csv(
  file.path(rf_dir, paste0("RF_", model, "_test_performance.csv")))
model_summary <- read.csv(
  file.path(rf_dir, paste0("RF_", model, "_summary.csv")))
test_preds <- read.csv(
  file.path(rf_dir, paste0(model, "_classification_test_predictions.csv")))
importance <- read.csv(
  file.path(rf_dir, paste0(model, "_bootstrap_importance.csv")))

# Use the training-derived threshold, not the exploratory test optimum.
threshold_dir <- file.path(rf_dir, "threshold_training_CV")
cm <- read.csv(file.path(threshold_dir, "test_classification_metrics.csv"))
locked <- readRDS(file.path(threshold_dir, "locked_threshold.rds"))
stopifnot(nrow(cm) == 1L, cm$Strategy == "Youden (primary)",
          setequal(test_preds$Isolate, locked$test_ids),
          isTRUE(all.equal(cm$Threshold, locked$probability_cutoff)),
          isTRUE(all.equal(cytotoxicity_cutoff, locked$cytotoxicity_cutoff)))
cm$N_high <- sum(test_preds$Observed_class == "High")
cm$N_low <- sum(test_preds$Observed_class == "Low")
stopifnot(cm$TP + cm$FN == cm$N_high, cm$TN + cm$FP == cm$N_low)
write.csv(cm, file.path(fig_dir, "RF_classification_metrics.csv"),
          row.names = FALSE)

# ============================================================
# 3. Summary of model performance
# ============================================================

report <- rbind(
  data.frame(Section = "Tuning and sample size",
             Metric = c("N_isolates", "N_training", "N_test", "N_predictors",
                        "mtry", "min.node.size", "num.trees",
                        "Best_tuning_CV_MSE"),
             Value = as.numeric(unlist(model_summary[1, c("N_isolates", "N_training",
                                                   "N_test", "N_predictors",
                                                   "mtry", "min.node.size",
                                                   "num.trees",
                                                   "Best_tuning_CV_MSE")]))),
  data.frame(Section = "Regression (test set)",
             Metric = c("MSE", "RMSE", "MAE", "R2", "Bias"),
             Value = as.numeric(unlist(reg_metrics[1, c("MSE", "RMSE", "MAE", "R2", "Bias")]))),
  data.frame(Section = "Classification (training-derived threshold; test set)",
             Metric = c("Threshold", "TP", "TN", "FP", "FN", "Accuracy",
                        "Balanced_accuracy", "Sensitivity", "Specificity",
                        "Precision", "F1", "Kappa", "AUC", "N_high", "N_low"),
             Value = as.numeric(unlist(cm[1, c("Threshold", "TP", "TN", "FP", "FN",
                        "Accuracy", "Balanced_accuracy", "Sensitivity", "Specificity",
                        "Precision", "F1", "Kappa", "AUC", "N_high", "N_low")])))
)

write.csv(report, file.path(fig_dir, "RF_report_all_outputs.csv"),
          row.names = FALSE)


# ============================================================
# 4. Figure S1: ROC curve
# ============================================================

# Trace the ROC from every observed probability as a threshold.
thresholds <- sort(unique(c(0, test_preds$Probability_high, Inf)), decreasing = TRUE)

roc <- do.call(rbind, lapply(thresholds, function(t) {
  called_high <- test_preds$Probability_high >= t
  data.frame(
    FPR = sum(called_high & test_preds$Observed_class == "Low") /
      sum(test_preds$Observed_class == "Low"),
    TPR = sum(called_high & test_preds$Observed_class == "High") /
      sum(test_preds$Observed_class == "High")
  )
}))

# Trapezoidal AUC, checked against the value reported by the model
auc_check <- sum(diff(roc$FPR) * (head(roc$TPR, -1) + tail(roc$TPR, -1)) / 2)
cat(sprintf("AUC reported: %.3f | AUC from ROC curve: %.3f\n",
            cm$AUC, auc_check))
stopifnot(isTRUE(all.equal(auc_check, cm$AUC, tolerance = 1e-8)))

p_roc <- ggplot(roc, aes(x = FPR, y = TPR)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey60") +
  geom_path(color = "#648ED1", linewidth = 0.8) +
  geom_point(data = data.frame(FPR = 1 - cm$Specificity, TPR = cm$Sensitivity),
             color = "#238B45", size = 2.5) +
  annotate("text", x = 0.62, y = 0.15,
           label = sprintf("AUC = %.2f", cm$AUC), size = 4.5, fontface = "bold") +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "False positive rate (1 - specificity)",
       y = "True positive rate (sensitivity)") +
  theme_report

save_plot(p_roc, "FigS1_ROC_curve", width = 5, height = 5)


# ============================================================
# 5. Descriptive statistics for the top 15 SNPs
# ============================================================

pres <- read.csv(
  file.path(rf_dir, "snps_all_signif_pres_abs_102126_no_panC_sig.csv"),
  check.names = FALSE, na.strings = c("NA", ""), stringsAsFactors = FALSE)

# SNP column names: <gene>_SNP_<ref>_<pos> -> <name>_<pos><ref>
#   coding SNP (protein):  hblB_SNP_T_270   -> HblB_270T
#   upstream SNP (gene):   nheA_up_SNP_c_418 -> nheA_up_418c
# Must match rename_snp() in 01_random_forest_analysis.R.
rename_snp <- function(x) {
  pat <- "^((?:hbl[A-D]|nhe[A-C]|cytK[12]))(_up)?_SNP_([A-Za-z])_([0-9]+)$"
  matched <- grepl(pat, x, perl = TRUE)
  new <- sub(pat, "\\1\\2_\\4\\3", x, perl = TRUE)
  # only SNP columns are renamed; metadata columns (Isolate, cytotoxicity, panC_group) pass through
  coding <- matched & !grepl("_up_", new, fixed = TRUE)
  new[coding] <- paste0(toupper(substring(new[coding], 1, 1)),
                        substring(new[coding], 2))
  new
}
names(pres) <- rename_snp(names(pres))
stopifnot(!anyDuplicated(names(pres)))

safe_div <- function(a, b) if (b == 0) NA_real_ else a / b

# Predict High when the SNP is present (1), Low when absent (0).
snp_stats <- function(snp) {

  present <- as.numeric(pres[[snp]])
  cyto <- as.numeric(pres$cytotoxicity)

  ok <- !is.na(present)
  present <- present[ok]
  cyto <- cyto[ok]

  predicted_high <- present == 1
  actual_high <- cyto >= cytotoxicity_cutoff

  TP <- sum(predicted_high & actual_high)
  TN <- sum(!predicted_high & !actual_high)
  FP <- sum(predicted_high & !actual_high)
  FN <- sum(!predicted_high & actual_high)
  n <- length(cyto)

  data.frame(
    SNP = snp,
    N = n,
    TP = TP, TN = TN, FP = FP, FN = FN,
    Accuracy = safe_div(TP + TN, n),
    Precision = safe_div(TP, TP + FP),
    Sensitivity = safe_div(TP, TP + FN),
    Specificity = safe_div(TN, TN + FP),
    Mean_cytotoxicity_present = mean(cyto[present == 1]),
    Mean_cytotoxicity_absent = mean(cyto[present == 0]),
    Cytotoxicity_difference = mean(cyto[present == 1]) - mean(cyto[present == 0]),
    SD_present = sd(cyto[present == 1]),
    SD_absent = sd(cyto[present == 0]),
    N_present = sum(present == 1),
    N_absent = sum(present == 0),
    # Standard error of the difference in means (Welch)
    Difference_SE = sqrt(sd(cyto[present == 1])^2 / sum(present == 1) +
                         sd(cyto[present == 0])^2 / sum(present == 0))
  )
}

# Importance table may still carry the old SNP names, or lowercase protein
# names from an earlier run (hblB_270T); normalize to HblB_270T
normalize_snp <- function(x) {
  x <- rename_snp(x)
  coding <- grepl("^(hbl|nhe|cytK)[A-Za-z]?_[0-9]+[A-Za-z]$", x)
  x[coding] <- sub("^([a-z])", "\\U\\1", x[coding], perl = TRUE)
  x
}
importance$Variable <- normalize_snp(importance$Variable)

top <- head(importance[order(-importance$Mean), ], n_top)
stopifnot(all(top$Variable %in% names(pres)))
top_stats <- do.call(rbind, lapply(top$Variable, snp_stats))

# Figure 5: regression permutation importance (95% bootstrap intervals).
importance_plot_data <- top
importance_plot_data$Variable <- factor(top$Variable, levels = rev(top$Variable))
p_importance <- ggplot(importance_plot_data, aes(x = Mean, y = Variable)) +
  geom_segment(aes(x = Lower, xend = Upper, yend = Variable),
               color = "#648ED1", linewidth = 0.6) +
  geom_point(color = "#648ED1", size = 2.5) +
  geom_vline(xintercept = 0, linewidth = 0.4) +
  scale_y_discrete(labels = italic_gene_labels) +
  labs(x = "Permutation variable importance", y = NULL) +
  theme_report +
  theme(axis.text.y = ggtext::element_markdown(color = "black"))
save_plot(p_importance, "Fig5_regression_permutation_importance",
          width = 5.5, height = 0.4 * n_top + 1.5)


# Labels match the SNP names in the model inputs, e.g. nheA_up_312t
top_stats$Label <- top_stats$SNP
top_stats$Importance_rank <- seq_len(nrow(top_stats))

write.csv(top_stats, file.path(fig_dir, "top15_SNP_statistics.csv"),
          row.names = FALSE)

# Plot rows from most to least important, top to bottom
row_levels <- rev(top_stats$Label)
top_stats$Label <- factor(top_stats$Label, levels = row_levels)


# ============================================================
# 6. Figure 5: per-SNP classification metrics
# ============================================================

metric_cols <- c("Accuracy", "Precision", "Sensitivity", "Specificity")

heat <- data.frame(
  Label = factor(rep(top_stats$Label, times = length(metric_cols)),
                 levels = row_levels),
  Metric = factor(rep(metric_cols, each = nrow(top_stats)), levels = metric_cols),
  Value = unlist(lapply(metric_cols, function(m) top_stats[[m]]))
)

p_heat <- ggplot(heat, aes(x = Metric, y = Label, fill = Value)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = ifelse(is.na(Value), "NA", sprintf("%.2f", Value))),
            size = 4.22) +
  scale_fill_gradient(low = "#F7FBFF", high = "#2166AC",
                      limits = c(0, 1), na.value = "grey90") +
  scale_y_discrete(labels = italic_gene_labels) +
  labs(x = NULL, y = NULL) +
  # theme_classic, not theme_minimal: theme_minimal stops ggtext from rendering the <i> tags
  theme_classic(base_size = 12) +
  theme(axis.line = element_blank(),
        axis.ticks = element_blank(),
        axis.text.x = element_text(color = "black", angle = 60,
                                   hjust = 1, vjust = 1),
        axis.text.y = ggtext::element_markdown(color = "black"),
        legend.position = "none")

save_plot(p_heat, "Fig5_top15_SNP_heatmap",
          width = 5.5, height = 0.4 * n_top + 1.5)


# ============================================================
# 7. Figure 5: differences in mean cytotoxicity
# ============================================================

p_diff <- ggplot(top_stats, aes(x = Cytotoxicity_difference, y = Label,
                                fill = Cytotoxicity_difference)) +
  geom_col(color = "black", linewidth = 0.3, width = 0.75) +
  geom_errorbar(aes(xmin = Cytotoxicity_difference - Difference_SE,
                    xmax = Cytotoxicity_difference + Difference_SE),
                width = 0.25, linewidth = 0.4, color = "black") +
  geom_vline(xintercept = 0, linewidth = 0.4) +
  scale_fill_gradient(low = "#F7FBFF", high = "#2166AC", guide = "none") +
  scale_y_discrete(labels = italic_gene_labels) +
  labs(x = "Difference in cytotoxicity", y = NULL) +
  theme_classic(base_size = 12) +
  theme(axis.text = element_text(color = "black"),
        axis.text.y = ggtext::element_markdown(color = "black"),
        axis.title.x = element_text(face = "bold"))

save_plot(p_diff, "Fig5_top15_SNP_cytotoxicity_difference",
          width = 5.5, height = 0.4 * n_top + 1.5)


# ============================================================
# 8. Figure 5: SNP prevalence by panC group
# ============================================================

group_levels <- c("Group_I", "Group_II", "Group_III", "Group_IV", "Group_V",
                  "Group_VI", "Group_VII", "Group_VIII", "Group_clarus")
stopifnot(all(pres$panC_group %in% group_levels))

# Isolates with the variant present (1) and with a call (not NA), per group
counts <- do.call(rbind, lapply(top_stats$SNP, function(s) {
  v <- as.numeric(pres[[s]])
  do.call(rbind, lapply(group_levels, function(g) {
    in_group <- pres$panC_group == g
    data.frame(SNP = s, panC_group = g,
               Present = sum(v[in_group] == 1, na.rm = TRUE),
               Tested = sum(!is.na(v[in_group])))
  }))
}))
counts$Proportion <- ifelse(counts$Tested > 0, counts$Present / counts$Tested, NA_real_)
counts$Percent <- round(100 * counts$Proportion)
counts$SNP <- factor(counts$SNP, levels = row_levels)
counts$panC_group <- factor(counts$panC_group, levels = group_levels)
write.csv(counts, file.path(fig_dir, "top15_SNP_by_panC_group_counts.csv"), row.names = FALSE)

# Cells without an observed SNP call are labeled NA.
fig_heat <- ggplot(counts, aes(panC_group, SNP, fill = Proportion)) +
  geom_tile(color = "white", linewidth = .4) +
  geom_text(aes(label = ifelse(is.na(Percent), "NA", Percent),
                color = !is.na(Proportion) & Proportion > .5), size = 4.22) +
  scale_color_manual(values = c("FALSE" = "black", "TRUE" = "white"), guide = "none") +
  scale_fill_gradient(low = "#F7FBFF", high = "#2D6F85", limits = c(0, 1),
                      na.value = "grey90",
                      labels = function(x) paste0(100 * x, "%"),
                      name = "% of isolates with SNP") +
  scale_y_discrete(labels = italic_gene_labels) +
  labs(x = "panC group", y = NULL) +
  theme_classic(base_size = 12) +
  theme(text = element_text(color = "black", size = 12),
        axis.line = element_blank(),
        axis.ticks = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1,
                                   color = "black", size = 12),
        axis.title.x = element_text(face = "italic", color = "black", size = 12),
        axis.text.y = ggtext::element_markdown(color = "black", size = 12))
save_plot(fig_heat, "Fig5_top15_SNP_by_panC_group_heatmap", width = 8, height = 6, dpi = 320)


writeLines(capture.output(sessionInfo()), file.path(fig_dir, "session_info.txt"))

cat("\nWrote figures (PNG + SVG) and tables to:\n", fig_dir, "\n")
