# ============================================================
# Random forest classification: probability threshold selection
# ============================================================
# Discovery dataset: Bacillus cereus group isolates.
# Run after 01_random_forest_analysis.R.
# ============================================================

# ============================================================
# 1. Setup and input paths
# ============================================================

library(ranger)
library(ggplot2)
library(svglite)

base_folder <- "/Users/tyler/Library/CloudStorage/OneDrive-ThePennsylvaniaStateUniversity/Tyler's projects - Collaboration and External Projects/Cassidy_analysis/Manuscrtipt_V2/Random_Forest_run_final"
rf_dir <- file.path(base_folder, "RF_Results")
model <- 'SNP_status_no_panC'
out <- file.path(rf_dir, 'threshold_training_CV')
dir.create(out, recursive = TRUE, showWarnings = FALSE)

read_output <- function(s) {
  read.csv(file.path(rf_dir, s), stringsAsFactors = FALSE)
}

write_output <- function(x, s) {
  write.csv(x, file.path(out, s), row.names = FALSE)
}

meta <- readRDS(file.path(rf_dir, paste0(model, '_metadata.rds')))
folds <- read_output(paste0(model, '_panC_stratified_CV_folds.csv'))

split_assignment <- read_output("shared_split_assignment.csv")

stopifnot(
  setequal(meta$training_ids, split_assignment$Isolate[split_assignment$Set == "train"]),
  setequal(meta$test_ids, split_assignment$Isolate[split_assignment$Set == "test"])
)

cutoff <- 0.70  # Observed cytotoxicity cutoff
seed <- 3L

# ============================================================
# 2. Reconstruct the original training predictor matrix
# ============================================================

pres <- read.csv(
  file.path(rf_dir, 'snps_all_signif_pres_abs_102126_no_panC_sig.csv'),
  check.names = FALSE,
  na.strings = c('NA', ''),
  stringsAsFactors = FALSE
)

# Reproduce original SNP name and categorical encoding exactly.

rename_snp <- function(x) {
  pat <- '^((?:hbl[A-D]|nhe[A-C]|cytK[12]))(_up)?_SNP_([A-Za-z])_([0-9]+)$'
  matched <- grepl(pat, x, perl = TRUE)
  new <- sub(pat, '\\1\\2_\\4\\3', x, perl = TRUE)
  coding <- matched & !grepl('_up_', new, fixed = TRUE)
  new[coding] <- paste0(toupper(substring(new[coding], 1, 1)), substring(new[coding], 2))
  new
}

names(pres) <- rename_snp(names(pres))

stopifnot(
  !anyDuplicated(names(pres)),
  !anyDuplicated(pres$Isolate),
  all(meta$training_ids %in% pres$Isolate),
  !anyDuplicated(folds$Isolate),
  setequal(folds$Isolate, meta$training_ids),
  !any(meta$training_ids %in% meta$test_ids)
)

train <- pres[match(meta$training_ids, pres$Isolate), , drop = FALSE]
rownames(train) <- train$Isolate

# Match saved model names to the input columns using a common SNP naming
# convention. Retain the exact predictor names and order in the saved model.

normalize_snp <- function(z) {
  z <- rename_snp(as.character(z))
  coding <- grepl("^(hbl[A-D]|nhe[A-C]|cytK[12])_[0-9]+[A-Za-z]$", z)
  z[coding] <- paste0(toupper(substr(z[coding], 1, 1)), substring(z[coding], 2))
  z
}

input_cols <- setdiff(names(train), c("Isolate", "cytotoxicity", "panC_group"))
input_keys <- normalize_snp(input_cols)
model_keys <- normalize_snp(meta$predictors)

if (anyDuplicated(input_keys) || anyDuplicated(model_keys)) {
  stop("Ambiguous SNP names after normalization; check input and saved metadata.")
}

idx <- match(model_keys, input_keys)

if (anyNA(idx)) {
  stop("Saved model predictors missing from SNP input: ",
       paste(meta$predictors[is.na(idx)], collapse = ", "))
}

x <- data.frame(row.names = train$Isolate)

for (j in seq_along(meta$predictors)) {
  s <- meta$predictors[j]
  z <- as.numeric(train[[input_cols[idx[j]]]])

  stopifnot(all(is.na(z) | z %in% c(0, 1)))
  z[is.na(z)] <- -1
  x[[s]] <- factor(z + 1, levels = c(0, 1, 2))
}

stopifnot(
  identical(names(x), as.character(meta$predictors)),
  !anyNA(train$cytotoxicity)
)
message("Matched ", ncol(x), " saved model predictors to input SNPs.")

x$cytotoxicity_class <- factor(
  ifelse(train$cytotoxicity >= cutoff, 'High', 'Low'),
  levels = c('Low', 'High')
)

fold_id <- folds$Fold[match(rownames(x), folds$Isolate)]

stopifnot(length(unique(na.omit(fold_id))) >= 2L)

# ============================================================
# 3. Generate out-of-fold classification probabilities
# ============================================================

# Original fold assignment leaves singleton panC groups in every fit.
# They receive no OOF prediction, matching the original CV design.
write_output(
  data.frame(Isolate = rownames(x)[is.na(fold_id)]),
  'training_isolates_without_OOF.csv'
)

if (anyNA(fold_id)) {
  message(
    sum(is.na(fold_id)),
    ' training isolates have no held-out fold; excluded from threshold selection.'
  )
}

oof <- rep(NA_real_, nrow(x))

for (f in sort(unique(na.omit(fold_id)))) {
  valid <- which(!is.na(fold_id) & fold_id == f)
  fit <- setdiff(seq_len(nrow(x)), valid)

  vars <- meta$predictors[vapply(
    x[fit, meta$predictors, drop = FALSE],
    function(z) length(unique(z)) > 1,
    logical(1)
  )]
  stopifnot(length(vars) > 0, length(unique(x$cytotoxicity_class[fit])) == 2)

  forest <- ranger(
    dependent.variable.name = 'cytotoxicity_class',
    data = x[fit, c('cytotoxicity_class', vars), drop = FALSE],
    probability = TRUE,
    mtry = min(meta$mtry, length(vars)),
    min.node.size = meta$min.node.size,
    num.trees = meta$num.trees,
    importance = 'none',
    respect.unordered.factors = 'partition',
    seed = seed + 4000L + f
  )

  oof[valid] <- predict(
    forest,
    data = x[valid, vars, drop = FALSE]
  )$predictions[, 'High']

  message('Completed fold ', f, ' (', length(valid), ' isolates)')
}

stopifnot(
  all(is.finite(oof[!is.na(fold_id)])),
  all(is.na(oof[is.na(fold_id)]))
)

cv <- data.frame(
  Isolate = rownames(x),
  Fold = fold_id,
  Observed_cytotoxicity = train$cytotoxicity,
  Observed_class = as.character(x$cytotoxicity_class),
  Probability_high = oof
)

cv <- cv[!is.na(cv$Fold), , drop = FALSE]

stopifnot(
  length(unique(cv$Observed_class)) == 2,
  all(cv$Probability_high >= 0 & cv$Probability_high <= 1)
)

write_output(cv, paste0(model, '_classification_cv_predictions.csv'))

# ============================================================
# 4. Calculate classification performance
# ============================================================

# Probability ranking AUC is threshold-independent; ties count one half.

div <- function(a, b) {
  if (b == 0) NA_real_ else a / b
}

metrics <- function(d, t) {
  a <- d$Observed_class == 'High'
  p <- d$Probability_high >= t

  TP <- sum(a & p)
  TN <- sum(!a & !p)
  FP <- sum(!a & p)
  FN <- sum(a & !p)
  n <- length(a)

  se <- div(TP, TP + FN)
  sp <- div(TN, TN + FP)
  acc <- (TP + TN) / n
  pe <- ((TP + FP) * (TP + FN) + (TN + FN) * (TN + FP)) / n^2
  auc <- div(
    sum(rank(d$Probability_high)[a]) - sum(a) * (sum(a) + 1) / 2,
    sum(a) * sum(!a)
  )
  data.frame(
    Threshold = t,
    N = n,
    TP = TP,
    TN = TN,
    FP = FP,
    FN = FN,
    Accuracy = acc,
    Sensitivity = se,
    Specificity = sp,
    Balanced_accuracy = (se + sp) / 2,
    Youden_J = se + sp - 1,
    Precision = div(TP, TP + FP),
    NPV = div(TN, TN + FN),
    F1 = div(2 * TP, 2 * TP + FP+FN),
    Kappa = div(acc - pe, 1 - pe),
    AUC = auc
  )
}

# ============================================================
# 5. Select probability thresholds using training predictions only
# ============================================================

# Midpoints between distinct CV scores represent each attainable decision rule.
u <- sort(unique(cv$Probability_high))
ts <- sort(unique(c(0, head(u, -1) + diff(u) / 2, 1 + .Machine$double.eps)))

sweep <- do.call(rbind, lapply(ts, function(t) metrics(cv, t)))
write_output(sweep, 'CV_threshold_sweep.csv')

# Prespecified primary criterion; numerical ties favor higher sensitivity,
# then lower probability threshold. No test probabilities used here.

best <- function(d, metric) {
  d <- d[is.finite(d[[metric]]), , drop = FALSE]
  d <- d[d[[metric]] >= max(d[[metric]]) - 1e-12, , drop = FALSE]
  d[order(-d$Sensitivity, d$Threshold), , drop = FALSE][1, , drop = FALSE]
}

y <- best(sweep, 'Youden_J')
selected <- cbind(Strategy = 'Youden (primary)', y)

write_output(selected, 'CV_selected_thresholds.csv')

locked_threshold <- y$Threshold
saveRDS(
  list(probability_cutoff = locked_threshold, cytotoxicity_cutoff = cutoff, selection = 'Youden J on training OOF predictions', model = model, n_oof = nrow(cv), training_ids = meta$training_ids, test_ids = meta$test_ids),
  file.path(out, 'locked_threshold.rds')
)

# ============================================================
# 6. Evaluate the locked threshold using saved test probabilities
# ============================================================

test <- read_output(paste0(model, '_classification_test_predictions.csv'))

stopifnot(
  !anyDuplicated(test$Isolate),
  setequal(test$Isolate, meta$test_ids),
  all(test$Observed_class %in% c('Low', 'High')),
  length(unique(test$Observed_class)) == 2,
  all(is.finite(test$Probability_high)),
  all(test$Probability_high >= 0 & test$Probability_high <= 1),
  all(test$Observed_class == ifelse(test$Observed_cytotoxicity >= cutoff, 'High', 'Low'))
)

test_metrics <- cbind(Strategy = 'Youden (primary)', metrics(test, locked_threshold))

write_output(test_metrics, 'test_classification_metrics.csv')

# Remove any legacy default-threshold predictions from older runs.
test$Predicted_default <- NULL
test$Predicted_class <- ifelse(test$Probability_high >= locked_threshold, 'High', 'Low')
write_output(test, 'test_predictions_locked_threshold.csv')

# Export separately, preserving original results and metadata.

meta$probability_cutoff <- locked_threshold
meta$cytotoxicity_cutoff <- cutoff
meta$threshold_selection <- 'Training OOF Youden J'
saveRDS(meta, file.path(out, paste0(model, '_metadata_locked_threshold.rds')))

# ============================================================
# 7. Generate figures
# ============================================================

save_plot <- function(p, n, w = 7, h = 5) {
  ggsave(file.path(out, paste0(n, '.png')), p, width = w, height = h, dpi = 600, bg = 'white')
  ggsave(file.path(out, paste0(n, '.svg')), p, width = w, height = h, bg = 'white')
}

cols <- c('Sensitivity', 'Specificity', 'Balanced_accuracy', 'F1', 'Youden_J')

long <- do.call(
  rbind,
  lapply(cols, function(m) data.frame(Threshold = sweep$Threshold, Metric = m, Value = sweep[[m]]))
)

p <- ggplot(long, aes(Threshold, Value, color = Metric)) +
  geom_step(linewidth = .8) +
  geom_vline(xintercept = locked_threshold, linetype = 3, color = 'darkgreen') +
  labs(x = 'Classification probability threshold', y = 'Performance metric', color = NULL, subtitle = 'Training out-of-fold predictions') +
  theme_classic(base_size = 12) +
  theme(legend.position = 'bottom')
save_plot(p, 'CV_threshold_performance')

r <- do.call(
  rbind,
  lapply(sort(unique(c(0, test$Probability_high, 1 + .Machine$double.eps)), decreasing = TRUE), function(t) metrics(test, t))
)

points <- test_metrics

p <- ggplot(r, aes(1 - Specificity, Sensitivity)) +
  geom_abline(linetype = 2, color = 'grey60') +
  geom_path(color = '#648ED1', linewidth = .9) +
  geom_point(data = points, aes(color = Strategy), size = 3) +
  annotate('text', x = .70, y = .10, label = sprintf('AUC = %.2f', test_metrics$AUC[1])) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = 'False positive rate (1 - specificity)', y = 'Sensitivity', color = NULL,
    subtitle = 'Test set: threshold selected on training CV') +
  theme_classic(base_size = 12) +
  theme(legend.position = 'bottom')
save_plot(p, 'test_ROC_locked_threshold')

# ============================================================
# 8. Report results and software versions
# ============================================================

print(selected, row.names = FALSE)
print(test_metrics, row.names = FALSE)
cat(
  '\nLocked Youden threshold:',
  format(locked_threshold, digits = 16),
  '\nOOF N:',
  nrow(cv),
  '\nOutputs:',
  out,
  '\n'
)
writeLines(capture.output(sessionInfo()), file.path(out, 'session_info.txt'))
