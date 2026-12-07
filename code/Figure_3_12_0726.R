
# 1. Dependencies ------------------------------------------------------------
required_packages <- c("readr", "dplyr", "ggplot2", "ggdist", "multcompView")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  stop(
    "Install the required packages before running:\n",
    "install.packages(c(",
    paste(sprintf('"%s"', missing_packages), collapse = ", "),
    "))"
  )
}

# 2. Settings ----------------------------------------------------------------
alpha <- 0.05
figure_width <- 10
figure_height <- 5.7
figure_dpi <- 600

panC_levels <- c(
  "Group clarus", "Group I", "Group II", "Group III", "Group IV",
  "Group V", "Group VI", "Group VII", "Group VIII"
)

panC_colors <- c(
  "Group clarus" = "#FFFFFF",
  "Group I"      = "#FC8383",
  "Group II"     = "#FCC983",
  "Group III"    = "#FCF083",
  "Group IV"     = "#B3FC83",
  "Group V"      = "#B5DCFF",
  "Group VI"     = "#A0A5F7",
  "Group VII"    = "#C1A0F7",
  "Group VIII"   = "#F7A0E7"
)

# 3. Import and validate data -----------------------------------------------
message("Select the cytotoxicity dataset (CSV).")
input_file <- file.choose()
output_dir <- file.path(dirname(input_file), "Figure_3")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

raw <- readr::read_csv(input_file, show_col_types = FALSE)
required_columns <- c("panC_group", "cytotoxicity")
if (!all(required_columns %in% names(raw))) {
  stop("Input CSV must contain: ", paste(required_columns, collapse = ", "))
}

# Convert the response explicitly, and report records omitted from analysis.
df <- raw |>
  dplyr::transmute(
    panC_group = gsub("_", " ", trimws(as.character(panC_group))),
    cytotoxicity = suppressWarnings(as.numeric(cytotoxicity))
  ) |>
  dplyr::filter(!is.na(panC_group), panC_group != "", !is.na(cytotoxicity))

message("Observations included: ", nrow(df), " of ", nrow(raw))
if (nrow(df) < 3L) stop("Insufficient complete observations.")

unknown_groups <- setdiff(unique(df$panC_group), panC_levels)
if (length(unknown_groups)) {
  stop("Unrecognized panC groups: ", paste(unknown_groups, collapse = ", "))
}

df <- df |>
  dplyr::mutate(
    panC_group = factor(panC_group, levels = panC_levels)
  )

df$panC_group <- droplevels(df$panC_group)
if (nlevels(df$panC_group) < 2L) stop("At least two groups are needed.")

# 4. One-way ANOVA and Tukey HSD --------------------------------------------
anova_fit <- stats::aov(cytotoxicity ~ panC_group, data = df)
anova_table <- as.data.frame(summary(anova_fit)[[1]])
anova_table$Term <- rownames(anova_table)
rownames(anova_table) <- NULL
anova_table <- anova_table[, c("Term", setdiff(names(anova_table), "Term"))]

pairwise <- stats::TukeyHSD(anova_fit, "panC_group")$panC_group
pairwise_table <- data.frame(
  groups_compared = rownames(pairwise),
  pairwise,
  row.names = NULL,
  check.names = FALSE
)

# Automatically derive compact letters from the actual Tukey-adjusted p-values.
# Groups sharing at least one letter are not significantly different.
cld <- multcompView::multcompLetters(
  pairwise[, "p adj"],
  threshold = alpha
)$Letters

letters_df <- data.frame(
  panC_group = names(cld),
  letters = unname(cld),
  stringsAsFactors = FALSE
)

# Validate every displayed pairwise-letter relationship.
contrast_names <- strsplit(rownames(pairwise), "-", fixed = TRUE)
valid_cld <- vapply(seq_along(contrast_names), function(i) {
  group_pair <- contrast_names[[i]]
  if (length(group_pair) != 2L || any(!group_pair %in% names(cld))) {
    return(FALSE)
  }
  letters_1 <- strsplit(cld[[group_pair[1]]], "", fixed = TRUE)[[1]]
  letters_2 <- strsplit(cld[[group_pair[2]]], "", fixed = TRUE)[[1]]
  shares_letter <- length(intersect(letters_1, letters_2)) > 0
  significant <- pairwise[i, "p adj"] < alpha
  identical(shares_letter, !significant)
}, logical(1))
if (!all(valid_cld)) stop("Compact letters do not match Tukey HSD results.")

cat("\nOne-way ANOVA:\n")
print(summary(anova_fit))
cat("\nTukey HSD compact letters:\n")
print(letters_df)

# 5. Figure annotations ------------------------------------------------------
plot_labels <- df |>
  dplyr::count(panC_group, name = "n") |>
  dplyr::left_join(
    dplyr::mutate(
      letters_df,
      panC_group = factor(panC_group, levels = levels(df$panC_group))
    ),
    by = "panC_group"
  )

if (anyNA(plot_labels$letters)) stop("Missing Tukey letters for one or more groups.")

# Keep both annotation rows above the highest measured observation.
y_min <- min(df$cytotoxicity)
y_max <- max(df$cytotoxicity)
y_span <- max(diff(range(df$cytotoxicity)), 0.7)
letter_y <- y_max + 0.10 * y_span
sample_n_y <- y_max + 0.22 * y_span
plot_top <- y_max + 0.31 * y_span
plot_bottom <- y_min - 0.12 * y_span

plot_labels <- plot_labels |>
  dplyr::mutate(letter_y = letter_y, n_y = sample_n_y)

# Avoid estimating a kernel density for groups represented by one observation.
density_data <- df |>
  dplyr::add_count(panC_group, name = "group_n") |>
  dplyr::filter(group_n >= 2L)

# 6. Publication figure ------------------------------------------------------
p <- ggplot2::ggplot(
  df, ggplot2::aes(x = panC_group, y = cytotoxicity)
) +
  ggdist::stat_halfeye(
    data = density_data,
    adjust = 1.5,
    width = 0.5,
    .width = 0,
    justification = -0.5,
    point_colour = NA,
    fill = "gray78",
    colour = NA
  ) +
  ggplot2::geom_boxplot(
    ggplot2::aes(fill = panC_group),
    width = 0.30,
    outlier.shape = NA,
    linewidth = 0.45,
    colour = "gray20"
  ) +
  ggplot2::geom_point(
    position = ggplot2::position_jitter(width = 0.10, height = 0, seed = 42),
    size = 1.15,
    alpha = 0.30,
    colour = "gray30"
  ) +
  ggplot2::geom_text(
    data = plot_labels,
    ggplot2::aes(x = panC_group, y = n_y, label = paste0("n = ", n)),
    inherit.aes = FALSE,
    colour = "black",
    size = 4.1
  ) +
  ggplot2::geom_text(
    data = plot_labels,
    ggplot2::aes(x = panC_group, y = letter_y, label = letters),
    inherit.aes = FALSE,
    colour = "black",
    fontface = "bold",
    size = 4.8
  ) +
  ggplot2::scale_fill_manual(values = panC_colors, drop = FALSE) +
  ggplot2::scale_y_continuous(
    breaks = c(0, 0.5, 1.0),
    minor_breaks = seq(-0.5, 2.0, by = 0.25),
    expand = ggplot2::expansion(mult = c(0, 0))
  ) +
  ggplot2::coord_cartesian(
    ylim = c(plot_bottom, plot_top),
    clip = "off"
  ) +
  ggplot2::labs(
    x = NULL,
    y = "Normalized Cytotoxicity"
  ) +
  ggplot2::theme_classic(base_size = 14) +
  ggplot2::theme(
    legend.position = "none",
    text = ggplot2::element_text(colour = "black"),
    axis.title.y = ggplot2::element_text(size = 15),
    axis.text = ggplot2::element_text(colour = "black", size = 12),
    axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, vjust = 1),
    panel.grid.major.y = ggplot2::element_line(colour = "gray75", linewidth = 0.30),
    panel.grid.minor.y = ggplot2::element_line(colour = "gray90", linewidth = 0.25),
    plot.margin = ggplot2::margin(10, 14, 12, 12)
  )

print(p)

# 7. Export figure and statistical results ----------------------------------
figure_stem <- file.path(output_dir, "Figure_3_Cytotoxicity_Tukey")

ggplot2::ggsave(
  paste0(figure_stem, ".png"), p,
  width = figure_width, height = figure_height,
  units = "in", dpi = figure_dpi, bg = "white"
)

ggplot2::ggsave(
  paste0(figure_stem, ".pdf"), p,
  width = figure_width, height = figure_height,
  units = "in", bg = "white"
)

readr::write_csv(
  anova_table,
  file.path(output_dir, "Figure_3_ANOVA.csv")
)
readr::write_csv(
  pairwise_table,
  file.path(output_dir, "Figure_3_TukeyHSD.csv")
)
readr::write_csv(
  plot_labels |>
    dplyr::mutate(panC_group = as.character(panC_group)) |>
    dplyr::select(panC_group, n, letters),
  file.path(output_dir, "Figure_3_Tukey_Letters.csv")
)

message("Figure and statistical tables saved to: ", output_dir)
