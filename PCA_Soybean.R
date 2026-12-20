# Install packages --------------------------------------------------------
# install.packages(c("ggplot2", "ggrepel", "patchwork"))

# Packages ----------------------------------------------------------------
library(ggplot2)
library(ggrepel)
library(patchwork)

# Select the input file ---------------------------------------------------
# Select PCA_42.txt (the 42 training points) in the file chooser.
message("Select the TXT file containing the 42 training points.")
input_file <- normalizePath(file.choose(), winslash = "/", mustWork = TRUE)

# Save outputs in a Results subfolder next to the selected file.
output_dir <- file.path(dirname(input_file), "Results")
message("Selected data: ", input_file)
message("Output directory: ", output_dir)

# Import data -------------------------------------------------------------
data <- read.table(input_file, h = TRUE, sep = "\t", dec = ".",
                   encoding = "UTF-8", check.names = FALSE)

# Analysis settings -------------------------------------------------------
# Only the 42 training points are used in this exploratory PCA.
# The manuscript's previous correlation circle did not display NIR.
# Use FALSE to omit NIR and reproduce that set of eight variables.
include_NIR <- TRUE
variables <- c("NIR", "Red", "Green", "Blue", "Yield", "Chlorophyll",
               "MPRI", "SAVI", "LAI")
if (!include_NIR) variables <- setdiff(variables, "NIR")
axes <- c(1, 2)

# Figure settings ---------------------------------------------------------
font_family <- "serif"     # e.g. "sans", "Arial", "Times New Roman"
font_base <- 18
font_axis_title <- 18
font_axis_numbers <- 18
font_legend_title <- 18
font_legend_numbers <- 15
font_variable_labels <- 18
font_point_labels <- 15
point_size <- 3.5
arrow_width <- 1.0
axis_line_width <- 1.0
palette_colors <- c("#E8AE26", "#EB783B", "#A63E85", "#452064")
biplot_point_color <- "#174A73"
biplot_point_fill <- "#2C7FB8"
resolution <- 600
figure_compression <- "none"
label_seed <- 123

# Principal component analysis -------------------------------------------
stopifnot(nrow(data) == 42L,
          all(c("Point_ID", variables) %in% names(data)),
          !anyNA(data$Point_ID), !anyDuplicated(data$Point_ID))
X <- data[, variables, drop = FALSE]
stopifnot(all(vapply(X, is.numeric, logical(1))),
          all(is.finite(as.matrix(X))),
          all(vapply(X, sd, numeric(1)) > 0))
rownames(X) <- as.character(data$Point_ID)

# Standardization is estimated solely from the training data.
# PCA of the correlation matrix: all variables have unit sample variance.
pca <- prcomp(X, center = TRUE, scale. = TRUE)

# Orient the axes consistently with the former Figure 6.
# PC signs are arbitrary and reversing a PC does not change PCA statistics.
for (j in seq_len(ncol(pca$rotation))) {
  anchor <- if (j == 1L) "SAVI" else if (j == 2L) "Yield" else
    rownames(pca$rotation)[which.max(abs(pca$rotation[, j]))]
  if (pca$rotation[anchor, j] < 0) {
    pca$rotation[, j] <- -pca$rotation[, j]
    pca$x[, j] <- -pca$x[, j]
  }
}
stopifnot(length(axes) == 2L, length(unique(axes)) == 2L,
          all(axes %in% seq_along(pca$sdev)))

eigenvalues <- pca$sdev^2
explained <- 100 * eigenvalues / sum(eigenvalues)
variance_table <- data.frame(
  PC = paste0("PC", seq_along(eigenvalues)),
  Eigenvalue = eigenvalues,
  Variance_percent = explained,
  Cumulative_percent = cumsum(explained),
  Kaiser_gt_1 = eigenvalues > 1
)
print(variance_table)

# Variable coordinates and the multiple correlation with the PCA plane ----
# r_jk = cor(variable j, PC k).
# Plane_cos2 = r_j,PC1^2 + r_j,PC2^2.
# Correlation = sqrt(Plane_cos2): magnitude of the variable's multiple
# correlation with the selected orthogonal components (0 to 1).
R <- cor(X, pca$x)
var_cos2 <- pmin(1, rowSums(R[, axes, drop = FALSE]^2))
var_plot <- data.frame(
  Variable = rownames(R),
  x = R[, axes[1]],
  y = R[, axes[2]],
  Plane_cos2 = var_cos2,
  Correlation = sqrt(var_cos2)
)

# Individuals -------------------------------------------------------------
# For each point, the displayed PC scores represent its projection.
# Correlation here means cosine similarity (uncentered correlation)
# between its standardized profile and its projection onto the PCA plane.
# It equals sqrt(Plane_cos2) and is NOT a Pearson correlation between
# two sampled points. This preserves the ordering of conventional cos2.
score <- pca$x
total_sq <- rowSums(score^2)
plane_sq <- rowSums(score[, axes, drop = FALSE]^2)
ind_cos2 <- ifelse(total_sq > 0, pmin(1, plane_sq / total_sq), NA_real_)
ind_plot <- data.frame(
  Point_ID = rownames(score),
  x = score[, axes[1]],
  y = score[, axes[2]],
  Plane_cos2 = ind_cos2,
  Correlation = sqrt(ind_cos2)
)

# Statistical tables ------------------------------------------------------
if (!dir.exists(output_dir)) {
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
}
if (!dir.exists(output_dir)) {
  stop("Could not create the output directory: ", output_dir)
}

write_txt <- function(x, file) {
  write.table(x, file.path(output_dir, file), sep = "\t",
              row.names = FALSE, quote = FALSE, na = "NA",
              fileEncoding = "UTF-8")
}
write_txt(variance_table, "PCA_variance.txt")
write_txt(data.frame(Variable = rownames(R), R,
                     Plane_cos2 = var_cos2, Correlation = sqrt(var_cos2)),
          "PCA_variable_correlations.txt")
write_txt(data.frame(Point_ID = rownames(score), score,
                     Plane_cos2 = ind_cos2, Correlation = sqrt(ind_cos2)),
          "PCA_individual_scores.txt")
write_txt(data.frame(Variable = rownames(pca$rotation),
                     100 * pca$rotation^2),
          "PCA_variable_contributions_percent.txt")
write_txt(data.frame(Variable = variables, cor(X)),
          "PCA_Pearson_matrix.txt")
write_txt(data.frame(Variable = variables, Center = pca$center,
                     Scale = pca$scale, pca$rotation),
          "PCA_training_parameters.txt")
saveRDS(pca, file.path(output_dir, "PCA_training_model.rds"))

# Plot functions ----------------------------------------------------------
pc_label <- function(j) sprintf("PC%d (%.2f%%)", j, explained[j])
pt_to_mm <- function(pt) pt / (72.27 / 25.4)

theme_pca <- function() {
  theme_gray(base_size = font_base, base_family = font_family) +
    theme(
      plot.title = element_blank(),
      axis.title = element_text(size = font_axis_title, colour = "black"),
      axis.text = element_text(size = font_axis_numbers, colour = "black"),
      axis.ticks = element_line(colour = "black", linewidth = axis_line_width),
      panel.grid.major = element_line(colour = "white", linewidth = 0.5),
      panel.grid.minor = element_line(colour = "white", linewidth = 0.25),
      legend.title = element_text(size = font_legend_title),
      legend.text = element_text(size = font_legend_numbers),
      legend.position = "right",
      plot.tag = element_text(size = font_axis_title, family = font_family),
      plot.margin = margin(10, 12, 10, 10, unit = "pt")
    )
}

correlation_scale <- function() {
  scale_colour_gradientn(
    name = "Correlation", colours = palette_colors,
    limits = c(0, 1), breaks = seq(0, 1, 0.25), na.value = "grey70",
    guide = guide_colourbar(title.position = "top",
                            barheight = grid::unit(36, "mm"),
                            barwidth = grid::unit(4.5, "mm"))
  )
}

zero_lines <- function() {
  list(
    geom_hline(yintercept = 0, linetype = "dashed",
               colour = "#555555", linewidth = 0.50),
    geom_vline(xintercept = 0, linetype = "dashed",
               colour = "#555555", linewidth = 0.50)
  )
}

variable_arrows <- function(d) {
  geom_segment(data = d,
    aes(x = 0, y = 0, xend = x, yend = y, colour = Correlation),
    inherit.aes = FALSE, linewidth = arrow_width,
    arrow = grid::arrow(length = grid::unit(2.7, "mm"), type = "closed"))
}

variable_labels <- function(d) {
  geom_text_repel(data = d, aes(x = x, y = y, label = Variable),
    inherit.aes = FALSE, colour = "black", family = font_family,
    size = pt_to_mm(font_variable_labels), seed = label_seed,
    box.padding = 0.4, point.padding = 0.25, force = 2,
    max.overlaps = Inf, min.segment.length = 0,
    segment.color = "grey45", segment.size = 0.3,
    max.time = 4, max.iter = 30000)
}

# Figure 6a: circle of variable correlations -----------------------------
theta <- seq(0, 2 * pi, length.out = 721)
circle <- data.frame(x = cos(theta), y = sin(theta))

p_variables <- ggplot(var_plot, aes(x, y)) +
  geom_path(data = circle, linewidth = 0.55, colour = "#888888") +
  zero_lines() +
  variable_arrows(var_plot) +
  geom_point(aes(colour = Correlation), size = point_size) +
  variable_labels(var_plot) +
  correlation_scale() +
  scale_x_continuous(breaks = seq(-1, 1, 0.5)) +
  scale_y_continuous(breaks = seq(-1, 1, 0.5)) +
  coord_fixed(xlim = c(-1.25, 1.25), ylim = c(-1.25, 1.25)) +
  labs(x = pc_label(axes[1]), y = pc_label(axes[2]), title = NULL) +
  theme_pca()

# Figure of the 42 individuals --------------------------------------------
pad_limits <- function(z, f = 0.12) {
  r <- range(z, finite = TRUE)
  r + c(-1, 1) * f * diff(r)
}
x_limits <- pad_limits(ind_plot$x)
y_limits <- pad_limits(ind_plot$y)

p_individuals <- ggplot(ind_plot, aes(x, y)) +
  zero_lines() +
  geom_point(aes(colour = Correlation), size = point_size) +
  geom_text_repel(aes(label = Point_ID),
    colour = "black", family = font_family,
    size = pt_to_mm(font_point_labels), seed = label_seed,
    box.padding = 0.25, point.padding = 0.18,
    force = 1.5, max.overlaps = Inf, min.segment.length = 0,
    segment.color = "grey50", segment.size = 0.25,
    max.time = 4, max.iter = 30000) +
  correlation_scale() +
  coord_fixed(xlim = x_limits, ylim = y_limits) +
  labs(x = pc_label(axes[1]), y = pc_label(axes[2]), title = NULL) +
  theme_pca()

# Figure 6b: correlation biplot -------------------------------------------
# Use standardized component scores (score / component SD) together
# with the exact variable-PC correlation coordinates. Their product
# reconstructs the standardized data in the chosen two-PC plane.
# The individuals-only graph and exported score table retain raw scores.
ind_biplot <- transform(ind_plot,
                        x = x / pca$sdev[axes[1]],
                        y = y / pca$sdev[axes[2]])

p_biplot <- ggplot(ind_biplot, aes(x, y)) +
  zero_lines() +
  geom_point(shape = 21, size = point_size,
             colour = biplot_point_color, fill = biplot_point_fill,
             stroke = 0.55, alpha = 0.65) +
  variable_arrows(var_plot) +
  variable_labels(var_plot) +
  correlation_scale() +
  coord_fixed(xlim = pad_limits(ind_biplot$x),
              ylim = pad_limits(ind_biplot$y)) +
  labs(x = pc_label(axes[1]), y = pc_label(axes[2]), title = NULL) +
  theme_pca()

# Manuscript Figure 6: panels (a) and (b), shared variable legend -----------
figure6 <- (p_variables + p_biplot +
            plot_layout(widths = c(1, 1.65), guides = "collect") +
            plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")) &
  theme(legend.position = "right")

print(p_variables)
print(p_individuals)
print(p_biplot)
print(figure6)

# Export TIFF, 600 dpi, without compression -------------------------------
save_tiff <- function(p, file, width, height) {
  ggsave(file.path(output_dir, file), plot = p, device = "tiff",
         width = width, height = height, units = "cm", dpi = resolution,
         compression = figure_compression, bg = "white")
}
save_tiff(p_variables, "Figure_6a_PCA_variables.tif", 17, 15)
save_tiff(p_biplot, "Figure_6b_PCA_biplot.tif", 20, 15)
save_tiff(figure6, "Figure_6_PCA.tif", 30, 13)
save_tiff(p_individuals, "PCA_individuals.tif", 24, 8.8)
capture.output(sessionInfo(), file = file.path(output_dir, "R_session_info.txt"))
message("All results saved in: ", output_dir)

# Important: this exploratory PCA includes the measured responses.
# For principal-component regression, fit a separate PCA containing ONLY
# predictor variables in the training set before projecting test points.
