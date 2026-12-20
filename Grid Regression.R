# Install packages --------------------------------------------------------
# install.packages(c("ggplot2", "readxl", "patchwork"))
# Install packages --------------------------------------------------------
# install.packages(c("ggplot2", "readxl", "patchwork"))

# Packages ----------------------------------------------------------------
library(ggplot2)
library(readxl)
library(patchwork)

# Select the input file ---------------------------------------------------
# Select Validation_UAVxSENTINEL_Figure 7.txt (tab-delimited) or an Excel copy.
message("Select the TXT or Excel file with the paired UAV and Sentinel-2 data.")
input_file <- normalizePath(file.choose(), winslash = "/", mustWork = TRUE)

# Save the results next to the selected data file.
output_dir <- file.path(dirname(input_file), "Results_UAV_Sentinel2")
message("Selected data: ", input_file)
message("Output directory: ", output_dir)

# Analysis settings -------------------------------------------------------
options(digits = 16, scipen = 999)
excel_sheet <- 1
confidence_level <- 0.95
variables <- c("SAVI", "LAI", "MPRI")
save_individual <- FALSE   # TRUE also exports one TIFF for each index.
panel_labels <- c(SAVI = "a)", LAI = "b)", MPRI = "c)")

# Sensor names. UAV is the reference axis (x); Sentinel-2 is the response (y).
# The tags are matched against the cleaned column names, e.g.
# "SAVI Sentinel-2/MSI" -> "savisentinel2msi" and "MPRI  UAV" -> "mpriuav".
reference_tag <- "uav"
response_tag <- "sentinel2"
reference_label <- "UAV"
response_label <- "Sentinel-2/MSI"

# Figure settings ---------------------------------------------------------
font_family <- "serif"     # e.g. "sans" or "Times New Roman" on Windows
font_base <- 18
font_axis_title <- 18
font_axis_numbers <- 16
font_metrics <- 16
font_metric_heading <- 16
font_legend <- 16
font_panel_label <- 16
panel_label_x <- 0.04      # Position within each panel (0 to 1).
panel_label_y <- 1.00

point_size <- 1.65
point_alpha <- 0.60        # Only 60 points per index, so less transparency.
point_shapes <- c(SAVI = 16, LAI = 15, MPRI = 17)
fit_line_width <- 1.05
ci_alpha <- 0.28
identity_colour <- "#333333"
identity_linetype <- "dashed"
identity_line_width <- 0.65
variable_colours <- c(SAVI = "#137B4D", LAI = "#C63D3D", MPRI = "#236DA5")

combined_width <- 26.5     # cm
combined_height <- 17.5    # cm
panels_width <- 26         # cm; 2 x 2 grid
panels_height <- 29        # cm
individual_width <- 15.5   # cm
individual_height <- 20    # cm
resolution <- 600
figure_compression <- "none"

# Import and organize the data --------------------------------------------
file_type <- tolower(tools::file_ext(input_file))

if (file_type %in% c("xlsx", "xls")) {
  raw_data <- as.data.frame(
    readxl::read_excel(input_file, sheet = excel_sheet, .name_repair = "minimal"),
    check.names = FALSE
  )
} else if (file_type %in% c("txt", "tsv")) {
  raw_data <- read.table(input_file, h = TRUE, sep = "\t",
                         fileEncoding = "UTF-8-BOM", check.names = FALSE,
                         stringsAsFactors = FALSE, colClasses = "character",
                         na.strings = c("", "NA"), comment.char = "")
} else {
  stop("Select an Excel workbook (.xlsx/.xls) or a tab-delimited TXT file.")
}

# Clean headers: lower case, letters and digits only (removes spaces, "-", "/").
# Empty separator columns in an Excel file are ignored.
clean_header <- function(x) gsub("[^a-z0-9]", "", tolower(trimws(x)))
headers <- clean_header(names(raw_data))

if (nrow(raw_data) < 3L) {
  stop("At least three paired observations are required.")
}

# The file has no Point_ID column, so the row number is used as the ID.
id_column <- which(headers == "pointid")
if (length(id_column) > 1L) stop("More than one Point_ID column was found.")
point_id <- if (length(id_column) == 1L) {
  trimws(as.character(raw_data[[id_column]]))
} else {
  as.character(seq_len(nrow(raw_data)))
}
if (anyNA(point_id) || any(!nzchar(point_id)) || anyDuplicated(point_id)) {
  stop("Point_ID must be present and unique.")
}

get_numeric <- function(variable, sensor_tag) {
  column <- which(startsWith(headers, clean_header(variable)) &
                    grepl(sensor_tag, headers, fixed = TRUE))
  if (length(column) != 1L) {
    stop("Expected exactly one column for ", variable, " (", sensor_tag,
         "). Found: ", length(column), ".")
  }
  value <- raw_data[[column]]
  if (!is.numeric(value)) {
    # Allow either decimal points or decimal commas, without thousands separators.
    value <- suppressWarnings(as.numeric(sub(",", ".", trimws(as.character(value)),
                                             fixed = TRUE)))
  }
  bad <- which(!is.finite(value))
  if (length(bad)) {
    stop(names(raw_data)[column], ": missing or invalid values at Point_ID ",
         paste(head(point_id[bad], 15L), collapse = ", "),
         if (length(bad) > 15L) " ..." else "")
  }
  as.numeric(value)
}

organized_data <- data.frame(Point_ID = point_id, stringsAsFactors = FALSE)
for (variable in variables) {
  organized_data[[paste0(variable, "_UAV")]] <- get_numeric(variable, reference_tag)
  organized_data[[paste0(variable, "_Sentinel2")]] <- get_numeric(variable, response_tag)
}

# One paired row per index and sampling point.
pairs <- do.call(rbind, lapply(variables, function(variable) {
  data.frame(
    Point_ID = organized_data$Point_ID,
    Variable = variable,
    UAV = organized_data[[paste0(variable, "_UAV")]],
    Sentinel2 = organized_data[[paste0(variable, "_Sentinel2")]]
  )
}))
pairs$Variable <- factor(pairs$Variable, levels = variables)
row.names(pairs) <- NULL

message("Number of paired observations per index: ", nrow(organized_data))

# Linear regression models ------------------------------------------------
# UAV is the comparison reference (x), not an assumed error-free sensor.
# Sentinel-2 is the response (y). Values are kept in their original units.
# Each regression has a freely estimated intercept: y = intercept + slope*x.
# All supplied pairs are retained.
data_by_variable <- setNames(lapply(variables, function(variable) {
  d <- pairs[pairs$Variable == variable, , drop = FALSE]
  if (length(unique(d$UAV)) < 2L || length(unique(d$Sentinel2)) < 2L) {
    stop(variable, ": both sensor columns must contain varying values.")
  }
  d
}), variables)

models <- lapply(data_by_variable, function(d) {
  lm(Sentinel2 ~ UAV, data = d, na.action = na.fail)
})

# Warn when Sentinel-2 = UAV + constant (residuals ~ 0). In that case the
# fit is exact, R2 = 1, the confidence band has no width and the p-values
# from summary() are not meaningful.
for (variable in variables) {
  if (sd(residuals(models[[variable]])) < 1e-8) {
    warning(variable, ": Sentinel-2 and UAV differ by a constant for every ",
            "point (exact linear fit). Check the input data.", call. = FALSE)
  }
}

# Validation metrics ------------------------------------------------------
# Paired error = Sentinel-2 - UAV.
# RMSE, MAE and ME use the original paired differences, not fitted residuals.
# RME (%) = 100 * ME / mean(UAV): signed relative mean error.
# RMSE_fit measures deviations from the fitted regression.
# R2_fit is the centered R-squared of the regression with an intercept.
# R2_1to1 = 1 - SSE_pair/SST_reference; it may be negative.
relative_error <- function(error, reference_mean) {
  if (abs(reference_mean) <= sqrt(.Machine$double.eps)) return(NA_real_)
  100 * error / reference_mean
}

calculate_metrics <- function(variable) {
  d <- data_by_variable[[variable]]
  model <- models[[variable]]
  sm <- suppressWarnings(summary(model))
  x <- d$UAV
  y <- d$Sentinel2
  error <- y - x
  n <- length(error)
  bias <- mean(error)
  rmse <- sqrt(mean(error^2))
  bias_se <- sd(error) / sqrt(n)
  t_value <- qt((1 + confidence_level) / 2, df = n - 1L)
  
  data.frame(
    Variable = variable,
    N = n,
    Intercept = unname(coef(model)[1]),
    Slope = unname(coef(model)[2]),
    R2_fit = sm$r.squared,
    R2_1to1 = 1 - sum(error^2) / sum((x - mean(x))^2),
    RMSE = rmse,
    MAE = mean(abs(error)),
    ME = bias,
    RME_pct = relative_error(bias, mean(x)),
    RMSE_fit = sqrt(mean(residuals(model)^2)),
    NRMSE_pct = relative_error(rmse, abs(mean(x))),
    Pearson_r = cor(x, y),
    SD_paired_error = sd(error),
    ME_CI_lower = bias - t_value * bias_se,
    ME_CI_upper = bias + t_value * bias_se,
    Mean_UAV = mean(x),
    Mean_Sentinel2 = mean(y)
  )
}

metrics <- do.call(rbind, lapply(variables, calculate_metrics))
row.names(metrics) <- NULL
print(metrics, row.names = FALSE)

# Regression coefficients and uncertainty ---------------------------------
coefficients <- do.call(rbind, lapply(variables, function(variable) {
  model <- models[[variable]]
  sm <- suppressWarnings(summary(model))$coefficients
  ci <- confint(model, level = confidence_level)
  data.frame(
    Variable = variable,
    Term = rownames(sm),
    Estimate = sm[, 1],
    SE = sm[, 2],
    t_value = sm[, 3],
    p_value = sm[, 4],
    CI_lower = ci[, 1],
    CI_upper = ci[, 2],
    row.names = NULL
  )
}))

# Store the original paired errors and the diagnostic fitted values.
paired_results <- do.call(rbind, lapply(variables, function(variable) {
  d <- data_by_variable[[variable]]
  model <- models[[variable]]
  d$Paired_error <- d$Sentinel2 - d$UAV
  d$Absolute_paired_error <- abs(d$Paired_error)
  d$Fitted_Sentinel2 <- unname(fitted(model))
  d$Regression_residual <- unname(residuals(model))
  d
}))
row.names(paired_results) <- NULL

# Calculate the plotted lines and confidence bands from the same models.
# Also export conditional prediction intervals for a new Sentinel-2 value
# at each UAV grid value. These are nominal OLS intervals and do not
# incorporate spatial dependence or separate instrumental errors.
curves <- do.call(rbind, lapply(variables, function(variable) {
  d <- data_by_variable[[variable]]
  new_data <- data.frame(UAV = seq(min(d$UAV), max(d$UAV), length.out = 250L))
  ci <- predict(models[[variable]], newdata = new_data,
                interval = "confidence", level = confidence_level)
  pi <- predict(models[[variable]], newdata = new_data,
                interval = "prediction", level = confidence_level)
  data.frame(
    Variable = variable,
    UAV = new_data$UAV,
    Fitted = ci[, "fit"],
    CI_lower = ci[, "lwr"],
    CI_upper = ci[, "upr"],
    PI_lower = pi[, "lwr"],
    PI_upper = pi[, "upr"],
    row.names = NULL
  )
}))
curves$Variable <- factor(curves$Variable, levels = variables)

# Graphical presentation --------------------------------------------------
pt_to_mm <- function(pt) pt / (72.27 / 25.4)

theme_validation <- function() {
  theme_gray(base_size = font_base, base_family = font_family) +
    theme(
      plot.title = element_blank(),
      axis.title = element_text(size = font_axis_title, colour = "black"),
      axis.text = element_text(size = font_axis_numbers, colour = "black"),
      axis.ticks = element_line(colour = "grey25", linewidth = 0.35),
      panel.background = element_rect(fill = "#EBEBEB", colour = NA),
      panel.grid.major = element_line(colour = "white", linewidth = 0.55),
      panel.grid.minor = element_line(colour = "white", linewidth = 0.25),
      plot.background = element_rect(fill = "white", colour = NA),
      legend.position = "none",
      plot.margin = margin(8, 8, 8, 8, unit = "pt")
    )
}

# Use the same range on the two axes, so the 1:1 line has a 45-degree angle.
# In the combined plot the scale is shared by all three indices.
# The detailed panels use their own ranges, preserving every observation.
regression_plot <- function(selected_variables, panel_label = NULL) {
  d <- pairs[pairs$Variable %in% selected_variables, , drop = FALSE]
  f <- curves[curves$Variable %in% selected_variables, , drop = FALSE]
  limits <- range(c(d$UAV, d$Sentinel2, f$CI_lower, f$CI_upper))
  limits <- limits + c(-1, 1) * diff(limits) * 0.045
  ticks <- pretty(limits, n = 5)
  axis_suffix <- if (length(selected_variables) > 1L) {
    " (index value)"
  } else {
    paste0(" ", selected_variables)
  }
  
  p <- ggplot() +
    geom_ribbon(data = f,
                aes(x = UAV, ymin = CI_lower, ymax = CI_upper,
                    fill = Variable, group = Variable),
                alpha = ci_alpha, colour = NA) +
    geom_abline(intercept = 0, slope = 1, colour = identity_colour,
                linetype = identity_linetype, linewidth = identity_line_width) +
    geom_point(data = d, aes(x = UAV, y = Sentinel2,
                             colour = Variable, shape = Variable),
               size = point_size, alpha = point_alpha) +
    geom_line(data = f, aes(x = UAV, y = Fitted,
                            colour = Variable, group = Variable),
              linewidth = fit_line_width) +
    scale_colour_manual(values = variable_colours) +
    scale_fill_manual(values = variable_colours) +
    scale_shape_manual(values = point_shapes) +
    scale_x_continuous(
      breaks = ticks,
      labels = function(x) sprintf("%.2f", x),
      expand = expansion(mult = 0)
    ) +
    scale_y_continuous(
      breaks = ticks,
      labels = function(x) sprintf("%.2f", x),
      expand = expansion(mult = 0)
    ) +
    coord_fixed(ratio = 1, xlim = limits, ylim = limits, expand = FALSE) +
    labs(x = paste0(reference_label, axis_suffix),
         y = paste0(response_label, axis_suffix)) +
    theme_validation()
  if (!is.null(panel_label)) {
    p <- p + annotate("text",
                      x = limits[1] + panel_label_x * diff(limits),
                      y = limits[1] + panel_label_y * diff(limits),
                      label = panel_label, hjust = 0, vjust = 1,
                      family = font_family, fontface = "bold",
                      colour = "black", size = pt_to_mm(font_panel_label))
  }
  p
}

# Keep the metrics inside the exported figure, alongside each colored fit.
metric_text <- function(m) {
  equation <- sprintf("y = %.5f x %s %.5f",
                      m$Slope, ifelse(m$Intercept < 0, "-", "+"),
                      abs(m$Intercept))
  paste(
    equation,
    sprintf("R\u00b2 (fit) = %.4f  |  R\u00b2 (1:1) = %.4f", m$R2_fit, m$R2_1to1),
    sprintf("RMSE = %.5f  |  RMSE (fit) = %.5f", m$RMSE, m$RMSE_fit),
    sprintf("MAE = %.5f  |  ME = %.5f", m$MAE, m$ME),
    sprintf("RME = %.2f%%", m$RME_pct),
    sep = "\n"
  )
}

metric_panel <- function(m, show_keys = TRUE) {
  d <- m
  n <- nrow(d)
  d$Variable <- factor(d$Variable, levels = variables)
  d$Heading <- paste0(as.character(d$Variable), "  (n = ", d$N, ")")
  d$Label <- vapply(seq_len(n), function(i) metric_text(d[i, ]), character(1))
  if (n == 1L) {
    d$Top <- 0.95
    d$Body <- 0.80
    key_y <- 0.09
    band_y <- 0.20
  } else {
    d$Top <- 0.95 - (seq_len(n) - 1L) * 0.285
    d$Body <- d$Top - 0.06
    key_y <- 0.045
    band_y <- 0.095
  }
  
  p <- ggplot(d) +
    geom_segment(aes(x = 0.025, xend = 0.11, y = Top, yend = Top,
                     colour = Variable), linewidth = fit_line_width) +
    geom_text(aes(x = 0.14, y = Top, label = Heading, colour = Variable),
              hjust = 0, family = font_family, fontface = "bold",
              size = pt_to_mm(font_metric_heading)) +
    geom_text(aes(x = 0.025, y = Body, label = Label), hjust = 0, vjust = 1,
              family = font_family, size = pt_to_mm(font_metrics),
              lineheight = 1.12, colour = "#222222")
  if (show_keys) {
    p <- p +
      annotate("segment", x = 0.025, xend = 0.11, y = key_y, yend = key_y,
               colour = identity_colour, linetype = identity_linetype,
               linewidth = identity_line_width) +
      annotate("text", x = 0.14, y = key_y, label = "1:1 reference", hjust = 0,
               family = font_family, size = pt_to_mm(font_legend)) +
      annotate("rect", xmin = 0.025, xmax = 0.11,
               ymin = band_y - 0.011, ymax = band_y + 0.011,
               fill = "grey45", alpha = ci_alpha) +
      annotate("text", x = 0.14, y = band_y,
               label = paste0(round(100 * confidence_level), "% confidence interval"),
               hjust = 0, family = font_family, size = pt_to_mm(font_legend))
  }
  p +
    scale_colour_manual(values = variable_colours, guide = "none") +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
    theme_void(base_size = font_base, base_family = font_family) +
    theme(plot.background = element_rect(fill = "white", colour = NA),
          plot.margin = margin(8, 8, 8, 8, unit = "pt"))
}

# Common legend in the lower-right (4th) cell of the 2 x 2 grid.
# Set use_legend_cell <- FALSE to leave that cell empty instead.
use_legend_cell <- TRUE

shared_legend <- function() {
  d <- data.frame(Variable = factor(variables, levels = variables),
                  y = c(0.67, 0.585, 0.50))
  ggplot(d) +
    geom_segment(aes(x = 0.20, xend = 0.31, y = y, yend = y,
                     colour = Variable), linewidth = fit_line_width) +
    geom_point(aes(x = 0.255, y = y, colour = Variable, shape = Variable),
               size = point_size + 0.5) +
    geom_text(aes(x = 0.35, y = y, label = Variable, colour = Variable),
              hjust = 0, family = font_family, fontface = "bold",
              size = pt_to_mm(font_metric_heading)) +
    annotate("rect", xmin = 0.20, xmax = 0.31, ymin = 0.407, ymax = 0.423,
             fill = "grey45", alpha = ci_alpha) +
    annotate("text", x = 0.35, y = 0.415,
             label = paste0(round(100 * confidence_level), "% confidence interval"),
             hjust = 0, family = font_family, size = pt_to_mm(font_legend)) +
    annotate("segment", x = 0.20, xend = 0.31, y = 0.33, yend = 0.33,
             colour = identity_colour, linetype = identity_linetype,
             linewidth = identity_line_width) +
    annotate("text", x = 0.35, y = 0.33, label = "1:1 reference",
             hjust = 0, family = font_family, size = pt_to_mm(font_legend)) +
    scale_colour_manual(values = variable_colours, guide = "none") +
    scale_shape_manual(values = point_shapes, guide = "none") +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
    theme_void(base_size = font_base, base_family = font_family) +
    theme(plot.background = element_rect(fill = "white", colour = NA),
          plot.margin = margin(8, 8, 8, 8, unit = "pt"))
}

# Combined figure: three linear regression curves on the same axes.
p_combined <- regression_plot(variables) + metric_panel(metrics) +
  plot_layout(widths = c(1.5, 1))

# Individual figures: each index has its own axis ranges.
make_individual <- function(variable, show_keys = TRUE, panel_label = NULL) {
  regression_plot(variable, panel_label = panel_label) /
    metric_panel(metrics[metrics$Variable == variable, , drop = FALSE],
                 show_keys = show_keys) +
    plot_layout(heights = if (show_keys) c(2.5, 1.6) else c(3, 1.5))
}
individual_plots <- setNames(lapply(variables, make_individual), variables)

# Arrange the individual graphs in a 2 x 2 grid:
# a) SAVI          b) LAI
# c) MPRI          Common legend (or empty)
grid_plots <- lapply(variables, function(variable) {
  make_individual(variable, show_keys = FALSE,
                  panel_label = unname(panel_labels[variable]))
})
fourth_cell <- if (use_legend_cell) shared_legend() else plot_spacer()
p_panels <- wrap_plots(c(grid_plots, list(fourth_cell)),
                       ncol = 2, nrow = 2, byrow = TRUE)

# Export results ----------------------------------------------------------
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
}
if (!dir.exists(output_dir)) stop("Could not create: ", output_dir)

save_txt <- function(d, filename) {
  write.table(d, file.path(output_dir, filename), sep = "\t",
              row.names = FALSE, quote = FALSE, na = "NA", fileEncoding = "UTF-8")
}
save_txt(organized_data, "Organized_sensor_data.txt")
save_txt(metrics, "Validation_metrics.txt")
save_txt(coefficients, "Regression_coefficients.txt")
save_txt(paired_results, "Paired_values_and_errors.txt")
save_txt(curves, "Regression_intervals.txt")

notes <- c(
  "Sensor comparison: UAV (reference axis) vs. Sentinel-2/MSI.",
  paste("Input:", basename(input_file)),
  paste("Pairs per index:", nrow(organized_data)),
  "All supplied observations were retained.",
  "OLS with a freely estimated intercept, separately for SAVI, LAI and MPRI.",
  "Paired error = Sentinel-2 - UAV.",
  "RMSE = sqrt(mean(paired error^2)); MAE = mean(abs(paired error)).",
  "ME = mean(paired error); RME (%) = 100*ME/mean(UAV).",
  "RMSE_fit = sqrt(mean(regression residual^2)).",
  "R2_fit = the centered coefficient of determination of the OLS fit.",
  "R2_1to1 = 1 - sum(paired error^2)/sum((UAV - mean(UAV))^2).",
  "The sensors are compared for consistency; UAV is not assumed to be ground truth.",
  paste("Nominal confidence level:", confidence_level),
  "Shaded bands are confidence intervals for the mean OLS relation.",
  "Prediction intervals are exported separately and describe a new response conditional on x.",
  "Intervals assume independent errors and the conventional linear model assumptions.",
  "Spatial dependence and separate sensor measurement uncertainties are not estimated."
)
writeLines(notes, file.path(output_dir, "Analysis_notes.txt"), useBytes = TRUE)

save_tif <- function(plot, filename, width, height) {
  grDevices::tiff(file.path(output_dir, filename),
                  width = width, height = height, units = "cm",
                  res = resolution, compression = figure_compression,
                  bg = "white")
  on.exit(grDevices::dev.off(), add = TRUE)
  print(plot)
}

save_tif(p_combined, "UAV_Sentinel2_validation_combined.tif", combined_width,
         combined_height)
save_tif(p_panels, "UAV_Sentinel2_validation_panels.tif", panels_width,
         panels_height)

if (save_individual) {
  for (variable in variables) {
    save_tif(individual_plots[[variable]], paste0(variable, "_validation.tif"),
             individual_width, individual_height)
  }
}

# Display the 2 x 2 grid in the RStudio Plots pane.
print(p_panels)
message("All results saved in: ", output_dir)