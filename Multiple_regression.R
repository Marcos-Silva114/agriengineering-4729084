# Install packages --------------------------------------------------------
# install.packages("ggplot2")

# Packages ----------------------------------------------------------------
library(ggplot2)

# Select the input file ---------------------------------------------------
# Select PCA_42.txt (the 42 training points) in the file chooser.
message("Select the TXT file containing the 42 training points.")
input_file <- normalizePath(file.choose(), winslash = "/", mustWork = TRUE)

# Save all results in a Results subfolder next to the selected file.
output_dir <- file.path(dirname(input_file), "Results")
message("Selected data: ", input_file)
message("Output directory: ", output_dir)

# Analysis ----------------------------------------------------------------
options(digits = 15, scipen = 999)
data <- read.table(input_file, h = TRUE, sep = "\t", dec = ".",
                   encoding = "UTF-8", check.names = FALSE)

required <- c("Point_ID", "Chlorophyll", "Yield",
              "Red", "Green", "MPRI", "SAVI")
stopifnot(nrow(data) == 42L, all(required %in% names(data)),
          !anyNA(data$Point_ID), !anyDuplicated(data$Point_ID))
stopifnot(all(vapply(data[required[-1]], is.numeric, logical(1))),
          all(is.finite(as.matrix(data[required[-1]]))))

confidence_level <- 0.95

# Figure settings ---------------------------------------------------------
font_family <- "serif"
font_base <- 18
font_axis_title <- 18
font_axis_numbers <- 18
font_metrics <- 16
font_legend <- 18
point_size <- 3.5
point_stroke <- 0.80
line_width <- 0.90
point_colour <- "#174A73"
point_fill <- "#2C7FB8"
fit_colour <- "#008653"
identity_colour <- "#E66101"
ci_colour <- "#8CD6B0"
ci_alpha <- 0.80
figure_width <- 16.5       # cm
figure_height <- 18       # cm
resolution <- 600
figure_compression <- "none"

# Multiple linear regression models --------------------------------------
# Both models are fitted using the 42 training observations only.
# Preserve the variables identified by the training-data PCA.
# The intercept is estimated (not constrained to zero).
# Predictor scales are kept exactly as supplied in the spreadsheet.
model_chlorophyll <- lm(Chlorophyll ~ Red + Green,
                        data = data, na.action = na.fail)
model_yield <- lm(Yield ~ MPRI + SAVI,
                  data = data, na.action = na.fail)

models <- list(Chlorophyll = model_chlorophyll,
               Yield = model_yield)
predictors <- list(Chlorophyll = c("Red", "Green"),
                   Yield = c("MPRI", "SAVI"))

stopifnot(all(vapply(models, nobs, numeric(1)) == 42),
          all(vapply(models, function(m) {
            m$rank == 3L && df.residual(m) == 39L && all(is.finite(coef(m)))
          }, logical(1))))

# Display the regression equations and lm summaries.
equation <- function(model, response) {
  b <- coef(model)
  segments <- sprintf("%+.12g * %s", b[-1], names(b)[-1])
  paste(response, "=", format(b[1], digits = 15, scientific = FALSE),
        paste(segments, collapse = " "))
}
equations <- data.frame(
  Model = names(models),
  Equation = vapply(names(models), function(name) {
    equation(models[[name]], name)
  }, character(1)))
print(equations, row.names = FALSE)
summary(model_chlorophyll)
summary(model_yield)

# Training model performance ---------------------------------------------
# These statistics measure in-sample goodness of fit, not validation.
# Error = fitted - observed: positive indicates overestimation.
# R2 uses the variation around the observed sample mean.
model_metrics <- function(model, name) {
  sm <- summary(model)
  observed <- model.response(model.frame(model))
  estimated <- fitted(model)
  error <- estimated - observed
  n <- length(observed)
  sse <- sum(error^2)
  sst <- sum((observed - mean(observed))^2)
  f <- sm$fstatistic
  data.frame(
    Model = name,
    Dataset = "Training",
    N = n,
    Predictors = model$rank - 1L,
    R2 = 1 - sse / sst,
    Adjusted_R2 = sm$adj.r.squared,
    RMSE = sqrt(mean(error^2)),
    MAE = mean(abs(error)),
    ME = mean(error),
    Residual_SE = sm$sigma,
    F = unname(f["value"]),
    DF_model = unname(f["numdf"]),
    DF_residual = unname(f["dendf"]),
    p_value = pf(f["value"], f["numdf"], f["dendf"], lower.tail = FALSE),
    Mean_observed = mean(observed),
    Baseline_RMSE = sqrt(mean((observed - mean(observed))^2)),
    Baseline_MAE = mean(abs(observed - mean(observed)))
  )
}
metrics <- do.call(rbind, lapply(names(models), function(name) {
  model_metrics(models[[name]], name)
}))

# Overall ANOVA: regression, residual and total ----------------------------
# The F-test compares the full model against the intercept-only model.
anova_model <- function(model, name) {
  observed <- model.response(model.frame(model))
  ss_total <- sum((observed - mean(observed))^2)
  ss_residual <- sum(residuals(model)^2)
  ss_model <- ss_total - ss_residual
  df_model <- model$rank - 1L
  df_residual <- df.residual(model)
  ms_model <- ss_model / df_model
  ms_residual <- ss_residual / df_residual
  f <- ms_model / ms_residual
  p <- pf(f, df_model, df_residual, lower.tail = FALSE)
  data.frame(Model = name,
             Source = c("Regression", "Residual", "Total"),
             DF = c(df_model, df_residual, length(observed) - 1L),
             SS = c(ss_model, ss_residual, ss_total),
             MS = c(ms_model, ms_residual, NA_real_),
             F = c(f, NA_real_, NA_real_),
             p_value = c(p, NA_real_, NA_real_))
}
anova_models <- do.call(rbind, lapply(names(models), function(name) {
  anova_model(models[[name]], name)
}))

# Individual predictor ANOVAs --------------------------------------------
# Sequential ANOVA (Type I): depends on the order in the formula.
# Partial F-tests: each predictor is tested conditional on the other.
anova_sequential <- function(model, name) {
  a <- anova(model)
  data.frame(Model = name, Term = rownames(a),
             DF = a[["Df"]], SS = a[["Sum Sq"]], MS = a[["Mean Sq"]],
             F = a[["F value"]], p_value = a[["Pr(>F)"]])
}
anova_partial <- function(model, name) {
  a <- drop1(model, test = "F")
  a <- a[rownames(a) != "<none>", , drop = FALSE]
  data.frame(Model = name, Term = rownames(a),
             DF = a[["Df"]], SS_partial = a[["Sum of Sq"]],
             MS_partial = a[["Sum of Sq"]] / a[["Df"]],
             F = a[["F value"]], p_value = a[["Pr(>F)"]])
}
anova_terms_sequential <- do.call(rbind, lapply(names(models), function(name) {
  anova_sequential(models[[name]], name)
}))
anova_terms_partial <- do.call(rbind, lapply(names(models), function(name) {
  anova_partial(models[[name]], name)
}))

# Coefficients and 95% confidence intervals --------------------------------
coefficient_table <- function(model, name) {
  a <- coef(summary(model))
  ci <- confint(model, level = confidence_level)
  data.frame(Model = name, Term = rownames(a),
    Estimate = a[, "Estimate"], SE = a[, "Std. Error"],
    t = a[, "t value"], p_value = a[, "Pr(>|t|)"],
    CI_lower = ci[, 1], CI_upper = ci[, 2])
}
coefficients <- do.call(rbind, lapply(names(models), function(name) {
  coefficient_table(models[[name]], name)
}))

# Model diagnostics --------------------------------------------------------
# Classical inference and prediction intervals are conditional on the
# linear-model assumptions. The present file has no spatial coordinates.
# Shapiro-Wilk: residual normality.
# Studentized Breusch-Pagan / Koenker LM: constant residual variance.
# VIF: collinearity among predictors.
diagnostics <- lapply(names(models), function(name) {
  model <- models[[name]]
  v <- predictors[[name]]
  e <- residuals(model)  # observed - fitted
  sw <- shapiro.test(e)
  aux <- data[, v, drop = FALSE]
  aux$Residual_squared <- e^2
  aux_fit <- lm(reformulate(v, response = "Residual_squared"), data = aux)
  bp <- nobs(model) * summary(aux_fit)$r.squared
  vif <- diag(solve(cor(data[, v, drop = FALSE])))
  list(
    tests = data.frame(Model = name,
      Shapiro_W = unname(sw$statistic), Shapiro_p = sw$p.value,
      Koenker_LM = bp, Koenker_DF = length(v),
      Koenker_p = pchisq(bp, df = length(v), lower.tail = FALSE),
      Max_Cook_distance = max(cooks.distance(model)),
      Max_leverage = max(hatvalues(model))),
    vif = data.frame(Model = name, Predictor = v,
                     VIF = as.numeric(vif))
  )
})
diagnostic_tests <- do.call(rbind, lapply(diagnostics, function(d) d$tests))
vif_table <- do.call(rbind, lapply(diagnostics, function(d) d$vif))

# Predictions of the 42 training points ----------------------------------
# Confidence interval: expected mean response at the given predictors.
# Prediction interval: an individual future observation at those predictors.
# Neither interval establishes independent validation on the training points.
training_predictions <- do.call(rbind, lapply(names(models), function(name) {
  model <- models[[name]]
  ci <- predict(model, newdata = data, interval = "confidence",
                level = confidence_level)
  pi <- predict(model, newdata = data, interval = "prediction",
                level = confidence_level)
  observed <- data[[name]]
  data.frame(Model = name, Point_ID = data$Point_ID,
             Dataset = "Training", Observed = observed,
             Estimated = pi[, "fit"], Error = pi[, "fit"] - observed,
             Mean_lower = ci[, "lwr"], Mean_upper = ci[, "upr"],
             Prediction_lower = pi[, "lwr"], Prediction_upper = pi[, "upr"],
             Leverage = hatvalues(model),
             Cook_distance = cooks.distance(model),
             Standardized_residual_obs_minus_fit = rstandard(model))
}))

# Export all statistical tables -------------------------------------------
if (!dir.exists(output_dir)) {
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
}
if (!dir.exists(output_dir)) {
  stop("Could not create the output directory: ", output_dir)
}

write_txt <- function(x, filename) {
  write.table(x, file.path(output_dir, filename), sep = "\t",
              row.names = FALSE, quote = FALSE, na = "NA",
              fileEncoding = "UTF-8")
}
write_txt(equations, "Model_equations.txt")
write_txt(metrics, "Model_metrics_42.txt")
write_txt(anova_models, "ANOVA_models.txt")
write_txt(anova_terms_sequential, "ANOVA_terms_sequential.txt")
write_txt(anova_terms_partial, "ANOVA_terms_partial.txt")
write_txt(coefficients, "Model_coefficients.txt")
write_txt(diagnostic_tests, "Model_diagnostics.txt")
write_txt(vif_table, "Model_VIF.txt")
write_txt(training_predictions, "Training_predictions_42.txt")
saveRDS(models, file.path(output_dir, "Multiple_regression_models.rds"))

print(metrics)
print(anova_models)
print(anova_terms_partial)
print(coefficients)
print(diagnostic_tests)
print(vif_table)
capture.output({
  for (name in names(models)) {
    cat("\n", name, "\n")
    print(summary(models[[name]]))
    print(anova(models[[name]]))
    print(drop1(models[[name]], test = "F"))
  }
}, file = file.path(output_dir, "R_model_summaries.txt"))

# Observed vs fitted plots ------------------------------------------------
# The green line is a diagnostic regression of fitted values on observed
# values. Its confidence band refers to that diagnostic fit, not the
# prediction intervals of the multiple regression, which are tabulated.
theme_training <- function() {
  theme_gray(base_size = font_base, base_family = font_family) +
    theme(
      plot.title = element_blank(),
      axis.title = element_text(size = font_axis_title, colour = "black"),
      axis.text = element_text(size = font_axis_numbers, colour = "black"),
      panel.grid.major = element_line(colour = "white", linewidth = 0.5),
      panel.grid.minor = element_line(colour = "white", linewidth = 0.25),
      legend.position = "bottom", legend.title = element_blank(),
      legend.text = element_text(size = font_legend),
      legend.key.width = grid::unit(10, "mm"),
      plot.margin = margin(10, 11, 10, 10, unit = "pt")
    )
}
fmt <- function(x, digits) {
  if (abs(x) < 0.5 * 10^(-digits)) x <- 0
  sprintf(paste0("%.", digits, "f"), x)
}
plot_training <- function(name, x_label, y_label, digits) {
  pair <- training_predictions[training_predictions$Model == name, ]
  m <- metrics[metrics$Model == name, ]
  dfit <- lm(Estimated ~ Observed, data = pair)
  xy <- data.frame(Observed = seq(min(pair$Observed), max(pair$Observed),
                                 length.out = 250))
  ci <- predict(dfit, newdata = xy, interval = "confidence",
                level = confidence_level)
  xy$Fit <- ci[, "fit"]
  xy$Lower <- ci[, "lwr"]
  xy$Upper <- ci[, "upr"]
  limits <- range(c(pair$Observed, pair$Estimated))
  span <- diff(limits)
  limits <- limits + c(-0.10, 0.60) * span
  width <- diff(limits)
  identity <- data.frame(X = limits[1], Y = limits[1],
                         Xend = limits[2], Yend = limits[2])
  annotations <- c(
    paste0("Training fit (n = ", m$N, ")"),
    paste0("R\u00B2 = ", fmt(m$R2, 4)),
    paste0("Adjusted R\u00B2 = ", fmt(m$Adjusted_R2, 4)),
    paste0("RMSE = ", fmt(m$RMSE, digits)),
    paste0("MAE = ", fmt(m$MAE, digits)),
    paste0("ME = ", fmt(m$ME, digits)),
    paste0("F(", m$DF_model, ", ", m$DF_residual, ") = ",
           fmt(m$F, 4), "; p = ", fmt(m$p_value, 4))
  )
  ggplot(pair, aes(Observed, Estimated)) +
    geom_ribbon(data = xy,
      aes(x = Observed, ymin = Lower, ymax = Upper,
          fill = "95% CI of fit"), inherit.aes = FALSE, alpha = ci_alpha) +
    geom_segment(data = identity,
      aes(x = X, y = Y, xend = Xend, yend = Yend,
          colour = "1:1 line", linetype = "1:1 line"),
      inherit.aes = FALSE, linewidth = line_width) +
    geom_line(data = xy, aes(x = Observed, y = Fit,
              colour = "Linear fit", linetype = "Linear fit"),
              inherit.aes = FALSE, linewidth = line_width) +
    geom_point(shape = 21, size = point_size, stroke = point_stroke,
               colour = point_colour, fill = point_fill) +
    annotate("text", x = limits[1] + 0.035 * width,
             y = limits[2] - (0.033 + 0.041 * (0:6)) * width,
             label = annotations, hjust = 0, vjust = 1,
             family = font_family,
             size = font_metrics / (72.27 / 25.4), colour = "black") +
    scale_colour_manual(name = NULL,
                         values = c("1:1 line" = identity_colour,
                                    "Linear fit" = fit_colour),
                         breaks = c("1:1 line", "Linear fit")) +
    scale_linetype_manual(name = NULL,
                           values = c("1:1 line" = "dashed",
                                      "Linear fit" = "solid"),
                           breaks = c("1:1 line", "Linear fit")) +
    scale_fill_manual(name = NULL, values = c("95% CI of fit" = ci_colour)) +
    guides(colour = guide_legend(order = 1),
           linetype = guide_legend(order = 1),
           fill = guide_legend(order = 2)) +
    scale_x_continuous(breaks = pretty(limits, n = 6)) +
    scale_y_continuous(breaks = pretty(limits, n = 6)) +
    coord_fixed(ratio = 1, xlim = limits, ylim = limits, expand = FALSE) +
    labs(x = x_label, y = y_label) +
    theme_training()
}
plot_chlorophyll <- plot_training(
  "Chlorophyll", "Observed chlorophyll index (FCI)",
  "Fitted chlorophyll index (FCI)", 4)

# Numeric yield scale preserved; kg/ha label assumes original field units.
plot_yield <- plot_training(
  "Yield", expression(paste("Observed soybean yield (kg ", plain(ha)^{-1}, ")")),
  expression(paste("Fitted soybean yield (kg ", plain(ha)^{-1}, ")")), 2)

print(plot_chlorophyll)
print(plot_yield)

# Export TIFF at 600 dpi, without compression ------------------------------
save_tiff <- function(plot, filename) {
  ggsave(file.path(output_dir, filename), plot = plot, device = "tiff",
         width = figure_width, height = figure_height, units = "cm",
         dpi = resolution, compression = figure_compression, bg = "white")
}
save_tiff(plot_chlorophyll, "Training_Chlorophyll_fit.tif")
save_tiff(plot_yield, "Training_Yield_fit.tif")
capture.output(sessionInfo(), file = file.path(output_dir, "R_session_info.txt"))
message("All results saved in: ", output_dir)

# End of training-only analysis.
# When the 18 test predictors are available, use predict() with the saved
# models; do not refit or select predictors using those test observations.
