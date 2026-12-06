# Generalised linear models for plot-level diversity.

#' Scale predictors to mean 0 and standard deviation 1.
#'
#' Coefficients fitted on the scaled data are effects per one standard
#' deviation of the predictor, which makes them comparable across variables
#' measured in different units.
#'
#' @param data Data frame.
#' @param predictors Numeric columns to scale.
#' @return `data` with the predictor columns replaced by z-scores.
standardise_predictors <- function(data, predictors) {
  data[predictors] <- lapply(data[predictors], function(x) as.numeric(scale(x)))
  data
}

#' Pearson dispersion statistic of a GLM.
#'
#' Sum of squared Pearson residuals divided by the residual degrees of
#' freedom. For a Poisson model a value near 1 is expected; values well
#' above 1 indicate overdispersion.
#'
#' @param model A fitted `glm`.
#' @return A single number.
dispersion_statistic <- function(model) {
  sum(stats::residuals(model, type = "pearson")^2) / stats::df.residual(model)
}

#' Coefficient table with 95% confidence intervals.
#'
#' Gaussian models use t-based intervals, Poisson models use profile
#' likelihood intervals. With `exponentiate = TRUE` estimates and limits are
#' returned as rate ratios.
#'
#' @param model A fitted `glm`.
#' @param exponentiate Logical, exponentiate estimate and limits.
#' @return Data frame: term, estimate, std_error, conf_low, conf_high, p_value.
coefficient_table <- function(model, exponentiate = FALSE) {
  coefs <- stats::coef(summary(model))
  ci <- suppressMessages(stats::confint(model))
  out <- data.frame(
    term = rownames(coefs),
    estimate = coefs[, 1],
    std_error = coefs[, 2],
    conf_low = ci[, 1],
    conf_high = ci[, 2],
    p_value = coefs[, 4],
    row.names = NULL
  )
  if (exponentiate) {
    out[c("estimate", "conf_low", "conf_high")] <- exp(out[c("estimate", "conf_low", "conf_high")])
    out$std_error <- NULL
  }
  out
}

#' Fit one GLM per predictor and collect the slopes.
#'
#' Each model is `response ~ predictor`. P-values are adjusted for the number
#' of models with the Holm method. The deviance explained is
#' 1 - residual deviance / null deviance (equal to R squared for a Gaussian
#' model).
#'
#' @param data Data frame (pass standardised predictors for per-SD slopes).
#' @param response Name of the response column.
#' @param predictors Character vector of predictor columns.
#' @param family A GLM family object.
#' @return Data frame with one row per predictor.
fit_single_predictor_models <- function(data, response, predictors, family = stats::gaussian()) {
  rows <- lapply(predictors, function(p) {
    model <- stats::glm(stats::reformulate(p, response), family = family, data = data)
    tab <- coefficient_table(model)[2, ]
    tab$term <- p
    tab$deviance_explained <- 1 - model$deviance / model$null.deviance
    tab
  })
  out <- do.call(rbind, rows)
  out$p_holm <- stats::p.adjust(out$p_value, method = "holm")
  rownames(out) <- NULL
  out
}

#' Fit a multi-predictor GLM.
#'
#' @param data Data frame.
#' @param response Name of the response column.
#' @param predictors Character vector of predictor columns.
#' @param family A GLM family object.
#' @return A fitted `glm`.
fit_glm <- function(data, response, predictors, family = stats::gaussian()) {
  stats::glm(stats::reformulate(predictors, response), family = family, data = data)
}

#' Variance inflation factors of a fitted model.
#'
#' VIF_j = 1 / (1 - R2_j), where R2_j comes from regressing predictor j on
#' all the other predictors.
#'
#' @param model A fitted `glm` or `lm` with at least two predictors.
#' @return Data frame: term, vif.
vif_table <- function(model) {
  v <- car::vif(model)
  data.frame(term = names(v), vif = as.numeric(v), row.names = NULL)
}

#' Residual checks for a Gaussian model.
#'
#' @param model A fitted Gaussian `glm`.
#' @return Data frame with the Shapiro-Wilk test of the residuals and the
#'   Breusch-Pagan score test for non-constant variance.
gaussian_residual_tests <- function(model) {
  sw <- stats::shapiro.test(stats::residuals(model))
  # Breusch-Pagan score test against the fitted values: regress the scaled
  # squared residuals on the fitted values; half the regression sum of
  # squares is chi-squared with 1 df under constant variance.
  e <- stats::residuals(model, type = "response")
  u <- e^2 / mean(e^2)
  aux <- stats::lm(u ~ stats::fitted(model))
  bp <- sum((stats::fitted(aux) - mean(u))^2) / 2
  data.frame(
    check = c("Shapiro-Wilk (normality of residuals)", "Score test (constant variance)"),
    statistic = c(unname(sw$statistic), bp),
    p_value = c(sw$p.value, stats::pchisq(bp, df = 1, lower.tail = FALSE))
  )
}

#' Random-intercept model with locality as the grouping factor.
#'
#' Plots are nested in localities, so plots from one locality are not
#' independent. The model y_ij = x_ij' beta + u_j + e_ij, with u_j a random
#' intercept for locality j, accounts for that. Confidence intervals are
#' profile likelihood intervals; p-values come from likelihood ratio tests
#' that drop one term at a time (ML fit).
#'
#' @param data Data frame with a `locality` column.
#' @param response Name of the response column.
#' @param predictors Character vector of predictor columns.
#' @return List with the REML `model`, a `coefficients` table and the
#'   intraclass correlation `icc` of the fitted model.
fit_locality_mixed_model <- function(data, response, predictors) {
  form <- stats::as.formula(paste(response, "~", paste(predictors, collapse = " + "), "+ (1 | locality)"))
  model <- lme4::lmer(form, data = data, REML = TRUE)
  ci <- suppressMessages(suppressWarnings(
    stats::confint(model, parm = "beta_", method = "profile", quiet = TRUE)
  ))
  ml <- stats::update(model, REML = FALSE)
  lrt <- suppressMessages(stats::drop1(ml, test = "Chisq"))
  fixed <- lme4::fixef(model)
  coefs <- data.frame(
    term = names(fixed),
    estimate = unname(fixed),
    conf_low = ci[names(fixed), 1],
    conf_high = ci[names(fixed), 2],
    p_value = c(NA, lrt[predictors, "Pr(Chi)"]),
    row.names = NULL
  )
  variances <- as.data.frame(lme4::VarCorr(model))
  icc <- variances$vcov[1] / sum(variances$vcov)
  list(model = model, coefficients = coefs, icc = icc)
}

#' Scatter plots of a response against each predictor with a GLM fit line.
#'
#' The response is on the vertical axis and the predictor on the horizontal
#' axis, which is the direction the models are fitted in.
#'
#' @param data Plot-level data frame.
#' @param response Name of the response column.
#' @param predictors Character vector of numeric predictor columns.
#' @return A ggplot object.
plot_response_vs_predictors <- function(data, response, predictors) {
  long <- tidyr::pivot_longer(
    data[, c(response, "forest_type", predictors)],
    cols = dplyr::all_of(predictors), names_to = "variable", values_to = "value"
  )
  long$variable <- factor(variable_label(long$variable), levels = variable_label(predictors))
  ggplot2::ggplot(long, ggplot2::aes(x = value, y = .data[[response]])) +
    ggplot2::geom_smooth(
      method = "glm", formula = y ~ x, method.args = list(family = stats::gaussian()),
      colour = palette_project[["grey"]], fill = palette_project[["grey"]],
      alpha = 0.25, linewidth = 0.7
    ) +
    ggplot2::geom_point(ggplot2::aes(colour = forest_type), size = 1.8, alpha = 0.85) +
    ggplot2::facet_wrap(~variable, scales = "free_x", ncol = 4) +
    ggplot2::scale_colour_manual(values = palette_forest_type, name = "Forest type") +
    ggplot2::labs(x = "Predictor value (units as recorded)", y = variable_label(response)) +
    theme_project()
}

#' Coefficient plot (estimate and 95% interval) for one or more models.
#'
#' @param coefficients Data frame with term, estimate, conf_low, conf_high
#'   and a `model` column naming the model.
#' @param x_label Label of the horizontal axis.
#' @param reference Position of the "no effect" line (0, or 1 for ratios).
#' @return A ggplot object.
plot_coefficients <- function(coefficients, x_label, reference = 0) {
  coefficients <- coefficients[coefficients$term != "(Intercept)", ]
  coefficients$term <- factor(
    variable_label(coefficients$term),
    levels = rev(unique(variable_label(coefficients$term)))
  )
  dodge <- ggplot2::position_dodge(width = 0.55)
  ggplot2::ggplot(
    coefficients,
    ggplot2::aes(x = estimate, y = term, colour = model, shape = model)
  ) +
    ggplot2::geom_vline(xintercept = reference, colour = palette_project[["grey"]], linetype = "dashed") +
    ggplot2::geom_errorbar(
      ggplot2::aes(xmin = conf_low, xmax = conf_high),
      width = 0, linewidth = 0.7, position = dodge, orientation = "y"
    ) +
    ggplot2::geom_point(size = 2.4, position = dodge) +
    ggplot2::scale_colour_manual(values = unname(palette_project[c("grey", "main", "accent")]), name = NULL) +
    ggplot2::scale_shape_manual(values = c(16, 15, 17), name = NULL) +
    ggplot2::labs(x = x_label, y = NULL) +
    theme_project()
}

#' Residuals-versus-fitted and normal Q-Q plots for a fitted GLM.
#'
#' @param model A fitted `glm`.
#' @param labels Optional point labels (plot IDs); the three largest absolute
#'   residuals are labelled.
#' @return A patchwork of two ggplot panels.
plot_glm_diagnostics <- function(model, labels = NULL) {
  diag <- data.frame(
    fitted = stats::fitted(model),
    residual = stats::residuals(model, type = "deviance"),
    std_residual = stats::rstandard(model)
  )
  diag$label <- if (is.null(labels)) "" else labels
  diag$label[rank(-abs(diag$residual)) > 3] <- ""
  qq <- stats::qqnorm(diag$std_residual, plot.it = FALSE)
  diag$theoretical <- qq$x

  p1 <- ggplot2::ggplot(diag, ggplot2::aes(fitted, residual)) +
    ggplot2::geom_hline(yintercept = 0, colour = palette_project[["grey"]], linetype = "dashed") +
    ggplot2::geom_point(colour = palette_project[["main"]], size = 1.8) +
    ggrepel::geom_text_repel(ggplot2::aes(label = label), size = 3, colour = palette_project[["accent"]]) +
    ggplot2::labs(x = "Fitted value", y = "Deviance residual", subtitle = "Residuals vs fitted") +
    theme_project()
  p2 <- ggplot2::ggplot(diag, ggplot2::aes(theoretical, std_residual)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = palette_project[["grey"]], linetype = "dashed") +
    ggplot2::geom_point(colour = palette_project[["main"]], size = 1.8) +
    ggplot2::labs(x = "Theoretical quantile", y = "Standardised residual", subtitle = "Normal Q-Q") +
    theme_project()
  patchwork::wrap_plots(p1, p2, ncol = 2)
}
