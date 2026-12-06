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
