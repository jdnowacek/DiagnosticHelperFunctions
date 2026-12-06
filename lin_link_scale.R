#' Check predictor linearity on the link scale in a fitted GLM
#'
#' For each selected numeric main-effect predictor, adds a quadratic term to
#' the fitted model and compares the expanded model with the original. This is
#' the one-degree-of-freedom quadratic (Tukey-style) test of departure from a
#' linear effect on the link scale. The accompanying component-plus-working-
#' residual plot shows the predictor's partial relationship on the link scale.
#'
#' @param model A fitted object of class `glm`.
#' @param predictors Optional character vector of numeric main-effect
#'   predictors to check. By default, checks numeric variables that appear as
#'   main effects in the model formula. Factors and interaction-only terms are
#'   not included.
#'
#' @return A list with `tests`, a data frame of nested-model test results, and
#'   `plots`, a named list of ggplot objects (one per predictor).
#' @examples
#' fit <- glm(mpg ~ wt + hp, data = mtcars, family = gaussian())
#' result <- check_linearity_link(fit)
#' result$tests
#' result$plots$wt
#' @export
check_linearity_link <- function(model, predictors = NULL) {
  if (!inherits(model, "glm")) {
    stop("`model` must be a fitted object of class 'glm'.", call. = FALSE)
  }

  model_terms <- stats::terms(model)
  term_labels <- attr(model_terms, "term.labels")
  model_frame <- stats::model.frame(model)
  response_name <- names(model_frame)[1L]

  # Only test numeric main effects. A quadratic term for a factor or an
  # interaction is not the same test and would be misleading here.
  numeric_main_effects <- intersect(
    term_labels,
    names(model_frame)[vapply(model_frame, is.numeric, logical(1))]
  )
  numeric_main_effects <- setdiff(numeric_main_effects, response_name)

  if (is.null(predictors)) {
    predictors <- numeric_main_effects
  } else {
    if (!is.character(predictors) || anyNA(predictors) || any(!nzchar(predictors))) {
      stop("`predictors` must be a character vector of variable names.", call. = FALSE)
    }
    invalid <- setdiff(predictors, numeric_main_effects)
    if (length(invalid)) {
      stop(
        "Can only test numeric main-effect predictors present in the model: ",
        paste(invalid, collapse = ", "),
        call. = FALSE
      )
    }
    predictors <- unique(predictors)
  }

  if (!length(predictors)) {
    stop("No numeric main-effect predictors were found to test.", call. = FALSE)
  }

  # A stable formula term for names that contain spaces or other special chars.
  quote_name <- function(x) paste0("`", gsub("`", "\\\\`", x, fixed = TRUE), "`")
  working_resid <- stats::residuals(model, type = "working")
  term_contributions <- stats::predict(model, type = "terms")
  if (is.null(dim(term_contributions))) {
    term_contributions <- matrix(term_contributions, ncol = 1L,
                                 dimnames = list(NULL, term_labels[1L]))
  }

  family_name <- model$family$family
  test_type <- if (family_name %in% c("gaussian", "quasi", "quasipoisson", "quasibinomial")) {
    "F"
  } else {
    "Chisq"
  }

  test_rows <- vector("list", length(predictors))
  plots <- stats::setNames(vector("list", length(predictors)), predictors)

  for (i in seq_along(predictors)) {
    predictor <- predictors[[i]]
    predictor_expr <- quote_name(predictor)
    augmented_formula <- stats::update.formula(
      stats::formula(model),
      paste(". ~ . + I(", predictor_expr, "^2)")
    )
    augmented_model <- stats::update(model, formula = augmented_formula)
    comparison <- stats::anova(model, augmented_model, test = test_type)
    p_column <- grep("^Pr\\(", names(comparison), value = TRUE)
    statistic_column <- if (test_type == "F") "F" else "Deviance"
    test_rows[[i]] <- data.frame(
      predictor = predictor,
      statistic = if (statistic_column %in% names(comparison)) {
        comparison[[statistic_column]][2L]
      } else {
        NA_real_
      },
      df = if ("Df" %in% names(comparison)) comparison$Df[2L] else NA_real_,
      p_value = if (length(p_column)) comparison[[p_column[1L]]][2L] else NA_real_,
      test = if (test_type == "F") "quadratic F test" else "quadratic likelihood-ratio test",
      stringsAsFactors = FALSE
    )

    # For an additive main effect, adding the term contribution back to the
    # working residual gives a component-plus-residual diagnostic on the link
    # scale while accounting for the other fitted predictors.
    term_column <- match(predictor, colnames(term_contributions))
    if (is.na(term_column)) {
      stop("Could not find the main-effect contribution for `", predictor, "`.", call. = FALSE)
    }
    partial_residual <- working_resid + term_contributions[, term_column]
    plot_data <- data.frame(
      predictor_value = model_frame[[predictor]],
      partial_residual = partial_residual
    )
    p_value <- test_rows[[i]]$p_value
    p_label <- if (is.finite(p_value)) {
      paste0("Quadratic test p = ", format.pval(p_value, digits = 3, eps = 0.001))
    } else {
      "Quadratic test p unavailable"
    }

    plots[[predictor]] <- ggplot2::ggplot(
      plot_data,
      ggplot2::aes(x = .data$predictor_value, y = .data$partial_residual)
    ) +
      ggplot2::geom_point(alpha = 0.65) +
      ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
                           color = "#2C7FB8", linewidth = 0.8) +
      ggplot2::geom_smooth(method = "loess", formula = y ~ x, se = TRUE,
                           color = "#D95F0E", fill = "#FDD0A2", linewidth = 0.8) +
      ggplot2::labs(
        title = paste("Link-scale linearity:", predictor),
        subtitle = p_label,
        x = predictor,
        y = "Partial residual on link scale",
        caption = "Blue: fitted linear trend; orange: smooth trend. Curvature and the quadratic test are diagnostic, not proof of misspecification."
      ) +
      ggplot2::theme_minimal()
  }

  tests <- do.call(rbind, test_rows)
  rownames(tests) <- NULL
  structure(list(tests = tests, plots = plots, model = model),
            class = "linearity_link_check")
}
