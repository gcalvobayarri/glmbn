is_count <- function(x) {
  is.numeric(x) && is.null(dim(x)) && all(is.finite(x)) &&
    all(x >= 0 & x == floor(x))
}

trial_definition <- function(entry) {
  if (is.list(entry)) {
    if (is.null(names(entry)) || anyDuplicated(names(entry)) ||
        !all(names(entry) %in% c("size", "predictor")) ||
        !"size" %in% names(entry))
      stop("Use list(size = ..., predictor = TRUE or FALSE) for a trial definition.",
           call. = FALSE)
    predictor <- if ("predictor" %in% names(entry)) entry$predictor else FALSE
    size <- entry$size
  } else {
    predictor <- FALSE
    size <- entry
  }
  if (!is.logical(predictor) || length(predictor) != 1L || is.na(predictor))
    stop("The trial predictor flag must be TRUE or FALSE.", call. = FALSE)
  list(size = size, predictor = predictor)
}

check_trials <- function(trials, families, data) {
  nodes <- names(families)[families == "binomial"]
  if (!length(nodes) && !length(trials)) return(invisible(NULL))
  if ((!is.list(trials) && !is.atomic(trials)) || is.null(names(trials)) ||
      anyDuplicated(names(trials)) || !setequal(names(trials), nodes))
    stop("trials must specify the number of trials for each binomial node, and only those nodes.",
         call. = FALSE)
  for (node in nodes) {
    definition <- trial_definition(trials[[node]])
    size <- definition$size
    if (is.character(size) && length(size) == 1L && !is.na(size) &&
        size %in% names(families) && families[[size]] == "poisson") {
      counts <- data[[size]]
    } else if (length(size) == 1L && is_count(size) && size > 0) {
      if (definition$predictor)
        stop("A fixed trial count cannot be included as a predictor.", call. = FALSE)
      counts <- size
    } else {
      stop(sprintf("Trials for '%s' must be a positive integer or the name of a Poisson node.",
                   node), call. = FALSE)
    }
    check_success_counts(node, data[[node]], counts)
  }
  invisible(NULL)
}

check_success_counts <- function(node, successes, counts) {
  if (!is_count(counts))
    stop(sprintf("The number of trials for '%s' must be a nonnegative integer in each row.",
                 node), call. = FALSE)
  if (any(successes > counts))
    stop(sprintf("Binomial successes for '%s' cannot exceed the number of trials.", node),
         call. = FALSE)
}

trial_arcs <- function(trials) {
  sizes <- lapply(trials, function(entry) trial_definition(entry)$size)
  is_node <- vapply(sizes, is.character, logical(1))
  cbind(from = as.character(unlist(sizes[is_node], use.names = FALSE)),
        to = as.character(names(sizes)[is_node]))
}

fit_binomial <- function(formula, data, x, y, control, definition) {
  size <- definition$size
  counts <- if (is.character(size)) data[[size]] else rep(size, length(y))
  informative <- counts > 0
  if (!any(informative)) local_error("Binomial model has no positive trial counts.")
  z <- scaled_design(x[informative, , drop = FALSE])
  if (qr(z)$rank != ncol(x))
    local_error("Rank-deficient binomial design among rows with positive trials.")

  # Rows with both outcomes require a zero margin. Zero-trial rows impose no constraint.
  successes <- y[informative]
  failures <- counts[informative] - successes
  if (recession_exists(rbind(z[failures == 0, , drop = FALSE],
                             -z[successes == 0, , drop = FALSE]),
                       z[successes > 0 & failures > 0, , drop = FALSE],
                       control$separation_tol))
    local_error("Complete or quasi-complete binomial separation: no finite MLE.")

  response <- formula[[2L]]
  size_term <- if (is.character(size)) as.name(size) else size
  formula[[2L]] <- call("cbind", response, call("-", size_term, response))
  model <- stats::glm(formula, data = data, family = stats::binomial("logit"),
                      control = stats::glm.control(maxit = control$maxit,
                                                   epsilon = control$epsilon),
                      na.action = stats::na.fail)
  if (!isTRUE(model$converged) || isTRUE(model$boundary))
    local_error("Binomial GLM failed to converge to an interior optimum.")
  check_information(crossprod(z * sqrt(model$weights[informative])), control)
  model$mixedbn_size <- size
  model
}

binomial_distribution <- function(model, newdata) {
  probability <- if (!is.null(newdata) && nrow(newdata) == 0L) numeric() else
    stats::predict(model, newdata, type = "response")
  size <- model$mixedbn_size
  counts <- if (is.null(newdata)) model$prior.weights else if (is.character(size))
    newdata[[size]] else rep(size, nrow(newdata))
  list(family = "binomial", size = counts, prob = probability,
       mean = counts * probability)
}
