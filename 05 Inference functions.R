bootstrap_signs <- function(state_count, draw_count, sequence_name) {
  sequences <- list(
    same_day = c("c0ba5a1cc4d6e5bfde94145336d2dcf8", "424375231d44371730cafb03b68a47a7"),
    four_day = c("694058f913b0827407f2a2088a899c14", "660bca7c42a2eb039960561a42b23f2b"),
    timing = c("4272a0337ac8ef92666711d4834ed0a1", "effc587ccfac50fbfcda5a5602c46d81")
  )
  limbs <- function(hex) {
    rev(as.numeric(strtoi(substring(hex, seq(1L, 29L, 4L), seq(4L, 32L, 4L)), 16L)))
  }
  seed <- sequences[[sequence_name]]
  state <- limbs(seed[1L])
  increment <- limbs(seed[2L])
  multiplier <- limbs("2360ed051fc65da44385df649fccf645")
  total <- state_count * draw_count
  signs <- numeric(total + total %% 2)
  for (index in seq.int(1L, total, by = 2L)) {
    carry <- 0
    next_state <- numeric(8)
    for (position in seq_len(8L)) {
      value <- sum(state[seq_len(position)] * multiplier[position:1L]) + increment[position] + carry
      next_state[position] <- value %% 65536
      carry <- floor(value / 65536)
    }
    state <- next_state
    rotation <- floor(state[8L] / 1024)
    mixed <- bitwXor(as.integer(state[1:4]), as.integer(state[5:8]))
    locations <- (c(31, 63) + rotation) %% 64
    sign_bits <- floor(mixed[1L + locations %/% 16] / 2^(locations %% 16)) %% 2
    signs[index + 0:1] <- 2 * sign_bits - 1
  }
  matrix(signs[seq_len(total)], nrow = state_count, byrow = TRUE)
}

linear_combination <- function(columns, weights) {
  total <- numeric(length(columns[[1L]]))
  for (index in seq_along(columns)) total <- total + columns[[index]] * weights[index]
  total
}

clustered_products <- function(columns, weights, clusters, cluster_count) {
  products <- vapply(columns, function(column) {
    as.numeric(rowsum(column * weights, clusters, reorder = TRUE))
  }, numeric(cluster_count))
  t(products)
}

wild_cluster_probability <- function(model, weights, sequence_name) {
  predictors <- model$residualized_predictors
  outcome <- model$residualized_outcome
  group <- model$state_group
  state_count <- max(group)
  inverse <- model$inverse_crossproducts
  direction <- drop(inverse %*% weights)
  coefficients <- model$coefficients[, 1L]
  restricted <- coefficients - direction * sum(weights * coefficients) / sum(weights * direction)
  residuals <- outcome - linear_combination(predictors, restricted)
  projected <- linear_combination(predictors, direction)
  coefficient_scores <- inverse %*% clustered_products(predictors, residuals, group, state_count)
  gradient <- t(clustered_products(predictors, projected, group, state_count))
  cluster_scores <- matrix(0, state_count, state_count)
  for (first in seq.int(1L, state_count, by = 4L)) {
    selected <- first:min(first + 3L, state_count)
    columns <- lapply(selected, function(cluster) ifelse(group == cluster, residuals, 0))
    columns <- fixest::demean(columns, model$absorbed_groups, as.matrix = FALSE, nthreads = 3L,
                              tol = 1e-10, iter = 600L, notes = FALSE, na.rm = FALSE)
    if (!is.list(columns)) columns <- list(as.numeric(columns))
    cluster_scores[, selected] <- t(clustered_products(columns, projected, group, state_count))
  }
  cluster_scores <- cluster_scores - gradient %*% coefficient_scores
  correction <- (model$observations - 1) / (model$observations - model$absorbed_parameters - length(weights)) *
    state_count / (state_count - 1)
  signs <- bootstrap_signs(state_count, 5000L, sequence_name)
  statistics <- drop(crossprod(weights, coefficient_scores) %*% signs) /
    sqrt(correction * colSums((cluster_scores %*% signs)^2))
  observed <- sum(weights * coefficients) /
    sqrt(drop(crossprod(weights, model$state_covariance[[1L]] %*% weights)))
  stopifnot(all(is.finite(statistics)))
  data.table(draws = length(statistics), observed_statistic = observed,
             bootstrap_probability_value = (1 + sum(abs(statistics) >= abs(observed))) / (length(statistics) + 1))
}

information_diagnostics <- function(model, design) {
  terms <- rownames(model$coefficients)
  rows <- model$used_rows
  states <- design$state[rows]
  retained <- rbindlist(lapply(c("cold_same_day", "wet_same_day", "concurrent_cold_and_precipitation_same_day",
                                 "concurrent_cold_and_precipitation_previous_days_one_to_three"), function(term) {
    original <- sd(design$predictors[[term]][rows]) * sqrt((length(rows) - 1) / length(rows))
    residual <- sd(model$residualized_predictors[[term]]) * sqrt((length(rows) - 1) / length(rows))
    position <- match(term, terms)
    data.table(predictor = term, original_standard_deviation = original,
               residual_standard_deviation = residual,
               conditional_standard_deviation = sqrt(1 / (length(rows) * model$inverse_crossproducts[position, position])),
               percent_variance_retained = 100 * (residual / original)^2)
  }))
  windows <- exposure_windows(terms)
  correction <- (length(rows) - 1) / (length(rows) - model$absorbed_parameters - length(terms)) *
    (model$state_degrees + 1) / model$state_degrees
  by_state <- list()
  for (window in names(windows)) {
    direction <- drop(model$inverse_crossproducts %*% windows[[window]])
    observation_weights <- linear_combination(model$residualized_predictors, direction)
    shares <- drop(rowsum(observation_weights^2, states, reorder = TRUE))
    by_state[[window]] <- data.table(
      contrast = window, state_code = sort(unique(states)), information_share = shares / sum(shares),
      influence_minutes = sqrt(correction) * drop(model$state_scores[[1L]] %*% direction) * 60,
      information_per_day = 1 / (length(rows) * sum(windows[[window]] * direction))
    )
  }
  list(variation = retained, influence = rbindlist(by_state))
}
