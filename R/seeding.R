# Deterministic seeding: one seed per fully-named condition (hash of the key),
# so that adding or reordering grid axes never makes two conditions collide.

#' @param experiment Short experiment id, e.g. "univariate".
#' @param ... Condition values (scenario, sample size, replicate index, ...).
seed_for <- function(experiment, ...) {
  parts <- c(experiment, vapply(list(...), function(x) paste(as.character(x), collapse = "|"), character(1)))
  key <- paste(parts, collapse = "::")
  h <- 5381
  for (b in utf8ToInt(key)) h <- (h * 33 + b) %% 2147483647  # djb2 mod 2^31 - 1
  as.integer(h + 1L)
}

#' Run `fn()` under `seed`, then restore the previous RNG state.
with_seed <- function(seed, fn) {
  old <- if (exists(".Random.seed", envir = .GlobalEnv)) get(".Random.seed", envir = .GlobalEnv) else NULL
  on.exit(if (!is.null(old)) assign(".Random.seed", old, envir = .GlobalEnv))
  set.seed(seed)
  fn()
}
