##' @title Rates of leaving the population that reproduce its size
##' @description Calculate the net rate of leaving the population in each
##'   age group, over each interval between observations of the size of the
##'   population, such that the [model] reproduces the observed size of each
##'   age group at each observation.
##'
##'   The rate is net of migration, so that it is negative where more
##'   people enter an age group (other than by birth or ageing) than leave
##'   it by death or emigration. It is constant within each interval. No
##'   account is taken of the rounding to whole numbers of the people
##'   leaving or ageing each day in the model, which makes a difference of
##'   at most a few hundred people a year in each age group.
##' @param population A matrix of the size of the population, with a row
##'   for each age group and a column for each time in `time`. The first
##'   column is the population that the model starts with (`N0`).
##' @param time The days of the observations in `population`, increasing
##'   from zero.
##' @param alpha The number of births per week on each day from day zero,
##'   as passed to the [model]: the last value is used for any later days.
##' @param r_age The rate of ageing from each age group to the next, per
##'   week: a value for each age group (that for the last is not used), or
##'   a single value for all.
##' @return A matrix with a row for each age group and a column for each day
##'   from day zero to the day before the last observation, to be passed to
##'   the [model] as `omega`. The model uses the last column for later
##'   days.
##' @export
##' @examples
##' ## a population of 1000 that falls to 900 and then recovers
##' omega <- demographic_exit_rates(matrix(c(1000, 900, 1000), 1),
##'                                 c(0, 100, 200), alpha = 0)
##' omega[, c(1, 101)]
demographic_exit_rates <- function(population, time, alpha, r_age = 0) {
  if (!is.matrix(population)) {
    stop("'population' must be a matrix")
  }
  n_group <- nrow(population)
  n_time <- length(time)
  if (ncol(population) != n_time || n_time < 2) {
    stop("'population' must have a column for each of at least two times")
  }
  assert_nonnegative_integer(time)
  if (time[[1]] != 0 || any(diff(time) <= 0)) {
    stop("'time' must increase from zero")
  }
  if (any(population <= 0)) {
    stop("'population' must be positive")
  }
  assert_nonnegative(alpha)
  if (length(r_age) == 1) {
    r_age <- rep(r_age, n_group)
  }
  assert_nonnegative(r_age, n_group)

  n_day <- time[[n_time]]
  ## all rates are per week, and the model takes steps of one day
  ## (the model has a whole number of births each day)
  births <- round(alpha[pmin(seq_len(n_day), length(alpha))] / 7)
  ageing <- r_age / 7

  ## The size of an age group after each day of an interval, given the
  ## numbers entering it by birth or ageing on each day (`inflow`) and the
  ## rate of leaving it (by ageing or otherwise), as in the model
  project <- function(start, inflow, rate) {
    n <- numeric(length(inflow))
    x <- start
    for (t in seq_along(inflow)) {
      x <- x * (1 - rate) + inflow[[t]]
      n[[t]] <- x
    }
    n
  }

  omega <- matrix(0, n_group, n_day)
  ## the numbers entering each age group on each day: births into the
  ## first, then those ageing out of the group before
  inflow <- births
  for (i in seq_len(n_group)) {
    ageing_out <- if (i < n_group) ageing[[i]] else 0
    size <- numeric(n_day)
    x <- population[i, 1]
    for (j in seq_len(n_time - 1)) {
      days <- seq(time[[j]] + 1, time[[j + 1]])
      target <- population[i, j + 1]
      f <- function(rate) {
        utils::tail(project(x, inflow[days], ageing_out + rate), 1) - target
      }
      ## the size at the end of the interval decreases with the rate
      rate <- stats::uniroot(f, c(-0.01, 0.01), extendInt = "downX",
                             tol = 1e-12)$root
      omega[i, days] <- rate * 7
      size[days] <- project(x, inflow[days], ageing_out + rate)
      x <- size[[time[[j + 1]]]]
    }
    ## those ageing into the next group on each day leave this one in
    ## proportion to its size at the start of the day
    inflow <- ageing[[i]] * c(population[i, 1], size[-n_day])
  }
  omega
}
