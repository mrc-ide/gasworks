
model_start_date <- function() {
  ## PHE/UKHSA report data ending for w/e on a Sunday (i.e. isoweeks)
  ## Model week 1 should end on 2014-01-05 i.e. first Sunday of 2014
  start_date <- as.Date("2014-01-05") - 7
  start_date
}

##' @name model_day
##' @title Convert date to model_day
##' @description Convert date to model_day
##' @param date A vector of dates or character strings containing dates
##' @return A vector of model_days (i.e. integers),
##' where model_day 1 = 30 Dec 2013, to align with the PHE/UKHSA definition of
##' epi weeks, whereby week 1 of 2014 ends on Sunday 5 Jan 2014
##' @examples
##' model_day("2013-12-30")
##' model_day("2014-01-05")
##' @export
model_day <- function(date) {
  start_date <- model_start_date()
  as.numeric(as.Date(date) - start_date)
}

##' @name model_date
##' @title Convert model_day to date
##' @description Convert model_day to date
##' @param day A vector of model_days (i.e. integers),
##' where model_day 1 = 30 Dec 2013, to align with the PHE/UKHSA definition of
##' epi weeks, whereby week 1 of 2014 ends on Sunday 5 Jan 2014
##' @examples
##' model_date(1)
##' model_date(7)
##' @export
model_date <- function(day) {
  model_start_date() + day
}

##' @name model_week
##' @title Convert date to model_week
##' @description Convert date to model_week
##' @param date A vector of dates or character strings containing dates
##' @return A vector of model_weeks (i.e. integers),
##' where model_week 1 = ends on Sunday 5 Jan 2014
##' to align with the PHE/UKHSA definition of epi weeks
##' @examples
##' model_week("2014-01-01")
##' model_week("2014-01-07")
##' @export
model_week <- function(date) {
  ceiling(model_day(date) / 7)
}

##' @name model_week_date
##' @title Convert model_week to date on which the week ends
##' @description Convert model_week to date on which the week ends
##' @param week A vector of model_weeks (i.e. integers),
##' where model_week 1 = ends on Sunday 5 Jan 2014
##' to align with the PHE/UKHSA definition of epi weeks
##' @return A vector of dates giving the date on which the week ends
##' @examples
##' model_week_date(1)
##' model_week_date(7)
##' @export
model_week_date <- function(week) {
  model_date(week * 7)
}

##'@name model_compartments
##'@title Names of model compartments
##'@description Names of model compartments
##'@return Names of model compartments
model_compartments <- function() {
  c("U", "A", "E", "S1", "S2", "P", "F1", "F2", "R")
}

##'@name model_index
##'@title Named vector of model state indices
##'@description Named vector of model state indices
##'@param n_group Integer number of age groups
##'@return Named vector of model state indices
model_index <- function(n_group = 1) {
  pars <- example_parameters(n_group)
  sys <- dust2::dust_system_create(model, pars)
  unlist(dust2::dust_unpack_index(sys))
}

## Daily probability that a case of scarlet fever is reported, increasing
## linearly from the start of 2014 to the start of 2020
reporting_probability <- function(q_F_2014, q_F_2020) {
  n <- model_day("2020-01-01") - model_day("2014-01-01") + 1
  seq(q_F_2014, q_F_2020, length.out = n)
}

ukhsa_age_group_names <- function() {
  c("00", "01_04", "05_14", "15_44", "45_64", "65_74", "75")
}

## Names of all the data streams that the model can be compared with; in the
## odin code each of these is prefixed with "obs_"
model_data_names <- function() {
  groups <- ukhsa_age_group_names()
  c("scarlet_fever_cases", "igas_inc",
    "daily_scarlet_fever_rate",
    paste0("daily_scarlet_fever_rate_", groups),
    "daily_pharyngitis_rate",
    paste0("daily_pharyngitis_rate_", groups))
}

## Names of the columns for scarlet fever consultations as counts, in the
## order they appear in the prepared data: each count (prefixed with "obs_")
## is followed by its exposure
model_count_data_names <- function() {
  suffix <- c("", paste0("_", ukhsa_age_group_names()))
  c(rbind(paste0("obs_scarlet_fever_consultations", suffix),
          paste0("gp_exposure", suffix)))
}

## Names of the columns for data that are compared with the model once, at
## the last time: studies of the share of pharyngitis that is GAS, and
## invasive disease by age
model_study_data_names <- function() {
  c("obs_study_positive", "study_tested", "obs_igas_age", "igas_age_size")
}

## Convert weekly data into the form required by the model's comparison
## function: a time in days and one column for every data stream, with any
## that are not being fitted set to missing so that they are skipped.
##
## count_suffix identifies the streams of scarlet fever consultation counts
## that the model is fitted to ("" for all ages, "_<group>" by age)
##
## studies: optional studies of the share of pharyngitis that is GAS, as
## returned by helium_studies(), which are compared with the model at the
## last time in the data
##
## igas_by_age: optional counts of invasive disease by age, as returned by
## helium_igas_by_age(), which are also compared at the last time
prepare_data <- function(data, states, count_suffix, studies = NULL,
                         igas_by_age = NULL) {
  msg <- setdiff(c("model_week", states), names(data))
  if (length(msg) > 0) {
    stop("missing or misnamed data: ", paste(msg, collapse = ", "))
  }
  ret <- data.frame(time = data$model_week * 7)
  for (nm in model_data_names()) {
    ret[[paste0("obs_", nm)]] <-
      if (nm %in% states) as.numeric(data[[nm]]) else NA_real_
  }
  ## Optional: scarlet fever consultations as counts, with their exposure.
  ## These are used wherever they are present in the data
  for (suffix in c("", paste0("_", ukhsa_age_group_names()))) {
    count <- paste0("scarlet_fever_consultations", suffix)
    exposure <- paste0("gp_exposure", suffix)
    ok <- suffix %in% count_suffix &&
      all(c(count, exposure) %in% names(data))
    n <- if (ok) as.numeric(data[[count]]) else rep(NA_real_, nrow(data))
    e <- if (ok) as.numeric(data[[exposure]]) else rep(NA_real_, nrow(data))
    n[is.na(e)] <- NA_real_
    ret[[paste0("obs_", count)]] <- n
    ret[[exposure]] <- e
  }
  ## Studies are compared with the model once, at the end. Each row holds
  ## a value for every study, which is missing at all other times.
  n_study <- if (is.null(studies)) 1 else nrow(studies$data)
  positive <- tested <- rep(list(rep(NA_real_, n_study)), nrow(ret))
  if (!is.null(studies)) {
    positive[[nrow(ret)]] <- as.numeric(studies$data$n)
    tested[[nrow(ret)]] <- as.numeric(studies$data$N)
  }
  ret$obs_study_positive <- I(positive)
  ret$study_tested <- I(tested)
  ## Invasive disease by age, in the same way
  n_igas <- if (is.null(igas_by_age)) 1 else nrow(igas_by_age$data)
  cases <- total <- rep(list(rep(NA_real_, n_igas)), nrow(ret))
  if (!is.null(igas_by_age)) {
    cases[[nrow(ret)]] <- as.numeric(igas_by_age$data$cases)
    total[[nrow(ret)]] <- as.numeric(igas_by_age$data$total)
  }
  ret$obs_igas_age <- I(cases)
  ret$igas_age_size <- I(total)
  dust2::dust_filter_data(ret, time = "time")
}

create_filter <- function(data, n_particles, n_threads, seed, deterministic,
                          burnin = 0) {
  time_start <- -assert_burnin(burnin)
  if (deterministic) {
    dust2::dust_unfilter_create(model, time_start, data,
                                n_threads = n_threads)
  } else {
    dust2::dust_filter_create(model, time_start, data,
                              n_particles = n_particles,
                              n_threads = n_threads, seed = seed)
  }
}

## Create a packer that converts a vector of fitted parameters into the list
## of parameters required by the model, via a transform function
create_packer <- function(names, transform, fixed = NULL) {
  force(transform)
  process <- function(pars) {
    ret <- transform(pars)
    changed <- vapply(names(pars),
                      function(nm) !identical(ret[[nm]], pars[[nm]]),
                      logical(1))
    if (any(changed)) {
      stop("transform must not change the value of: ",
           paste(names(pars)[changed], collapse = ", "))
    }
    ret[setdiff(names(ret), names(pars))]
  }
  monty::monty_packer(names, fixed = fixed, process = process)
}

##' @importFrom stats dnbinom rexp
ll_nbinom <- function(data, model, kappa, exp_noise) {
  if (is.na(data)) {
    return(numeric(length(model)))
  }
  mu <- model + rexp(length(model), rate = exp_noise)
  # var(x) =  mu + mu ^ 2 * kappa, so kappa = 0 is Poisson,
  # large kappa is over-dispersed
  dnbinom(data, size = 1 / kappa, mu = mu, log = TRUE)
}


##' @importFrom stats dnorm
ll_norm <- function(data, model, sd) {
  ret <- dnorm(data, model, sd, log = TRUE)
  ret[is.na(ret)] <- 0
  ret
}

##' @title ll_multinom
##' @importFrom stats dmultinom
##' @param data a vector containing observations from a multinomial distribution
##' @param prob a matrix containing sets of probabilities for the multinomial
##' distribution, with one set per column. Values will scale automatically to
##' so that each column sums to 1. the number of rows should be the same length
##' as the data.
##' @param noise noise for case when all probabilities are 0.
ll_multinom <- function(data, prob, noise) {
  stopifnot(nrow(prob) == length(data))
  if (any(is.na(data))) {
    return(numeric(ncol(prob)))
  }
  prob[is.na(prob)] <- 0
  ## need to return -Inf when p all NA / 0
  apply(prob, 2, function(p) dmultinom(data, prob = p + noise, log = TRUE))
}

##' @title ll_dirichlet
##' @importFrom extraDistr ddirichlet
##' @param data a vector containing observations from a Dirichlet distribution
##' i.e. a vector of probabilities that sum to 1
##' @param state a matrix containing sets of shape parameters, with one row
##' per parameter set
##' @param exp_noise exponential noise for case when all probabilities are 0.
ll_dirichlet <- function(data, state, exp_noise) {
  stopifnot(ncol(state) == length(data))
  if (any(is.na(data))) {
    return(numeric(nrow(state)))
  }
  stopifnot(all.equal(sum(data), 1))
  alpha <- state + rexp(length(state), rate = exp_noise)
  x <- data + rexp(length(data), rate = exp_noise)

  extraDistr::ddirichlet(x, alpha, TRUE)
}

##' @title age_spline_polynomial
##' @param age a vector of ages
##' @param pars a vector of length three giving the polynomial coefficients
##' @return polynomial spline at input ages
##' @export
age_spline_polynomial <- function(age, pars) {
  assert_length(pars, 3)
  assert_nonnegative(age)
  exp(pars[1] + log(age + 1) * pars[2] + log(age + 1) ^ 2 * pars[3])
}

##' @title age_spline_lognormal
##' @param age a vector of ages
##' @param pars a vector of length three giving the lognormal coefficients
##' mode, sd, peak (i.e. height of peak at the mode), mode and sd should be > 0,
##' peak should be in unit interval.
##' @return lognormal-based spline at input ages
##' @export
##' @importFrom stats dlnorm
age_spline_lognormal <- function(age, pars) {
  assert_length(pars, 3)
  assert_nonnegative(age)

  mode  <- pars[1]
  sigma <- pars[2]
  peak  <- pars[3]

  assert_positive(mode)
  assert_positive(sigma)
  assert_unit_interval(peak)

  # mode of lognormal = exp(mu - sigma ^ 2)
  mu <- log(mode) + sigma ^ 2

  peak * exp(dlnorm(age, mu, sigma, TRUE) - dlnorm(mode, mu, sigma, TRUE))
}

##' @title age_spline_gamma_dist
##' @param age a vector of ages
##' @param pars a vector of length three giving the gamma coefficients
##' mode, shape, peak (i.e. height of peak at the mode), mode should be > 0,
##' shape > 1 and peak should be in unit interval. A fourth coefficient,
##' also in the unit interval, can be given for the level that the spline
##' starts from at age zero and returns to at older ages; this is zero if
##' it is not given.
##' @return gamma-based spline at input ages
##' @export
##' @importFrom stats dgamma
age_spline_gamma_dist <- function(age, pars) {
  if (!length(pars) %in% 3:4) {
    stop("'pars' must be of length 3 or 4")
  }
  assert_nonnegative(age)

  mode  <- pars[1]
  shape <- pars[2]
  peak  <- pars[3]
  level <- if (length(pars) == 4) pars[4] else 0

  assert_positive(mode)
  stopifnot(shape > 1)
  assert_unit_interval(peak)
  assert_unit_interval(level)

  ## mode of gamma = (shape - 1) / rate
  rate <- (shape - 1) / mode
  hump <- exp(dgamma(age, shape, rate, log = TRUE) -
                dgamma(mode, shape, rate, log = TRUE))
  level + (peak - level) * hump
}

##' @title mean_age_spline
##' @param age_start a vector denoting the start of each age bracket, in
##'   whole years
##' @param age_end a vector denoting the end of each age bracket: the last
##'   age it includes, in whole years
##' @param pars a vector of length three giving the coefficients for `spline`
##' @param spline a spline function, options include `age_spline_polynomial`,
##' `age_spline_gamma_dist` or `age_spline_lognormal`
##' @return vector giving mean of spline output for ages within each
##'   bracket. The spline is evaluated at the middle of each year of age (so
##'   at 0.5 for those under one), since that is the mean age of people of
##'   that age in whole years.
##' @export
mean_age_spline <- function(age_start, age_end, pars, spline) {

  stopifnot(length(age_start) == length(age_end))
  stopifnot(all(age_start <= age_end))
  if (any(age_start[-1] == age_end[-length(age_end)])) {
    stop("age brackets must not overlap")
  }

  f <- function(age_start, age_end) {
    age <- seq(age_start, age_end) + 0.5
    mean(spline(age, pars))
  }
  mapply(f, age_start, age_end)
}

## Log likelihood of scarlet fever consultation counts, for those streams
## (all ages, or by age group) that are present in the observed data along
## with their exposure; `suffix` identifies the streams.
ll_consultations <- function(state, observed, pars, suffix) {
  ll <- 0
  for (s in suffix) {
    count <- observed[[paste0("scarlet_fever_consultations", s)]]
    exposure <- observed[[paste0("gp_exposure", s)]]
    if (!is.null(count) && !is.null(exposure) && !is.na(exposure)) {
      rate <- state[paste0("daily_scarlet_fever_rate", s), ]
      rate <- rate + (pars$gp_sf_background %||% 0)
      ll <- ll + ll_nbinom(count, rate * exposure, pars$k_gp_sf,
                           pars$exp_noise)
    }
  }
  ll
}

## Log likelihood of an observed rate of all-cause pharyngitis, given the
## modelled rate of GAS pharyngitis and the etiologic fraction (the proportion
## of pharyngitis that is GAS): the observation is normally distributed around
## modelled / fraction with standard deviation k_gp / fraction
ll_pharyngitis <- function(data, model, fraction, k_gp) {
  ll_norm(data, model / fraction, k_gp / fraction)
}

## The burn-in is a whole number of weeks, given in days, so that the weeks
## over which incidence is accumulated are not shifted
assert_burnin <- function(burnin) {
  assert_nonnegative_integer(burnin, 1)
  if (burnin %% 7 != 0) {
    stop("'burnin' must be a whole number of weeks (a multiple of 7 days)",
         call. = FALSE)
  }
  burnin
}
