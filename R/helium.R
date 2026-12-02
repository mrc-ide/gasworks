##' @name helium_age_groups
##' @title Helium model age groups
##' @description Helium model age groups
##' @return A list of named model parameters
##' @export
helium_age_groups <- function() {
  ## under 1, 1-4, then bands of five years to 75 and over
  age <- c(0, 1, seq(5, 75, 5), 100)

  # map to UKHSA age groupings
  idx <- list(
    "00"    = 1,     #[0,1)
    "01_04" = 2,     #[1,5)
    "05_14" = 3:4,   #[5,10), [10,15)
    "15_44" = 5:10,  #[15,20), [20,25), [25,30), [30,35), [35,40), [40,45)
    "45_64" = 11:14, #[45,50), [50,55), [55,60), [60,65)
    "65_74" = 15:16, #[65,70), [70,75)
    "75"    = 17)    #[75)

  list(age_start = age[-length(age)],
       age_end = age[-1],
       n_group = length(age) - 1,
       idx_ukhsa = idx)
}

## Membership of the UKHSA age bands, as the model parameter `ukhsa_band`: a
## matrix with a row for each band and a column for each age group of the
## model, 1 where the group is in the band. All zero unless the model has
## the age groups of helium_age_groups().
helium_ukhsa_band <- function(n_group) {
  groups <- helium_age_groups()
  ret <- matrix(0, length(groups$idx_ukhsa), n_group)
  if (n_group == groups$n_group) {
    for (b in seq_along(groups$idx_ukhsa)) {
      ret[b, groups$idx_ukhsa[[b]]] <- 1
    }
  }
  ret
}

example_helium_parameters <- function() {
  groups <- helium_age_groups()
  pars <- example_gas_parameters(groups$n_group)
  spline_pars <- list(b0_phi_S = 5, b1_phi_S = 2, b2_phi_S = 0.2,
                      b0_prev_A = 10, b1_prev_A = 3, b2_prev_A = 0.3,
                      b0_prev_R = 75, b1_prev_R = 2, b2_prev_R = 0.9)
  pars$prev_A <- pars$prev_R <- pars$phi_S <-  NULL
  pars$q_F_2014 <- 0.3
  pars$q_F_2020 <- 0.6
  c(pars, spline_pars)
}

##' @name helium_fitted_states
##' @title Helium fitted states
##' @return A character vector of data states to which the model is fitted
##' @export
helium_fitted_states <- function() {
  groups <- helium_age_groups()
  c("scarlet_fever_cases", "igas_inc", "daily_pharyngitis_rate",
    paste0("daily_pharyngitis_rate_", names(groups$idx_ukhsa)),
    paste0("daily_scarlet_fever_rate_", names(groups$idx_ukhsa)))
}

##' @name helium_saved_states
##' @title Helium saved states
##' @return A character vector of the model states that are of interest when
##' fitting the helium model: those compared with data, followed by some
##' additional outputs. This can be passed as `save_trajectories` to
##' [dust2::dust_likelihood_monty()].
##' @export
##' @examples
##' helium_saved_states()
helium_saved_states <- function() {
  groups <- names(helium_age_groups()$idx_ukhsa)
  c("scarlet_fever_cases", "igas_inc", "daily_gas_pharyngitis_rate",
    "etiologic_fraction",
    paste0("etiologic_fraction_", groups),
    paste0("daily_gas_pharyngitis_rate_", groups),
    paste0("daily_scarlet_fever_rate_", groups),
    "prev_R", "prev_A", "prev_class", "N", "births_inc", "net_leavers_inc",
    "infections_inc", "gas_pharyngitis_inc", "scarlet_fever_inc",
    "daily_scarlet_fever_rate", "study_share", "igas_age_share")
}

##' Compare observed and modelled data from the helium model. This is a
##' reference implementation in R of the comparison that is compiled into
##' the [model], which is what is used by [helium_filter()].
##' @title Compare observed and modelled data for the helium model
##' @param state A matrix of model states at the end of the current week,
##' with one column per particle and rows named after (at least) the fitted
##' states in [helium_saved_states()].
##' @param observed Observed data. This will be a list with elements:
##' `scarlet_fever_cases`, `igas_inc`, `daily_pharyngitis_rate`,
##' `daily_pharyngitis_rate_00`, `daily_pharyngitis_rate_01_04`,
##' `daily_pharyngitis_rate_05_14`,
##' `daily_pharyngitis_rate_15_44`, `daily_pharyngitis_rate_45_64`,
##' `daily_pharyngitis_rate_65_74`, `daily_pharyngitis_rate_75`,
##' `daily_scarlet_fever_rate_00`, `daily_scarlet_fever_rate_01_04`,
##' `daily_scarlet_fever_rate_05_14`,
##' `daily_scarlet_fever_rate_15_44`, `daily_scarlet_fever_rate_45_64`,
##' `daily_scarlet_fever_rate_65_74`, `daily_scarlet_fever_rate_75`
##' @param pars A list of parameters, as created by [model_parameters()]
##' @return A vector of log likelihoods, the same length as the number
##'   of particles (the number of columns in the modelled state)
##' @export
helium_compare <- function(state, observed, pars) {
  groups <- helium_age_groups()

  stopifnot(pars$n_group == groups$n_group)
  if (!all(helium_fitted_states() %in% names(observed))) {
    stop("missing or misnamed data")
  }

  age_groups <- names(groups$idx_ukhsa)

  obs_sf_rate <- unlist(
    observed[paste0("daily_scarlet_fever_rate_", age_groups)])
  obs_pharyngitis_rate <-
    unlist(observed[paste0("daily_pharyngitis_rate_", age_groups)])

  model_sf_rate <- state[sprintf("daily_scarlet_fever_rate_%s", age_groups), ]
  model_gas_pharyngitis_rate <-
    state[sprintf("daily_gas_pharyngitis_rate_%s", age_groups), ]

  if (all(is.na(obs_pharyngitis_rate))) {
    ## where age-disaggregation is not avaliable, use total rate
    phi_S <- state["etiologic_fraction", ]
    ll_pharyngitis <- ll_pharyngitis(observed$daily_pharyngitis_rate,
                                     state["daily_gas_pharyngitis_rate", ],
                                     phi_S, pars$k_gp)
  } else {

    phi_S <- state[sprintf("etiologic_fraction_%s", age_groups), ]
    ll_pharyngitis <- colSums(ll_pharyngitis(obs_pharyngitis_rate,
                                             model_gas_pharyngitis_rate,
                                             phi_S, pars$k_gp))
  }

  # if q_F is time-varying then need to do this in odin
  ll_sf_cases <- ll_nbinom(observed$scarlet_fever_cases,
                           state["scarlet_fever_cases", ],
                           pars$k_hpr, pars$exp_noise)

  ll_sf_rate <- colSums(ll_norm(obs_sf_rate, model_sf_rate, pars$k_gp))

  ll_igas <- ll_nbinom(observed$igas_inc, state["igas_inc", ],
                       pars$k_hpr, pars$exp_noise)

  ll <- ll_pharyngitis + ll_sf_rate + ll_sf_cases + ll_igas +
    ll_consultations(state, observed, pars, paste0("_", age_groups))
  ll
}

##' @title Prepare particle filter data for the helium model
##' @param data The data set to be used for the particle filter,
##' This is essentially a [data.frame()] with at least columns `model_week`,
##' along with the data used in [helium_compare()].
##' @param studies Optional studies of the share of pharyngitis that is GAS,
##' as returned by [helium_studies()]. If given, the model is fitted to
##' these and not to the weekly rates of consultation for pharyngitis; the
##' `parameters` of the studies must then be included in the model
##' parameters (as fixed parameters of [helium_packer()]).
##' @param igas_by_age Optional counts of invasive disease by age, as
##' returned by [helium_igas_by_age()], whose age distribution the model is
##' then fitted to; their `parameters` must likewise be included in the
##' model parameters.
##' @return A `dust_filter_data` [data.frame()] with a column `time` (in
##' days), and one column for each data stream known to the [model], prefixed
##' with `obs_`. Data streams that the helium model is not fitted to are set
##' to `NA`, as is the all-age pharyngitis rate in any week where rates by
##' age are available. If `studies` are given, all rates of consultation for
##' pharyngitis are set to `NA` and the studies are added at the last time.
##' @export
helium_prepare_data <- function(data, studies = NULL, igas_by_age = NULL) {
  if (!is.null(studies) && !inherits(studies, "helium_studies")) {
    stop("'studies' must be created by helium_studies()")
  }
  if (!is.null(igas_by_age) &&
        !inherits(igas_by_age, "helium_igas_by_age")) {
    stop("'igas_by_age' must be created by helium_igas_by_age()")
  }
  ret <- prepare_data(data, helium_fitted_states(),
                      paste0("_", ukhsa_age_group_names()), studies,
                      igas_by_age)
  nms <- sprintf("obs_daily_pharyngitis_rate_%s", ukhsa_age_group_names())
  if (is.null(studies)) {
    ## where age-disaggregation is not available, use total rate
    by_age <- rowSums(!is.na(ret[nms])) > 0
    ret$obs_daily_pharyngitis_rate[by_age] <- NA_real_
  } else {
    ## the studies replace the weekly rates of consultation for pharyngitis
    ret[c("obs_daily_pharyngitis_rate", nms)] <- NA_real_
  }
  ret
}

##' @title Create particle filter for helium model
##' @inheritParams helium_prepare_data
##' @inheritParams hydrogen_filter
##' @return a particle filter for the helium model, which can be run with
##' [dust2::dust_likelihood_run()]. Note that this does not include the
##' likelihood of the time-invariant data, see
##' [helium_constant_likelihood()].
##' @export
helium_filter <- function(data, n_particles, n_threads = 1, seed = NULL,
                          deterministic = FALSE, burnin = 0, studies = NULL,
                          igas_by_age = NULL) {
  data <- helium_prepare_data(data, studies, igas_by_age)
  create_filter(data, n_particles, n_threads, seed, deterministic, burnin)
}

##' @title Likelihood of time-invariant data for the helium model
##' @description The helium model is fitted to cross-sectional studies of the
##' etiologic fraction and of asymptomatic carriage by age, in addition to
##' the surveillance time series. This creates the likelihood of those
##' studies, to be combined with the particle filter likelihood.
##'
##' By default each study is taken to measure the model's value exactly, so
##' that the number positive is binomial. If the parameters include
##' `rho_phi_S` (for the etiologic fraction) or `rho_prev_A` (for carriage),
##' the proportion in each study instead varies around the model's value,
##' with variance `rho * p * (1 - p)`, and the number positive is
##' beta-binomial. This allows for differences between studies in setting,
##' methods and time, and stops very large studies from dominating: no study
##' is then more informative than a binomial sample of size `1 / rho`.
##' @param constant_data a list with entries `etiologic_fraction` and
##' `asymptomatic_carriage` each containing a data.frame with entries
##' `age_start`, `age_end`, `N` and `n`. `etiologic_fraction` can be left
##' out, when the studies of it are fitted with [helium_studies()].
##' @param packer A packer for the fitted parameters, as created by
##' [helium_packer()]
##' @return A [monty::monty_model()] over the fitted parameters, which can be
##' added to the model returned by [dust2::dust_likelihood_monty()]
##' @export
helium_constant_likelihood <- function(constant_data, packer) {
  force(packer)
  constant_log_likelihood <- create_constant_log_likelihood(constant_data)
  density <- function(x) {
    constant_log_likelihood(packer$unpack(x))
  }
  monty::monty_model(list(parameters = packer$names(), density = density))
}


##' @importFrom stats dbinom
create_constant_log_likelihood <- function(data) {
  force(data)

  constant_log_likelihood <- function(pars) {

    coefs <- helium_get_spline_coefficients(c("phi_S", "prev_A"), pars)

    ## (the etiologic fraction is left out when the model is instead
    ## fitted to its own share of pharyngitis that is GAS: helium_studies())
    loglik_phi_S <- 0
    if (!is.null(data$etiologic_fraction)) {
      loglik_phi_S <- with(data$etiologic_fraction, {
        p <- mean_age_spline(age_start, age_end, coefs$phi_S,
                             age_spline_gamma_dist)
        ll_studies(n, N, p, pars$rho_phi_S)})
    }
    loglik_prev_A <- with(data$asymptomatic_carriage, {
      p <- mean_age_spline(age_start, age_end, coefs$prev_A,
                           age_spline_gamma_dist)
      ll_studies(n, N, p, pars$rho_prev_A)})

    sum(loglik_phi_S) + sum(loglik_prev_A)
  }

  constant_log_likelihood
}

## Log likelihood of studies that each found `n` positive of `N` people,
## where the model expects a proportion `p`. If `rho` is not given (or is
## zero) the studies are taken to measure `p` exactly, so the number positive
## is binomial. Otherwise the proportion in each study varies around `p`,
## as studies differ in their setting, methods and time, and the number
## positive is beta-binomial: the proportion in a study has mean `p` and
## variance `rho * p * (1 - p)`, so that `rho` (between 0 and 1) is the
## share of the variance of a single observation that is between studies.
## However large a study, it then cannot be more informative than a
## binomial sample of size 1 / rho.
ll_studies <- function(n, N, p, rho = NULL) {
  if (is.null(rho) || rho == 0) {
    return(dbinom(n, N, p, log = TRUE))
  }
  assert_unit_interval(rho)
  ret <- rep(-Inf, length(n))
  ok <- p > 0 & p < 1
  a <- p[ok] * (1 - rho) / rho
  b <- (1 - p[ok]) * (1 - rho) / rho
  ret[ok] <- lchoose(N[ok], n[ok]) + lbeta(n[ok] + a, N[ok] - n[ok] + b) -
    lbeta(a, b)
  ## with no variation in the proportion expected, all or none are positive
  ret[!ok] <- dbinom(n[!ok], N[!ok], p[!ok], log = TRUE)
  ret
}


helium_get_spline_coefficients <- function(name, pars, prefix = "b") {
  ret <- lapply(name, function(nm) {
    nms <- grep(sprintf("%s[0-9+]_%s", prefix, nm), names(pars), value = TRUE)
    unlist(pars[sort(nms)])
  })
  names(ret) <- name
  ret
}

##' @title Create transform function for helium model
##' @description The fitted parameters can include `rel_igas_<band>` for the
##' bands of age of [helium_igas_age_bands()]: the risk of invasive disease
##' on exposure in that band, relative to `p_I`. A band with no such
##' parameter has a relative risk of one. Alternatively they can include
##' `igas_age_infant`, `igas_age_decline` and `igas_age_rise`, the
##' parameters of [igas_age_curve()], which then gives the risk in every
##' age group relative to `p_I` (the risk at the age of 30). With these,
##' `igas_age_adult` can be given too, for a risk of adult life that does
##' not change with age.
##'
##' They can also include `rel_scarlet_fever_<band>` for the UKHSA bands of
##' age (`00`, `01_04`, `05_14`, `15_44`, `45_64`, `65_74` and `75`): the
##' probability that a symptomatic infection becomes scarlet fever in that
##' band, relative to `p_F` (and in addition to the effect of the exposure
##' class). A band with no such parameter has a relative probability of
##' one. Scarlet fever is uncommon in infants, who have had few infections
##' and so, by exposure alone, would have the most.
##' @inheritParams hydrogen_create_transform
##' @return A function that converts a list of fitted parameters into the
##' list of parameters required by the [model]
##' @export
helium_create_transform <- function(demographic_pars) {
  ## evaluate now, so that the transform does not depend on the calling
  ## environment (e.g. when it is sent to another process)
  force(demographic_pars)

  transform <- function(pars) {
    pars <- as.list(pars)

    groups <- helium_age_groups()
    pars$n_group <- groups$n_group

    # calculate age splines using gamma method; the initial prevalence of
    # complete immunity is optional, and is zero if it has no coefficients
    nms <- c("phi_S", "prev_A", "prev_R")
    coefs <- helium_get_spline_coefficients(nms, pars)
    coefs <- coefs[lengths(coefs) > 0]
    pars[names(coefs)] <-
      lapply(coefs, mean_age_spline, age_start = groups$age_start,
             age_end = groups$age_end - 1, spline = age_spline_gamma_dist)

    ## the risk of invasive disease on exposure, where it differs by age
    pars$rel_igas <- helium_rel_igas(pars)

    ## the probability of scarlet fever, where it differs by age
    pars$rel_scarlet_fever_age <- helium_rel_scarlet_fever(pars)

    ## time-varying rate of reporting SF
    pars$q_F <- reporting_probability(pars$q_F_2014, pars$q_F_2020)

    model_parameters(pars, demographic_pars = demographic_pars)
  }

  transform
}

##' @title Create parameter packer for helium model
##' @inheritParams hydrogen_packer
##' @return A [monty::monty_packer()] that unpacks a vector of fitted
##' parameters into the list of parameters required by the [model], for use
##' with [dust2::dust_likelihood_monty()]
##' @export
helium_packer <- function(names, demographic_pars, fixed = NULL) {
  create_packer(names, helium_create_transform(demographic_pars), fixed)
}

## The probability of scarlet fever relative to p_F by age group of the
## model, from the parameters rel_scarlet_fever_<band>; NULL if there are
## none
helium_rel_scarlet_fever <- function(pars) {
  groups <- helium_age_groups()
  bands <- groups$idx_ukhsa
  nms <- paste0("rel_scarlet_fever_", names(bands))
  unknown <- setdiff(grep("^rel_scarlet_fever_", names(pars), value = TRUE),
                     c(nms, "rel_scarlet_fever_age"))
  if (length(unknown) > 0) {
    stop(sprintf("unknown parameter %s: the bands of age are %s",
                 paste(sprintf("'%s'", unknown), collapse = ", "),
                 paste(names(bands), collapse = ", ")))
  }
  if (!any(nms %in% names(pars))) {
    return(pars$rel_scarlet_fever_age)
  }
  ret <- rep(1, groups$n_group)
  for (i in which(nms %in% names(pars))) {
    ret[bands[[i]]] <- pars[[nms[[i]]]]
  }
  ret
}
