##' @name check_gas_parameters
##' @title Check model parameters are within permitted ranges
##' @description Check model parameters are within permitted ranges
##' @param pars a named list of model parameters
##' @param n_group the number of model age-groups, defaults to 1
##' @return NULL
##' @export

check_gas_parameters <- function(pars, n_group = 1) {
  pars$n_class <- pars$n_class %||% 1
  no_study <- no_study_parameters(n_group)
  for (nm in names(no_study)) {
    pars[[nm]] <- pars[[nm]] %||% no_study[[nm]]
  }
  pars$gamma_school <- pars$gamma_school %||% matrix(0, n_group, n_group)
  pars$school_open <- pars$school_open %||% 1
  pars$kappa_school <- pars$kappa_school %||% 0
  pars$ukhsa_band <- pars$ukhsa_band %||% helium_ukhsa_band(n_group)
  no_igas <- no_igas_age_parameters(n_group)
  for (nm in names(no_igas)) {
    pars[[nm]] <- pars[[nm]] %||% no_igas[[nm]]
  }
  with(pars, {
    assert_positive_integer(n_class, 1)
    assert_nonnegative(rel_susceptibility, n_class)
    assert_dim(p_symptoms, c(n_group, n_class))
    assert_unit_interval(p_symptoms)
    assert_dim(p_scarlet_fever, c(n_group, n_class))
    assert_unit_interval(p_scarlet_fever)
    assert_nonnegative(beta, 1)
    assert_nonnegative(sigma, 1)
    assert_positive(t_s, 1)
    assert_unit_interval(p_R, 1)
    assert_unit_interval(p_I, 1)
    assert_positive(delta_A, 1)
    assert_positive(delta_E, 1)
    assert_positive(delta_S, 1)
    assert_positive(delta_P, 1)
    assert_positive(delta_F, 1)
    assert_nonnegative(delta_R, 1)
    assert_positive_integer(k_A, 1)
    assert_positive_integer(k_E, 1)
    assert_positive_integer(k_S, 1)
    assert_positive_integer(k_P, 1)
    assert_positive_integer(k_F, 1)
    assert_positive_integer(k_R, 1)
    assert_unit_interval(theta_A, 1)
    assert_nonnegative_integer(alpha)
    assert_nonnegative_integer(U0, n_group * n_class)
    assert_nonnegative_integer(A0, n_group * n_class * k_A)
    assert_nonnegative_integer(E0, n_group * n_class * k_E)
    assert_nonnegative_integer(S0, n_group * n_class * k_S)
    assert_nonnegative_integer(P0, n_group * n_class * k_P)
    assert_nonnegative_integer(F0, n_group * n_class * k_F)
    assert_nonnegative_integer(R0, n_group * n_class * k_R)
    assert_dim(U0, c(n_group, n_class))
    assert_dim(A0, c(n_group, n_class, k_A))
    assert_dim(E0, c(n_group, n_class, k_E))
    assert_dim(S0, c(n_group, n_class, k_S))
    assert_dim(P0, c(n_group, n_class, k_P))
    assert_dim(F0, c(n_group, n_class, k_F))
    assert_dim(R0, c(n_group, n_class, k_R))
    assert_dim(gamma, c(n_group, n_group))
    assert_nonnegative(gamma)
    if (!isTRUE(all.equal(unname(gamma), t(unname(gamma))))) {
      stop("'gamma' must be symmetric")
    }
    assert_nonnegative(r_age, n_group)
    assert_dim(ukhsa_band, c(7, n_group))
    if (!is.matrix(omega) || nrow(omega) != n_group) {
      stop("'omega' must be a matrix with a row for each age group")
    }
    assert_dim(gamma_school, c(n_group, n_group))
    assert_nonnegative(gamma_school)
    if (any(gamma_school > gamma)) {
      stop("'gamma_school' must not be greater than 'gamma'")
    }
    if (!isTRUE(all.equal(unname(gamma_school), t(unname(gamma_school))))) {
      stop("'gamma_school' must be symmetric")
    }
    assert_unit_interval(school_open)
    assert_unit_interval(kappa_school, 1)
    assert_nonnegative(rel_igas, n_group)
    assert_positive_integer(n_igas_age, 1)
    assert_positive_integer(igas_age_n_day, 1)
    assert_dim(igas_age_group, c(n_igas_age, n_group))
    assert_unit_interval(igas_age_group)
    assert_dim(igas_age_window, c(n_igas_age, igas_age_n_day))
    assert_unit_interval(igas_age_window)
    assert_positive_integer(n_study, 1)
    assert_dim(study_weight, c(n_study, n_group))
    assert_unit_interval(study_weight)
    assert_nonnegative(all_cause_rate, n_group)
    assert_unit_interval(share_window)
  })
}

example_gas_parameters <- function(n_group = 1) {
  list(prev_A = rep(0.1, n_group),
       prev_R = rep(0.5, n_group),
       n_group = n_group,
       beta = 2,
       sigma = 0.6,
       t_s = 100,
       p_S = 0.6,
       p_R = 0.3,
       p_I = 0.0001,
       p_F = 0.001,
       p_T = 1,
       delta_A = 30,
       delta_R = 365 * 5,
       k_gp = 1,
       k_hpr = 1,
       theta_A = 1,
       phi_S = rep(0.25, n_group),
       q_F = 0.3)
}

##' @name example_parameters
##' @title Example of transformed model parameters for use in testing
##' @inheritParams check_gas_parameters
##' @return A list of named model parameters
##' @export
example_parameters <- function(n_group = 1) {
  pars <- example_gas_parameters(n_group)
  model_parameters(pars)
}

##' @name no_gas_parameters
##' @title Model parameters with no gas for use in testing
##' @description Model parameters with no gas for use in testing
##' @inheritParams example_parameters
##' @return A list of named model parameters
no_gas_parameters <- function(n_group = 1) {
  pars <- list(prev_A = rep(0, n_group),
               prev_R = rep(0, n_group),
               n_group = n_group,
               beta = 0,
               sigma = 0,
               t_s = 1,
               p_S = 0,
               p_R = 0,
               p_I = 0,
               p_F = 0,
               p_T = 0,
               delta_A = 1,
               delta_R = 1,
               delta_E = 1,
               delta_I = 1,
               delta_S = 1,
               delta_F = 1,
               theta_A = 0,
               phi_S = rep(1, n_group),
               q_F = 0)
}

##' @name model_parameters
##' @title Model parameters
##' @description Create the list of parameters required by the [model] from
##'   the parameters that describe GAS.
##'
##'   Immunity is described by two mechanisms, either or both of which can
##'   be used:
##'
##'   * Partial immunity that accumulates with exposure. The population is
##'     divided into `n_class` exposure classes by the number of infections
##'     that each person has completed. Each completed infection (with or
##'     without symptoms) multiplies susceptibility to infection by `eta_U`,
##'     the probability that an infection is symptomatic by `eta_S`, and
##'     the probability that a symptomatic infection becomes scarlet fever
##'     by `eta_F`, up to `n_class - 1` infections. The effect of each class
##'     can instead be given directly, as vectors `rel_susceptibility`,
##'     `rel_symptoms` and `rel_scarlet_fever`.
##'     The default, one class, has no partial immunity.
##'
##'     The probability of scarlet fever can also differ by age group: it is
##'     multiplied by `rel_scarlet_fever_age` (a value for each age group),
##'     if that is given.
##'
##'     The model itself takes the probability that an infection is
##'     symptomatic and the probability that a symptomatic infection
##'     becomes scarlet fever as matrices with a row for each age group and
##'     a column for each exposure class, `p_symptoms` and
##'     `p_scarlet_fever`. These are made here from `p_S` and `p_F`, which
##'     are the probabilities for people who have never been infected, and
##'     the effects above (which are not returned). Either matrix can
##'     instead be given, and is then used as it is.
##'   * A period of complete immunity (lasting `delta_R` days on average)
##'     that follows every symptomatic infection, and a proportion `p_R` of
##'     asymptomatic infections. The default, a duration of zero, has none.
##' @param gas_pars A list of named model parameters. Those describing
##'   immunity (`n_class`, `eta_U`, `eta_S`, `eta_F`, `delta_R`, `p_R` and
##'   `prev_R`)
##'   are optional.
##' @param initial_pars default NULL uses [initial_parameters()] to
##' calculate the starting position
##' @param demographic_pars default NULL uses `demographic_parameters()`)
##' @inheritParams check_gas_parameters
##' @return A list of all model parameters
##' @export
model_parameters <- function(gas_pars, initial_pars = NULL,
                             demographic_pars = NULL, n_group = NULL) {
  n_group <- n_group %||% (gas_pars$n_group  %||% 1)
  demographic_pars <- demographic_pars %||% demographic_parameters(n_group)
  pars <- c(demographic_pars, gas_pars)

  ## the net rates of leaving the population can vary by day; rates that do
  ## not are given as a vector, with a value for each age group
  if (!is.matrix(pars$omega)) {
    pars$omega <- matrix(pars$omega, ncol = 1)
  }
  ## the rate of ageing out of each age group; a single rate applies to all
  if (length(pars$r_age) == 1) {
    pars$r_age <- rep(pars$r_age, n_group)
  }

  pars$exp_noise <- 1e6 # exponential noise parameter for observation dist

  # add fixed model parameters (i.e. not fitted)
  pars$delta_E <- 2.1 # mean days in incubation period
  pars$delta_S <- 4.3 # mean days with pharyngitis symptoms
  pars$delta_P <- 1.6 # mean days pharyngitis -> scarlet fever
  pars$delta_F <- 6   # mean days with scarlet fever

  pars$k_A <- 1
  pars$k_E <- 1
  pars$k_S <- 2
  pars$k_P <- 1
  pars$k_F <- 2
  pars$k_R <- 1

  ## immunity; defaults are used only where not supplied: one exposure class
  ## (no partial immunity) and no period of complete immunity
  pars$n_class <- pars$n_class %||% 1
  pars$rel_susceptibility <- pars$rel_susceptibility %||%
    exposure_effect(pars$eta_U %||% 1, pars$n_class)
  pars$delta_R <- pars$delta_R %||% 0
  pars$p_R <- pars$p_R %||% 0
  pars$prev_R <- pars$prev_R %||% rep(0, n_group)

  ## the probability that an infection is symptomatic, and that a
  ## symptomatic infection becomes scarlet fever, by age group and class
  pars <- class_probabilities(pars, n_group)

  ## observation parameters; defaults are used only where not supplied
  pars$k_gp <- pars$k_gp %||% 1
  pars$k_hpr <- pars$k_hpr %||% 1
  pars$k_gp_sf <- pars$k_gp_sf %||% 1
  pars$gp_sf_background <- pars$gp_sf_background %||% 0

  ## the etiologic fraction is only needed for fitting to the rates of
  ## consultation for pharyngitis
  pars$phi_S <- pars$phi_S %||% rep(1, n_group)

  ## the UKHSA age bands that each age group belongs to
  pars$ukhsa_band <- pars$ukhsa_band %||% helium_ukhsa_band(n_group)

  ## school holidays; by default they have no effect on contact
  pars$gamma_school <- pars$gamma_school %||% matrix(0, n_group, n_group)
  pars$school_open <- pars$school_open %||% 1
  pars$kappa_school <- pars$kappa_school %||% 0

  ## invasive disease by age; by default the same risk at every age, and
  ## no observations
  no_igas <- no_igas_age_parameters(n_group)
  for (nm in names(no_igas)) {
    pars[[nm]] <- pars[[nm]] %||% no_igas[[nm]]
  }

  ## studies of the share of pharyngitis that is GAS; by default none
  no_study <- no_study_parameters(n_group)
  for (nm in names(no_study)) {
    pars[[nm]] <- pars[[nm]] %||% no_study[[nm]]
  }

  initial_pars <- initial_pars %||% initial_parameters(pars)
  pars <- c(pars, initial_pars)
  check_gas_parameters(pars, n_group)
  pars
}

## The probabilities that an infection is symptomatic (p_symptoms) and that
## a symptomatic infection becomes scarlet fever (p_scarlet_fever) as the
## model takes them: matrices with a row for each age group and a column for
## each exposure class. The parameters that they are made from, other than
## p_S and p_F, are removed.
##
## Each is the probability for people who have never been infected (p_S or
## p_F) multiplied by an effect of each exposure class: rel_symptoms or
## rel_scarlet_fever if given, or else that of eta_S or eta_F (see
## exposure_effect()). The probability of scarlet fever is also multiplied
## by an effect of each age group, rel_scarlet_fever_age, if that is given.
## A matrix that is given is used as it is.
class_probabilities <- function(pars, n_group) {
  n_class <- pars$n_class
  effect <- function(rel, eta) {
    value <- pars[[rel]] %||% exposure_effect(pars[[eta]] %||% 1, n_class)
    assert_nonnegative(value, n_class, rel)
  }
  age <- pars[["rel_scarlet_fever_age"]] %||% rep(1, n_group)
  assert_nonnegative(age, n_group, "rel_scarlet_fever_age")
  if (is.null(pars[["p_symptoms"]])) {
    assert_unit_interval(pars[["p_S"]], 1, "p_S")
    pars$p_symptoms <- outer(
      rep(1, n_group), pars[["p_S"]] * effect("rel_symptoms", "eta_S"))
  }
  if (is.null(pars[["p_scarlet_fever"]])) {
    assert_unit_interval(pars[["p_F"]], 1, "p_F")
    pars$p_scarlet_fever <- outer(
      age, pars[["p_F"]] * effect("rel_scarlet_fever", "eta_F"))
  }
  pars[c("rel_symptoms", "rel_scarlet_fever", "rel_scarlet_fever_age")] <- NULL
  pars
}

##' @name demographic_parameters
##' @title Demographic model parameters
##' @description Demographic model parameters
##' @inheritParams check_gas_parameters
##' @return A list of demographic parameters
##' @export
demographic_parameters <- function(n_group = 1) {
  N0 <- 56e6 # England population
  x <- 11000 # births and deaths per week - i.e. 572000 per year
  # convert annual mortality to weekly
  N0 <- round(rep(N0 / n_group, n_group))
  ## uniform mixing, with one contact per person per day: the pairwise
  ## contact intensity is the same between any two people
  list(N0 = N0,
       alpha = round(x),
       omega = rep(x / sum(N0), n_group),
       r_age = 0,
       gamma = matrix(1 / sum(N0), n_group, n_group))
}

##' @name initial_parameters
##' @title Initial conditions for the model
##' @description Initial conditions for the model. A proportion `prev_A` of
##'   each age group starts as asymptomatic carriers, and a proportion
##'   `prev_R` of the rest starts with complete immunity; nobody starts with
##'   symptoms. Every compartment is divided between the exposure classes in
##'   the proportions given by [initial_exposure()].
##'
##'   Where there is more than one exposure class, `prev_A` is taken to be
##'   the mean prevalence of carriage over the year, which is what
##'   [initial_exposure()] requires. The number of carriers at the start is
##'   then adjusted to the point of the season that the model starts at (day
##'   `t0`), using [seasonal_carriage()], so that the model starts on its
##'   seasonal cycle. With a single class `prev_A` is the prevalence at the
##'   start. Either can be changed with `prev_A_mean`.
##' @param pars A parameter list containing `N0`, `prev_A` and `prev_R`,
##'   and, if there is more than one exposure class (`n_class`), the
##'   parameters required by [initial_exposure()]. If `prev_A_mean` is
##'   `TRUE` (the default with more than one exposure class) then `prev_A`
##'   is the mean prevalence of carriage over the year, and `sigma`, `t_s`
##'   and `delta_A` are also required; if `FALSE` it is the prevalence at
##'   the start.
##' @return A named list of initial model states: `U0` (a matrix with a row
##'   for each age group and a column for each exposure class), and `A0`,
##'   `E0`, `S0`, `P0`, `F0` and `R0` (arrays with a third dimension for the
##'   stages of each compartment)
##' @export
initial_parameters <- function(pars) {

  # check parameters
  assert_nonnegative_integer(pars$N0)
  n_group <- length(pars$N0)
  n_class <- pars$n_class %||% 1
  assert_positive_integer(n_class, 1)
  prev_R <- pars$prev_R %||% rep(0, n_group)
  assert_unit_interval(pars$prev_A, n_group)
  assert_unit_interval(prev_R, n_group)
  if (any(prev_R > 0) && (pars$delta_R %||% 0) == 0) {
    stop("'prev_R' must be 0 when there is no period of complete immunity ",
         "('delta_R' is 0)")
  }

  ## proportion of each age group in each exposure class
  p <- if (n_class == 1) matrix(1, n_group, 1) else initial_exposure(pars)

  ## divide the number in each stage of a compartment between the classes
  by_class <- function(n, k) {
    array(rep(split_by_proportion(n, p), k), c(n_group, n_class, k))
  }
  empty <- function(k) {
    array(0, c(n_group, n_class, k))
  }

  ## carriage at the start: as given, or its mean over the year adjusted
  ## to the point of the season at which the model starts
  prev_A <- pars$prev_A
  if (pars$prev_A_mean %||% (n_class > 1)) {
    season <- seasonal_carriage(pars$t0 %||% 0, pars$sigma, pars$t_s,
                                pars$delta_A)
    prev_A <- pmin(prev_A * season, 1)
  }

  ret <- list()
  # set initial asymptomatic prevalence and prevalence of immunity
  n_A <- round(pars$N0 * prev_A / pars$k_A)
  n_R <- round((pars$N0 - n_A * pars$k_A) * prev_R / pars$k_R)
  ret$A0 <- by_class(n_A, pars$k_A)
  ret$E0 <- empty(pars$k_E)
  ret$S0 <- empty(pars$k_S)
  ret$P0 <- empty(pars$k_P)
  ret$F0 <- empty(pars$k_F)
  ret$R0 <- by_class(n_R, pars$k_R)

  # set initial uninfecteds
  ret$U0 <- split_by_proportion(
    pars$N0 - n_A * pars$k_A - n_R * pars$k_R, p)

  ret
}
