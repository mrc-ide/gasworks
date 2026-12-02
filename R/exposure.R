## Exposure classes: partial immunity that accumulates with infection.
##
## The model divides the population by the number of infections each person
## has completed (see inst/odin/model.R). The functions here turn the
## parameters that describe immunity into the vectors that the model uses,
## and work out how the population is spread between the classes at the
## start.

## Effect of previous infections on susceptibility, on the probability of
## symptoms or on the probability of scarlet fever, by exposure class: each
## completed infection multiplies it by eta, so that the classes have 1,
## eta, eta^2, ...
exposure_effect <- function(eta, n_class) {
  assert_unit_interval(eta, 1)
  eta^(seq_len(n_class) - 1)
}

##' @title Initial distribution of the population between exposure classes
##' @description Calculate the proportion of each age group that is in each
##'   exposure class at the start of the model.
##'
##'   The number of infections that a person has had is not observed, so the
##'   starting position is derived from the other parameters, as the
##'   stationary distribution of a "catalytic" model: people are born into
##'   the first class, age through the age groups at the rate used by the
##'   model, and move up a class each time they complete an infection. This
##'   assumes that each age group has always experienced the force of
##'   infection implied by the initial prevalence of carriage:
##'
##'   * The force of infection on each age group is `beta` multiplied by the
##'     per-capita contact matrix (the pairwise contact intensity `gamma`
##'     multiplied by the size of each age group) and the infectious
##'     prevalence in each age group.
##'     That prevalence is the initial prevalence of carriage `prev_A`
##'     (weighted by `theta_A`) plus the prevalence of symptomatic infection
##'     that would accompany it in a steady state.
##'   * A person in class `k` is infected at that force of infection
##'     multiplied by `rel_susceptibility[k]`, and joins the next class once
##'     the infection (and any period of complete immunity) is over. The
##'     last class is absorbing.
##'
##'   The symptomatic prevalence depends on which classes infections occur
##'   in, and so on the answer; the equations are solved by iteration.
##'
##'   This is an approximation to the model's own equilibrium. It takes no
##'   account of seasonality, so `prev_A` must be the mean prevalence of
##'   carriage over the year, and not that at one point of the season (see
##'   [seasonal_carriage()]). Differences between age groups in the time
##'   since their members were in younger groups are represented only
##'   through the model's own (exponential) ageing.
##' @param pars A list of model parameters containing `n_class`, `N0`,
##'   `prev_A`, `beta`, `gamma`, `theta_A`, `p_symptoms` and
##'   `p_scarlet_fever` (each a matrix with a row for each age group and a
##'   column for each exposure class, as made by [model_parameters()]),
##'   `p_R`, the durations
##'   `delta_A`, `delta_E`, `delta_S`, `delta_P`, `delta_F` and `delta_R`,
##'   `rel_susceptibility`, `alpha` and `r_age`
##' @return A matrix with a row for each age group and a column for each
##'   exposure class, whose rows sum to 1
##' @export
##' @examples
##' ## three classes, with susceptibility halved by each infection
##' pars <- example_parameters()
##' pars$n_class <- 3
##' pars$rel_susceptibility <- c(1, 0.5, 0.25)
##' pars$p_symptoms <- matrix(pars$p_S, 1, 3)
##' pars$p_scarlet_fever <- matrix(pars$p_F, 1, 3)
##' initial_exposure(pars)
initial_exposure <- function(pars) {
  n_class <- pars$n_class
  n_group <- length(pars$N0)
  if (n_class == 1) {
    return(matrix(1, n_group, 1))
  }
  s <- pars$rel_susceptibility
  ## probability that an infection is symptomatic, and that a symptomatic
  ## infection becomes scarlet fever, by age group and class
  q <- pars$p_symptoms
  p_F <- pars$p_scarlet_fever

  ## Mean time (in weeks) from infection to returning to the uninfected
  ## compartment, by age group and class
  delta_R <- pars$delta_R
  symptomatic <- pars$delta_E + (1 - p_F) * pars$delta_S +
    p_F * (pars$delta_P + pars$delta_F) + delta_R
  asymptomatic <- pars$delta_A + pars$p_R * delta_R
  episode <- (q * symptomatic + (1 - q) * asymptomatic) / 7

  ## Rate (per week) at which each age group is replenished: by births for
  ## the youngest, and by ageing from the group below for the others
  r_age <- rep_len(pars$r_age, n_group)
  inflow <- c(pars$alpha[[1]], r_age[-n_group] * pars$N0[-n_group])
  turnover <- ifelse(pars$N0 > 0, inflow / pars$N0, 0)

  ## Symptomatic infection accompanying carriage in a steady state. An
  ## infection in class k leads to q * infectious days of infectious
  ## symptoms on average, and to carriage with probability 1 - q. So for each
  ## day of carriage there are `ratio / delta_A` days of infectious symptoms,
  ## where `ratio` is the mean of the first over the mean of the second,
  ## over the infections in an age group.
  infectious <- (1 - p_F) * pars$delta_S + p_F * pars$delta_P
  carriage <- pars$prev_A
  force_of_infection <- function(ratio) {
    prevalence <- carriage * (pars$theta_A + ratio / pars$delta_A)
    ## (per-capita contacts with age group j are gamma[i, j] * N[j])
    pars$beta * c(mean_contact(pars) %*% (prevalence * pars$N0))
  }

  ## Class distribution by age group given that ratio in each age group
  distribution <- function(ratio) {
    foi <- force_of_infection(ratio)
    ret <- matrix(0, n_group, n_class)
    from_below <- c(1, rep(0, n_class - 1))
    for (i in seq_len(n_group)) {
      ret[i, ] <- exposure_stationary(from_below, turnover[[i]],
                                      foi[[i]] * s, episode[i, ])
      from_below <- ret[i, ]
    }
    ret
  }

  ## The ratio in each age group, given its class distribution (where every
  ## infection is symptomatic, carriage does not arise from infection, and
  ## the ratio is as large as can be represented)
  symptomatic_days <- function(p) {
    infections <- p * rep(s, each = n_group)
    days <- rowSums(infections * q * infectious)
    carriers <- rowSums(infections * (1 - q))
    ifelse(days > 0, days / pmax(carriers, days * 1e-12), 0)
  }

  first_class <- cbind(rep(1, n_group), matrix(0, n_group, n_class - 1))
  ratio <- symptomatic_days(first_class)
  for (iteration in seq_len(200)) {
    ratio_next <- symptomatic_days(distribution(ratio))
    converged <- max(abs(ratio_next - ratio)) <= 1e-12 * max(ratio, 1)
    ratio <- (ratio + ratio_next) / 2
    if (converged) {
      break
    }
  }
  distribution(ratio)
}

## Stationary distribution between exposure classes of a group of people
## who arrive distributed as `arrivals`, leave at rate `turnover`, are
## infected at rate `infection` (by class) and return to the next class a
## mean of `episode` later (by class). The last class is absorbing.
##
## For each class in turn, those who enter it (as arrivals, or from the class
## below) either leave the group from it or move on to the next class, in
## proportion to the two rates. If nobody leaves the group (turnover of
## zero), everybody ends up in the first class that they cannot move on from.
exposure_stationary <- function(arrivals, turnover, infection, episode) {
  n_class <- length(arrivals)
  ## rate of moving up a class: the mean time to do so is the time to be
  ## infected plus the length of the episode
  progression <- ifelse(infection > 0, 1 / (1 / infection + episode), 0)
  progression[[n_class]] <- 0

  ret <- numeric(n_class)
  from_below <- 0
  for (k in seq_len(n_class)) {
    entering <- arrivals[[k]] + from_below
    total <- turnover + progression[[k]]
    if (total > 0) {
      ret[[k]] <- entering * turnover / total
      from_below <- entering * progression[[k]] / total
    } else {
      ret[[k]] <- entering
      from_below <- 0
    }
  }
  ret
}

## Divide each of a vector of whole numbers between classes in proportion
## to the rows of `p`, giving whole numbers that sum to the original (the
## remainder after rounding down goes to the classes that lost the largest
## fractions).
split_by_proportion <- function(n, p) {
  ret <- matrix(0, length(n), ncol(p))
  for (i in seq_along(n)) {
    x <- n[[i]] * p[i, ]
    ret[i, ] <- floor(x)
    remainder <- n[[i]] - sum(ret[i, ])
    if (remainder > 0) {
      add <- order(ret[i, ] - x)[seq_len(remainder)]
      ret[i, add] <- ret[i, add] + 1
    }
  }
  ret
}

##' @title Prevalence of carriage through the season
##' @description The prevalence of carriage at a point of the season,
##'   relative to its mean over the year, where transmission varies through
##'   the year as `1 + sigma * cos(2 * pi * (time - t_s) / 365.25)`.
##'
##'   Where infection is endemic each infection on average replaces itself,
##'   so that prevalence neither grows nor shrinks at the mean rate of
##'   transmission. While transmission is a proportion `x` above its mean,
##'   prevalence then grows at rate `x / delta_A`, where `delta_A` is how
##'   long people carry (and so transmit) for. Prevalence therefore follows
##'   `exp(k * sin(2 * pi * (time - t_s) / 365.25))` with
##'   `k = sigma * 365.25 / (2 * pi * delta_A)`: it peaks a quarter of a year
##'   after transmission does, and varies more the shorter carriage is. Its
##'   mean over the year is the modified Bessel function `I0(k)`.
##'
##'   This is an approximation, which ignores the depletion and
##'   replenishment of those who are susceptible through the year, and
##'   differences between age groups.
##' @param time Time in days, on the scale that `t_s` is given in
##' @param sigma The amplitude of seasonal transmission
##' @param t_s The day on which transmission peaks
##' @param delta_A The mean duration of carriage, in days
##' @return The prevalence of carriage at each of `time`, relative to its
##'   mean over the year
##' @export
##' @examples
##' ## through a year in which transmission peaks on day 100
##' seasonal_carriage(seq(0, 360, by = 30), sigma = 0.5, t_s = 100,
##'                   delta_A = 60)
seasonal_carriage <- function(time, sigma, t_s, delta_A) {
  assert_nonnegative(sigma, 1)
  assert_positive(delta_A, 1)
  w <- 2 * pi / 365.25
  k <- sigma / (w * delta_A)
  ## (scaled so that neither part overflows where carriage is very short)
  exp(k * (sin(w * (time - t_s)) - 1)) / besselI(k, 0, expon.scaled = TRUE)
}

## The contact matrix averaged over the school calendar: contacts made at
## school are reduced by the proportion kappa_school on the days that
## schools are closed (see the model)
mean_contact <- function(pars) {
  if (is.null(pars$gamma_school) || is.null(pars$school_open)) {
    return(pars$gamma)
  }
  closed <- mean(1 - pars$school_open)
  pars$gamma - (pars$kappa_school %||% 0) * closed * pars$gamma_school
}
