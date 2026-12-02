##' @title Invasive disease by age
##' @description Prepare counts of invasive disease (iGAS) by age for fitting
##' the age-structured model. Each observation is the number of cases
##' reported in a band of ages over a period. The observations of a period
##' must between them cover every age once, and the model is compared with
##' the proportion of the period's cases that fall in each band: only the age
##' distribution is fitted, as the number of cases is fitted through the
##' weekly count at all ages.
##'
##' The risk of invasive disease on exposure can differ by age: either
##' between bands of age, through parameters named `rel_igas_<band>` for the
##' bands of [helium_igas_age_bands()], each relative to `p_I`, or along a
##' curve with three or four parameters (see [igas_age_curve()] and
##' [helium_create_transform()]).
##' @param data The surveillance data, as passed to [helium_filter()], with
##' a column `model_week`: the observations must fall within the period it
##' covers.
##' @param observations A data.frame with one row per observation and
##' columns `start` and `end` (the first and last day of the period, as
##' dates), `age_start` and `age_end` (the ages included, in years,
##' inclusive, which must be whole age groups of the model) and `cases` (the
##' number of cases, which is rounded).
##' @return A list of class `helium_igas_by_age` with elements `parameters`,
##' the model parameters that describe the observations (to be given to
##' [helium_packer()] as fixed parameters), and `data`, the observations
##' with the total number of cases of their period (`total`).
##' @export
helium_igas_by_age <- function(data, observations) {
  if (!"model_week" %in% names(data)) {
    stop("missing or misnamed data: model_week")
  }
  msg <- setdiff(c("start", "end", "age_start", "age_end", "cases"),
                 names(observations))
  if (length(msg) > 0) {
    stop("missing or misnamed columns in 'observations': ",
         paste(msg, collapse = ", "))
  }
  if (nrow(observations) == 0) {
    stop("'observations' must have at least one row")
  }
  obs <- as.data.frame(observations)
  obs$start <- as.Date(obs$start)
  obs$end <- as.Date(obs$end)
  if (any(obs$end < obs$start)) {
    stop("'end' must not be before 'start'")
  }
  assert_nonnegative(obs$cases)
  obs$cases <- round(obs$cases)

  ## The days of each observation, counted from day zero
  n_day <- max(data$model_week) * 7
  from <- as.numeric(obs$start - model_date(0))
  to <- as.numeric(obs$end - model_date(0))
  if (any(from < 0 | to >= n_day)) {
    stop("observations must be within the period of the data, ",
         model_date(0), " to ", model_date(n_day - 1))
  }
  window <- t(vapply(seq_len(nrow(obs)), function(i) {
    as.numeric(seq_len(n_day) - 1 >= from[[i]] & seq_len(n_day) - 1 <= to[[i]])
  }, numeric(n_day)))

  ## The age groups of each observation
  groups <- helium_age_groups()
  group <- t(vapply(seq_len(nrow(obs)), function(i) {
    included <- groups$age_start >= obs$age_start[[i]] &
      groups$age_end <= obs$age_end[[i]] + 1
    whole <- obs$age_start[[i]] %in% groups$age_start &&
      (obs$age_end[[i]] + 1) %in% c(groups$age_end, Inf) || (
        obs$age_start[[i]] %in% groups$age_start &&
          obs$age_end[[i]] + 1 >= max(groups$age_end))
    if (!whole || !any(included)) {
      stop(sprintf("ages %s to %s are not whole age groups of the model",
                   obs$age_start[[i]], obs$age_end[[i]]))
    }
    as.numeric(included)
  }, numeric(groups$n_group)))

  ## The total of each period, whose observations must cover every age once
  period <- paste(obs$start, obs$end)
  obs$total <- NA_real_
  for (p in unique(period)) {
    i <- period == p
    if (!all(colSums(group[i, , drop = FALSE]) == 1)) {
      stop(sprintf(
        "the observations for %s to %s must cover every age once",
        obs$start[i][[1]], obs$end[i][[1]]))
    }
    obs$total[i] <- sum(obs$cases[i])
  }

  list(parameters = list(n_igas_age = nrow(obs),
                         igas_age_n_day = n_day,
                         igas_age_group = group,
                         igas_age_window = window),
       data = obs) |>
    structure(class = "helium_igas_by_age")
}

##' @title Bands of age for the risk of invasive disease
##' @description The bands of age over which the risk of invasive disease on
##' exposure can differ in the age-structured model, as age groups of the
##' model. The risk in a band is `p_I` multiplied by the parameter
##' `rel_igas_<band>`, or by one if there is no such parameter.
##' @return A named list with the indices of the age groups in each band
##' @export
##' @examples
##' helium_igas_age_bands()
helium_igas_age_bands <- function() {
  list("00" = 1, "01_04" = 2, "05_09" = 3, "10_14" = 4, "15_44" = 5:10,
       "45_64" = 11:14, "65_74" = 15:16, "75" = 17)
}

##' @title Curve for the risk of invasive disease by age
##' @description The risk of invasive disease on exposure by age, relative
##' to the risk at a reference age, as a curve with three or four parameters
##' in place of a risk for each band of age (see [helium_igas_age_bands()]).
##' The curve is the sum of a risk that falls exponentially from birth, a
##' risk that is reached in adult life and then does not change with age,
##' and a risk that rises exponentially with age:
##'
##' `g(age) = infant * exp(-decline * age) +
##'   adult / (1 + exp(-(age - onset) / width)) +
##'   exp(rise * (age - reference))`
##'
##' and the relative risk is `g(age) / g(reference)`. It is high in infancy,
##' lowest in later childhood and rises through adult life. Without the
##' risk of adult life (`adult = 0`) it has the form of the Siler model of
##' mortality by age, and rises at the same rate from later childhood to
##' old age; with it the curve can rise in adolescence, change little in
##' early adult life and rise again in old age.
##'
##' In the age-structured model the curve is used when the parameters
##' `igas_age_infant`, `igas_age_decline` and `igas_age_rise` are given, and
##' `igas_age_adult` if wanted (see [helium_create_transform()]): the
##' relative risk of an age group is the mean of the curve over its years
##' of age, each taken at its middle, with those over 90 taken to be 90.
##' @param age Ages, in years.
##' @param infant The risk at birth that falls with age, relative to the
##' risk that rises with age at the reference age.
##' @param decline The rate at which the first falls with age, per year.
##' @param rise The rate at which the risk that rises with age does so, per
##' year.
##' @param adult The risk of adult life, relative to the risk that rises
##' with age at the reference age. By default there is none.
##' @param onset The age at which half of the risk of adult life has been
##' reached, in years.
##' @param width The scale of the ages over which the risk of adult life is
##' reached, in years: from a tenth to nine tenths of it over about 4.4
##' times this.
##' @param reference The age at which the relative risk is one.
##' @return The risk at each age relative to that at the reference age.
##' @export
##' @examples
##' igas_age_curve(c(0.5, 3, 12, 30, 60, 85), infant = 13, decline = 0.5,
##'                rise = 0.05)
##' # with a risk of adult life, the curve is flatter from 20 to 50
##' igas_age_curve(c(0.5, 3, 12, 30, 60, 85), infant = 45, decline = 0.4,
##'                rise = 0.08, adult = 4)
igas_age_curve <- function(age, infant, decline, rise, adult = 0,
                           onset = 15, width = 2, reference = 30) {
  assert_nonnegative(infant, 1)
  assert_nonnegative(decline, 1)
  assert_nonnegative(rise, 1)
  assert_nonnegative(adult, 1)
  assert_positive(width, 1)
  g <- function(a) {
    infant * exp(-decline * a) + adult * stats::plogis((a - onset) / width) +
      exp(rise * (a - reference))
  }
  g(age) / g(reference)
}

## The relative risk of invasive disease by age group of the model: from the
## curve igas_age_curve() if its parameters are given, or else from the
## parameters rel_igas_<band>; NULL if there are neither
helium_rel_igas <- function(pars) {
  bands <- helium_igas_age_bands()
  curve <- c("igas_age_infant", "igas_age_decline", "igas_age_rise")
  if (any(c(curve, "igas_age_adult") %in% names(pars))) {
    if (!all(curve %in% names(pars))) {
      stop(sprintf("the curve for invasive disease by age needs all of %s",
                   paste(sprintf("'%s'", curve), collapse = ", ")))
    }
    if (any(grepl("^rel_igas_", names(pars)))) {
      stop(paste("give the risk of invasive disease by age as a curve",
                 "('igas_age_*') or by band ('rel_igas_*'), not both"))
    }
    groups <- helium_age_groups()
    return(vapply(seq_len(groups$n_group), function(i) {
      ## each year of age in the group at its middle; those over 90 as 90
      age <- seq(groups$age_start[[i]], groups$age_end[[i]] - 1)
      mean(igas_age_curve(pmin(age, 90) + 0.5, pars$igas_age_infant,
                          pars$igas_age_decline, pars$igas_age_rise,
                          pars$igas_age_adult %||% 0))
    }, numeric(1)))
  }
  nms <- paste0("rel_igas_", names(bands))
  unknown <- setdiff(grep("^rel_igas_", names(pars), value = TRUE), nms)
  if (length(unknown) > 0) {
    stop(sprintf("unknown parameter %s: the bands of age are %s",
                 paste(sprintf("'%s'", unknown), collapse = ", "),
                 paste(names(bands), collapse = ", ")))
  }
  if (!any(nms %in% names(pars))) {
    return(NULL)
  }
  ret <- rep(1, helium_age_groups()$n_group)
  for (i in which(nms %in% names(pars))) {
    ret[bands[[i]]] <- pars[[nms[[i]]]]
  }
  ret
}

## The parameters for invasive disease by age when there are no
## observations: the same risk at every age, and a single observation that
## covers no age group and has no data
no_igas_age_parameters <- function(n_group) {
  list(rel_igas = rep(1, n_group),
       n_igas_age = 1L,
       igas_age_n_day = 1L,
       igas_age_group = matrix(0, 1, n_group),
       igas_age_window = matrix(0, 1, 1))
}
