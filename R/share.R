##' @title Studies of the share of pharyngitis that is GAS
##' @description Prepare studies of the share of consultations for
##' pharyngitis that are GAS (the etiologic fraction) for fitting the
##' age-structured model. Each study swabbed `N` patients presenting with a
##' sore throat, of whom `n` were positive for GAS. The model is compared
##' with a study through its own share for the ages that the study covers:
##' its consultations for GAS pharyngitis, divided by the consultations for
##' pharyngitis of any cause that were observed, both over the weeks given.
##'
##' When the model is fitted to studies in this way (by passing the result
##' to [helium_filter()]) it is not fitted to the weekly rates of
##' consultation for pharyngitis: only their mean level by age is used, as
##' the denominator of the share. Their seasonal shape and their variation
##' from year to year, which largely reflect other causes of pharyngitis,
##' then have no influence on the fit.
##'
##' The observed rate of an age group of the model is that of the UKHSA age
##' group that contains it. A study that covers part of an age group is
##' taken to include that proportion of its consultations.
##' @param data The surveillance data, as passed to [helium_filter()], with
##' columns `model_week` and the rate of consultation for pharyngitis by
##' UKHSA age group (`daily_pharyngitis_rate_<group>`, per 100,000 per day).
##' @param studies A data.frame with one row per study (or per age range
##' within a study) and columns `age_start` and `age_end` (the ages
##' included, in years, inclusive), `N` (the number swabbed) and `n` (the
##' number positive).
##' @param model_week The weeks over which the share is calculated, as
##' values of `data$model_week`. The observed rate must be available for
##' every age group in each. By default, all weeks in which it is. Whole
##' years are best, so that the share is not weighted towards a season.
##' @return A list of class `helium_studies` with elements `parameters`, the
##' model parameters that describe the studies (to be given to
##' [helium_packer()] as fixed parameters); `data`, the studies; and
##' `model_week` and `all_cause_rate` (by UKHSA age group, per 100,000 per
##' day), the weeks used and the mean observed rate over them.
##' @export
helium_studies <- function(data, studies, model_week = NULL) {
  groups <- helium_age_groups()
  nms <- paste0("daily_pharyngitis_rate_", names(groups$idx_ukhsa))
  msg <- setdiff(c("model_week", nms), names(data))
  if (length(msg) > 0) {
    stop("missing or misnamed data: ", paste(msg, collapse = ", "))
  }
  msg <- setdiff(c("age_start", "age_end", "N", "n"), names(studies))
  if (length(msg) > 0) {
    stop("missing or misnamed columns in 'studies': ",
         paste(msg, collapse = ", "))
  }
  if (nrow(studies) == 0) {
    stop("'studies' must have at least one row")
  }
  assert_nonnegative(studies$age_start)
  if (any(studies$age_end < studies$age_start)) {
    stop("'age_end' must not be less than 'age_start'")
  }
  assert_nonnegative_integer(studies$N)
  assert_nonnegative_integer(studies$n)
  if (any(studies$n > studies$N)) {
    stop("'n' must not be greater than 'N'")
  }

  ## The mean observed rate over the weeks selected
  rates <- as.matrix(data[nms])
  complete <- rowSums(is.na(rates)) == 0
  model_week <- model_week %||% data$model_week[complete]
  rows <- match(model_week, data$model_week)
  if (length(rows) == 0 || anyNA(rows)) {
    stop("'model_week' must be one or more of the weeks in 'data'")
  }
  if (any(model_week < 1)) {
    stop("'model_week' must be at least 1")
  }
  if (!all(complete[rows])) {
    stop("the rate of pharyngitis is missing for some age groups in ",
         sum(!complete[rows]), " of the weeks selected")
  }
  all_cause_rate <- colMeans(rates[rows, , drop = FALSE])
  names(all_cause_rate) <- names(groups$idx_ukhsa)
  by_group <- numeric(groups$n_group)
  for (g in names(groups$idx_ukhsa)) {
    by_group[groups$idx_ukhsa[[g]]] <- all_cause_rate[[g]]
  }

  ## The days on which the model's consultations are counted: a week of the
  ## data that ends on day 7 * w covers the seven days before it. The vector
  ## is indexed by day, starting from day zero.
  share_window <- numeric(max(data$model_week) * 7)
  share_window[c(outer(seq_len(7), (model_week - 1) * 7, "+"))] <- 1

  list(parameters = list(n_study = nrow(studies),
                         study_weight = study_weight(studies, groups),
                         ## (per person per day)
                         all_cause_rate = by_group / 1e5,
                         share_window = share_window),
       data = as.data.frame(studies),
       model_week = model_week,
       all_cause_rate = all_cause_rate) |>
    structure(class = "helium_studies")
}

## The proportion of each age group of the model (columns) that is within
## the ages covered by each study (rows), taking people to be spread evenly
## over the ages of a group. Ages are in whole years, and a study includes
## the whole of its last year of age.
study_weight <- function(studies, groups) {
  lower <- groups$age_start
  upper <- groups$age_end
  ret <- vapply(seq_len(nrow(studies)), function(i) {
    overlap <- pmin(studies$age_end[[i]] + 1, upper) -
      pmax(studies$age_start[[i]], lower)
    pmax(overlap, 0) / (upper - lower)
  }, numeric(length(lower)))
  ret <- t(ret)
  if (any(rowSums(ret) == 0)) {
    stop("every study must include some of the ages in the model")
  }
  ret
}

## The parameters that describe the studies when there are none: a single
## study that covers no ages and has no data
no_study_parameters <- function(n_group) {
  list(n_study = 1L,
       study_weight = matrix(0, 1, n_group),
       all_cause_rate = rep(0, n_group),
       share_window = 0)
}
