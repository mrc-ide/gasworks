## Invasive disease by age

igas_data <- function(n_week = 12) {
  data <- example_helium_data()[rep(1, n_week), ]
  data$model_week <- seq_len(n_week)
  data$igas_inc <- 50 + seq_len(n_week)
  rownames(data) <- NULL
  data
}

## Observations for two periods, each covering every age in the eight bands
igas_observations <- function() {
  bands <- data.frame(age_start = c(0, 1, 5, 10, 15, 45, 65, 75),
                      age_end = c(0, 4, 9, 14, 44, 64, 74, 100))
  first <- cbind(start = model_date(7), end = model_date(34), bands,
                 cases = c(18, 12, 12, 4, 60, 61, 47, 77))
  second <- cbind(start = model_date(35), end = model_date(83), bands,
                  cases = c(30.4, 20, 20, 9.6, 100, 90, 80, 150))
  rbind(first, second)
}

igas_pars <- function(igas, ...) {
  pars <- example_helium_parameters()
  pars[names(list(...))] <- list(...)
  helium_create_transform(NULL)(c(pars, igas$parameters))
}

test_that("observations of invasive disease by age are prepared", {
  data <- igas_data()
  obs <- igas_observations()
  x <- helium_igas_by_age(data, obs)
  expect_s3_class(x, "helium_igas_by_age")
  p <- x$parameters
  expect_setequal(names(p), setdiff(names(no_igas_age_parameters(17)),
                                    "rel_igas"))
  expect_equal(p$n_igas_age, 16)
  expect_equal(p$igas_age_n_day, 84)

  ## cases are rounded, and each has the total of its period
  expect_equal(x$data$cases, c(18, 12, 12, 4, 60, 61, 47, 77,
                               30, 20, 20, 10, 100, 90, 80, 150))
  expect_equal(x$data$total, rep(c(291, 500), each = 8))
  expect_equal(x$data[c("start", "end", "age_start", "age_end")],
               obs[c("start", "end", "age_start", "age_end")])

  ## the age groups of each observation
  bands <- unname(helium_igas_age_bands())
  for (k in 1:16) {
    expected <- rep(0, 17)
    expected[bands[[(k - 1) %% 8 + 1]]] <- 1
    expect_equal(p$igas_age_group[k, ], expected)
  }
  ## the days of each observation, counted from day zero
  expect_equal(dim(p$igas_age_window), c(16, 84))
  for (k in 1:8) {
    expect_equal(which(p$igas_age_window[k, ] == 1), 8:35)
    expect_equal(which(p$igas_age_window[k + 8, ] == 1), 36:84)
  }
})

test_that("the bands of age for invasive disease cover every age group", {
  bands <- helium_igas_age_bands()
  expect_equal(names(bands),
               c("00", "01_04", "05_09", "10_14", "15_44", "45_64", "65_74",
                 "75"))
  expect_equal(sort(unlist(bands, use.names = FALSE)), 1:17)
  ## and the age groups of each band are the ages that it is named after
  groups <- helium_age_groups()
  for (b in names(bands)) {
    age <- as.numeric(strsplit(b, "_")[[1]])
    expect_equal(min(groups$age_start[bands[[b]]]), age[[1]])
    if (b != "75") {
      expect_equal(max(groups$age_end[bands[[b]]]) - 1, age[[length(age)]])
    }
  }

  pars <- example_helium_parameters()
  expect_null(helium_rel_igas(pars))
  expect_equal(helium_rel_igas(c(pars, rel_igas_75 = 7, rel_igas_10_14 = 0.2)),
               c(1, 1, 1, 0.2, rep(1, 12), 7))
  all <- setNames(as.list(1:8), paste0("rel_igas_", names(bands)))
  expect_equal(helium_rel_igas(c(pars, all)),
               rep(1:8, lengths(bands)))
  ## through the transform
  transform <- helium_create_transform(NULL)
  expect_equal(transform(pars)$rel_igas, rep(1, 17))
  expect_equal(transform(c(pars, rel_igas_00 = 3))$rel_igas,
               c(3, rep(1, 16)))
  expect_equal(transform(c(pars, rel_igas_01_04 = 3))$rel_igas,
               c(1, 3, rep(1, 15)))
  ## a band that the model does not have (as "04" was) is an error, not
  ## silently ignored
  expect_error(transform(c(pars, rel_igas_04 = 3)),
               "unknown parameter 'rel_igas_04'")
})

test_that("observations of invasive disease by age are checked", {
  data <- igas_data()
  obs <- igas_observations()
  expect_error(helium_igas_by_age(data[names(data) != "model_week"], obs),
               "missing or misnamed data: model_week")
  expect_error(helium_igas_by_age(data, obs[c("start", "cases")]),
               "missing or misnamed columns in 'observations': end, age_start")
  expect_error(helium_igas_by_age(data, obs[0, ]),
               "'observations' must have at least one row")
  expect_error(helium_igas_by_age(data, transform(obs, end = start - 1)),
               "'end' must not be before 'start'")
  expect_error(helium_igas_by_age(data, transform(obs, cases = -1)))
  expect_error(helium_igas_by_age(data, transform(obs, start = start - 30)),
               "observations must be within the period of the data")
  expect_error(helium_igas_by_age(data, transform(obs, end = end + 30)),
               "observations must be within the period of the data")
  ## ages must be whole age groups, and cover every age once
  bad <- obs
  bad$age_end[[2]] <- 3
  expect_error(helium_igas_by_age(data, bad),
               "ages 1 to 3 are not whole age groups of the model")
  bad <- obs
  bad$age_start[[3]] <- 6
  expect_error(helium_igas_by_age(data, bad),
               "ages 6 to 9 are not whole age groups of the model")
  expect_error(helium_igas_by_age(data, obs[-3, ]),
               "must cover every age once")
  expect_error(helium_igas_by_age(data, rbind(obs, obs[1, ])),
               "must cover every age once")
  ## a single band of all ages is allowed
  one <- data.frame(start = model_date(0), end = model_date(83),
                    age_start = 0, age_end = 100, cases = 10)
  expect_equal(helium_igas_by_age(data, one)$parameters$igas_age_group,
               matrix(1, 1, 17))
  ## as is one of all those under 5, which is the two youngest age groups
  under_5 <- obs[-c(1, 9), ]
  under_5$age_start[c(1, 8)] <- 0
  expect_equal(
    helium_igas_by_age(data, under_5)$parameters$igas_age_group[1, ],
    c(1, 1, rep(0, 15)))
})

test_that("the model has no invasive disease by age by default", {
  expect_equal(no_igas_age_parameters(3),
               list(rel_igas = rep(1, 3), n_igas_age = 1L,
                    igas_age_n_day = 1L, igas_age_group = matrix(0, 1, 3),
                    igas_age_window = matrix(0, 1, 1)))
  for (n_group in c(1, 17)) {
    gas <- example_gas_parameters(n_group)
    pars <- model_parameters(gas, n_group = n_group)
    expect_equal(pars[names(no_igas_age_parameters(n_group))],
                 no_igas_age_parameters(n_group))
    y <- simulate_deterministic(pars, seq(0, 70, 7))
    expect_true(all(y$igas_age_share == 0))
    expect_true(all(y$igas_age_count == 0))
    expect_true(all(y$igas_age_total == 0))
  }
  bad <- function(...) {
    gas[names(list(...))] <- list(...)
    model_parameters(gas, n_group = 17)
  }
  expect_error(bad(rel_igas = rep(1, 16)))
  expect_error(bad(rel_igas = rep(-1, 17)))
  expect_error(bad(n_igas_age = 2))
  expect_error(bad(igas_age_group = matrix(0, 1, 16)))
  expect_error(bad(igas_age_group = matrix(2, 1, 17)))
  expect_error(bad(igas_age_window = matrix(0, 1, 2)))
  expect_error(bad(igas_age_window = matrix(2, 1, 1)))
  expect_error(bad(igas_age_n_day = 0))
})

test_that("the risk of invasive disease can differ by age", {
  times <- seq(0, 84, 7)
  data <- igas_data()
  igas <- helium_igas_by_age(data, igas_observations())
  base <- simulate_deterministic(igas_pars(igas), times)
  ## a higher risk in the oldest raises invasive disease and nothing else
  rel <- simulate_deterministic(igas_pars(igas, rel_igas_75 = 5), times)
  expect_identical(rel$U, base$U)
  expect_identical(rel$gas_pharyngitis_inc_by_group,
                   base$gas_pharyngitis_inc_by_group)
  expect_true(all(rel$igas_inc[-1] > base$igas_inc[-1]))

  ## by band: the cases in a band are in proportion to its relative risk
  count <- function(y) matrix(y$igas_age_count[, 13], 8)
  bands <- helium_igas_age_bands()
  for (b in names(bands)) {
    args <- setNames(list(igas, 3), c("igas", paste0("rel_igas_", b)))
    y <- do.call(igas_pars, args)
    y <- simulate_deterministic(y, times)
    ratio <- count(y) / count(base)
    k <- match(b, names(bands))
    ## (not exactly, as the risk is a rate: the chance of a case over a
    ## time step is 1 - exp(-rate))
    expect_equal(ratio[k, ], c(3, 3), tolerance = 1e-4)
    expect_true(all(ratio[k, ] < 3))
    expect_equal(ratio[-k, ], matrix(1, 7, 2), tolerance = 1e-12)
  }
  ## with the same relative risk everywhere, as a higher overall risk
  all <- setNames(as.list(rep(2, 8)), paste0("rel_igas_", names(bands)))
  doubled <- simulate_deterministic(do.call(igas_pars, c(list(igas), all)),
                                    times)
  p_I <- example_helium_parameters()$p_I
  expect_equal(doubled$igas_inc,
               simulate_deterministic(igas_pars(igas, p_I = 2 * p_I),
                                      times)$igas_inc)
  expect_equal(doubled$igas_age_share, base$igas_age_share,
               tolerance = 1e-6)
})

test_that("invasive disease is counted by age over each period", {
  data <- igas_data()
  igas <- helium_igas_by_age(data, igas_observations())
  pars <- igas_pars(igas, rel_igas_75 = 4, rel_igas_10_14 = 0.3)
  days <- 0:84
  y <- simulate_deterministic(pars, days)
  weekly <- y$igas_inc[seq(8, 85, 7)]

  ## cases at all ages over each period: weeks 2 to 5, and 6 to 12
  expect_equal(y$igas_age_total[1:8, 85], rep(sum(weekly[2:5]), 8))
  expect_equal(y$igas_age_total[9:16, 85], rep(sum(weekly[6:12]), 8))
  ## nothing is counted before a period starts, or after it ends
  expect_true(all(y$igas_age_total[, 1:8] == 0))
  expect_true(all(y$igas_age_total[9:16, 1:36] == 0))
  expect_equal(y$igas_age_total[1:8, 36], y$igas_age_total[1:8, 85])
  expect_true(all(y$igas_age_total[1:8, 30] < y$igas_age_total[1:8, 36]))

  ## the bands add up to the total, and the shares to one
  count <- array(y$igas_age_count, c(8, 2, 85))
  expect_equal(apply(count, 2:3, sum)[1, ], y$igas_age_total[1, ])
  expect_equal(apply(count, 2:3, sum)[2, ], y$igas_age_total[9, ])
  share <- array(y$igas_age_share, c(8, 2, 85))
  expect_equal(colSums(share[, , 85]), c(1, 1))
  expect_equal(share[, , 85], count[, , 85] /
                 rep(colSums(count[, , 85]), each = 8))
  expect_true(all(y$igas_age_share[, 1:8] == 0))

  ## the share of a band is the risk-weighted exposure of its age groups
  ## (to first order in the risk, so this is checked where it is small)
  bands <- helium_igas_age_bands()
  rare <- igas_pars(igas, rel_igas_75 = 4, rel_igas_10_14 = 0.3, p_I = 1e-5)
  share <- array(simulate_deterministic(rare, days)$igas_age_share,
                 c(8, 2, 85))
  flat <- simulate_deterministic(igas_pars(igas, p_I = 1e-5), days)
  flat_count <- array(flat$igas_age_count, c(8, 2, 85))[, , 85]
  rel <- vapply(bands, function(i) pars$rel_igas[[i[[1]]]], numeric(1))
  expect_equal(share[, , 85],
               flat_count * rel / rep(colSums(flat_count * rel), each = 8),
               tolerance = 1e-6)

  ## counting does not start in a burn-in
  sys <- dust2::dust_system_create(model, pars, time = -14,
                                   deterministic = TRUE)
  dust2::dust_system_set_state_initial(sys)
  y <- dust2::dust_unpack_state(
    sys, dust2::dust_system_simulate(sys, c(-14, -7, 0, 7, 35)))
  expect_true(all(y$igas_age_total[, 1:4] == 0))
  expect_true(all(y$igas_age_total[1:8, 5] > 0))
})

test_that("data are prepared with invasive disease by age", {
  data <- igas_data()
  igas <- helium_igas_by_age(data, igas_observations())
  x <- helium_prepare_data(data, igas_by_age = igas)
  x0 <- helium_prepare_data(data)
  expect_equal(names(x), names(x0))
  other <- setdiff(names(x), c("obs_igas_age", "igas_age_size"))
  expect_equal(unclass(x)[other], unclass(x0)[other])
  empty <- rep(NA_real_, 16)
  expect_equal(unclass(x$obs_igas_age),
               c(rep(list(empty), 11), list(igas$data$cases)))
  expect_equal(unclass(x$igas_age_size),
               c(rep(list(empty), 11), list(igas$data$total)))
  expect_equal(unclass(x0$obs_igas_age), rep(list(NA_real_), 12))
  expect_error(helium_prepare_data(data, igas_by_age = igas_observations()),
               "'igas_by_age' must be created by helium_igas_by_age()")
  expect_error(helium_filter(data, 1, igas_by_age = igas_observations()),
               "'igas_by_age' must be created by helium_igas_by_age()")
})

test_that("the age distribution of invasive disease is fitted", {
  data <- igas_data()
  igas <- helium_igas_by_age(data, igas_observations())
  pars <- igas_pars(igas, rel_igas_75 = 4)
  y <- simulate_deterministic(pars, data$model_week * 7)
  share <- y$igas_age_share[, 12]

  ## the likelihood of the other data, plus beta-binomial counts by band
  unfilter <- helium_filter(data, 1, deterministic = TRUE, igas_by_age = igas)
  ll <- dust2::dust_likelihood_run(unfilter, pars)
  pars_other <- helium_create_transform(NULL)(
    c(example_helium_parameters(), rel_igas_75 = 4))
  ll_other <- dust2::dust_likelihood_run(
    helium_filter(data, 1, deterministic = TRUE), pars_other)
  expect_equal(ll, ll_other + sum(ll_studies(igas$data$cases, igas$data$total,
                                             share, 0.01)))
  ## the variation around the model's share is a parameter
  pars$rho_igas_age <- 0.1
  expect_equal(dust2::dust_likelihood_run(unfilter, pars),
               ll_other + sum(ll_studies(igas$data$cases, igas$data$total,
                                         share, 0.1)))

  ## the likelihood is highest at the relative risk that the data were
  ## made with, whatever the overall risk
  obs <- igas_observations()
  obs$cases <- round(share * rep(c(3000, 5000), each = 8))
  matched <- helium_igas_by_age(data, obs)
  f <- helium_filter(data, 1, deterministic = TRUE, igas_by_age = matched)
  f0 <- helium_filter(data, 1, deterministic = TRUE)
  age_ll <- function(rel, p_I = NULL) {
    args <- list(rel_igas_75 = rel)
    args$p_I <- p_I
    dust2::dust_likelihood_run(f, do.call(igas_pars, c(list(matched), args))) -
      dust2::dust_likelihood_run(
        f0, helium_create_transform(NULL)(
          modifyList(example_helium_parameters(), args)))
  }
  rel <- c(1, 2, 3, 4, 5, 8)
  expect_equal(which.max(vapply(rel, age_ll, numeric(1))), 4)
  p_I <- example_helium_parameters()$p_I
  expect_equal(age_ll(4, p_I * 3), age_ll(4), tolerance = 1e-6)

  ## stochastic, and with studies as well
  filter <- helium_filter(data, 5, seed = 1L, igas_by_age = igas)
  ll1 <- dust2::dust_likelihood_run(filter, igas_pars(igas, rel_igas_75 = 4))
  expect_true(is.finite(ll1))
  expect_identical(
    dust2::dust_likelihood_run(
      helium_filter(data, 5, seed = 1L, igas_by_age = igas),
      igas_pars(igas, rel_igas_75 = 4)),
    ll1)
  expect_true("igas_age_share" %in% helium_saved_states())
})

test_that("the relative risk of invasive disease can be fitted", {
  data <- igas_data()
  igas <- helium_igas_by_age(data, igas_observations())
  pars <- example_helium_parameters()
  nms <- c("p_I", "rel_igas_00", "rel_igas_75", "rho_igas_age")
  fixed <- c(pars[setdiff(names(pars), c(nms, "q_F"))], igas$parameters)
  packer <- helium_packer(nms, NULL, fixed = fixed)
  p <- packer$unpack(c(pars$p_I, 2, 6, 0.05))
  expect_equal(p$rel_igas, c(2, rep(1, 15), 6))
  expect_equal(p$rho_igas_age, 0.05)
  expect_equal(p[names(igas$parameters)], igas$parameters)
  unfilter <- helium_filter(data, 1, deterministic = TRUE, igas_by_age = igas)
  likelihood <- dust2::dust_likelihood_monty(unfilter, packer)
  x <- c(pars$p_I, 2, 6, 0.05)
  expect_equal(monty::monty_model_density(likelihood, x),
               dust2::dust_likelihood_run(unfilter, p))
  expect_false(monty::monty_model_density(likelihood, x) ==
                 monty::monty_model_density(likelihood,
                                            c(pars$p_I, 2, 1, 0.05)))
})

test_that("the risk of invasive disease can follow a curve by age", {
  ## one at the reference age, whatever the parameters
  expect_equal(igas_age_curve(30, 13, 0.5, 0.05), 1)
  expect_equal(igas_age_curve(50, 2, 0.1, 0.03, reference = 50), 1)
  ## the sum of a risk that falls from birth and one that rises with age
  age <- c(0.5, 3, 12, 30, 60, 85)
  g <- function(a) 13 * exp(-0.5 * a) + exp(0.05 * (a - 30))
  expect_equal(igas_age_curve(age, 13, 0.5, 0.05), g(age) / g(30))
  ## high in infancy, lowest in childhood, rising through adult life
  x <- igas_age_curve(0:90, 13, 0.5, 0.05)
  lowest <- which.min(x)
  expect_true(lowest > 5 && lowest < 20)
  expect_true(all(diff(x[seq_len(lowest)]) < 0))
  expect_true(all(diff(x[lowest:91]) > 0))
  expect_gt(x[[1]], 5)
  expect_gt(x[[86]], 5)
  ## with no infant risk it only rises, and with no rise it is flat in
  ## adults
  expect_equal(igas_age_curve(age, 0, 0.5, 0.05), exp(0.05 * (age - 30)))
  expect_equal(igas_age_curve(c(40, 80), 13, 5, 0), c(1, 1))
  expect_error(igas_age_curve(age, -1, 0.5, 0.05))
  expect_error(igas_age_curve(age, 13, -0.5, 0.05))
  expect_error(igas_age_curve(age, 13, 0.5, -0.05))
  expect_error(igas_age_curve(age, c(1, 2), 0.5, 0.05))
})

test_that("the curve gives the relative risk of each age group", {
  pars <- example_helium_parameters()
  transform <- helium_create_transform(NULL)
  curve <- list(igas_age_infant = 13, igas_age_decline = 0.5,
                igas_age_rise = 0.05)
  rel <- transform(c(pars, curve))$rel_igas
  groups <- helium_age_groups()
  expect_length(rel, groups$n_group)
  f <- function(age) igas_age_curve(age, 13, 0.5, 0.05)
  ## the mean over the years of age in a group, each at its middle
  expect_equal(rel[[1]], f(0.5))
  expect_equal(rel[[2]], mean(f(c(1.5, 2.5, 3.5, 4.5))))
  expect_equal(rel[[8]], mean(f(30:34 + 0.5)))
  ## those over 90 are taken to be 90
  expect_equal(rel[[17]], mean(f(c(75:90, rep(90, 9)) + 0.5)))
  expect_lt(rel[[17]], mean(f(75:99 + 0.5)))
  ## it reaches the model, and changes invasive disease by age as the same
  ## relative risks given directly would
  p_curve <- transform(c(pars, curve))
  p_direct <- transform(pars)
  p_direct$rel_igas <- rel
  expect_equal(p_curve$rel_igas, p_direct$rel_igas)

  ## all three parameters are needed, and the curve cannot be mixed with
  ## risks by band
  expect_error(transform(c(pars, curve[1:2])),
               "needs all of 'igas_age_infant', 'igas_age_decline'")
  expect_error(transform(c(pars, curve, rel_igas_75 = 2)), "not both")
  ## without either, the same risk at every age
  expect_equal(transform(pars)$rel_igas, rep(1, groups$n_group))
})

test_that("the curve for invasive disease by age can be fitted", {
  pars <- example_helium_parameters()
  nms <- c("p_I", "igas_age_infant", "igas_age_decline", "igas_age_rise")
  fixed <- pars[setdiff(names(pars), c(nms, "q_F"))]
  packer <- helium_packer(nms, NULL, fixed = fixed)
  p <- packer$unpack(c(1e-4, 13, 0.5, 0.05))
  expect_equal(p$rel_igas,
               helium_rel_igas(list(igas_age_infant = 13,
                                    igas_age_decline = 0.5,
                                    igas_age_rise = 0.05)))
  expect_equal(p$p_I, 1e-4)
  ## and the model runs with it
  sys <- dust2::dust_system_create(model, p, deterministic = TRUE)
  dust2::dust_system_set_state_initial(sys)
  expect_silent(dust2::dust_system_run_to_time(sys, 14))
})


test_that("the curve can have a risk of adult life", {
  age <- c(0.5, 3, 12, 20, 30, 60, 85)
  ## none by default
  expect_equal(igas_age_curve(age, 13, 0.5, 0.05, adult = 0),
               igas_age_curve(age, 13, 0.5, 0.05))
  g <- function(a) {
    45 * exp(-0.4 * a) + 4 / (1 + exp(-(a - 15) / 2)) + exp(0.08 * (a - 30))
  }
  expect_equal(igas_age_curve(age, 45, 0.4, 0.08, adult = 4), g(age) / g(30))
  expect_equal(igas_age_curve(30, 45, 0.4, 0.08, adult = 4), 1)
  g <- function(a) {
    4 / (1 + exp(-(a - 18) / 3)) + exp(0.08 * (a - 40))
  }
  expect_equal(igas_age_curve(age, 0, 0.4, 0.08, adult = 4, onset = 18,
                              width = 3, reference = 40),
               g(age) / g(40))
  ## with a large risk of adult life the curve changes little from 25 to 45
  x <- igas_age_curve(c(25, 45), 0, 0.4, 0.08, adult = 100)
  expect_equal(x[[2]] / x[[1]], 1, tolerance = 0.05)
  expect_gt(diff(igas_age_curve(c(25, 45), 0, 0.4, 0.08)), 1)
  expect_error(igas_age_curve(age, 13, 0.5, 0.05, adult = -1))
  expect_error(igas_age_curve(age, 13, 0.5, 0.05, adult = 1, width = 0))
})


test_that("the age-structured model can use the risk of adult life", {
  curve <- list(igas_age_infant = 45, igas_age_decline = 0.4,
                igas_age_rise = 0.08)
  with_adult <- c(curve, list(igas_age_adult = 4))
  x <- helium_rel_igas(with_adult)
  groups <- helium_age_groups()
  expect_length(x, groups$n_group)
  f <- function(age) igas_age_curve(age, 45, 0.4, 0.08, adult = 4)
  expect_equal(x[[1]], f(0.5))
  expect_equal(x[[2]], mean(f(1:4 + 0.5)))
  expect_false(isTRUE(all.equal(x, helium_rel_igas(curve))))
  expect_equal(helium_rel_igas(c(curve, list(igas_age_adult = 0))),
               helium_rel_igas(curve))
  expect_error(helium_rel_igas(list(igas_age_adult = 4)), "needs all of")
  expect_error(helium_rel_igas(c(with_adult, list(rel_igas_00 = 2))),
               "not both")
})
