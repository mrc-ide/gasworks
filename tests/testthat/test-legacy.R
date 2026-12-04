## Reference output created with gasworks 0.3.6, the last version built on
## odin.dust, dust and mcstate; see scripts/legacy_reference.R
##
## That version had no exposure classes. With a single class the model is
## unchanged, so these tests also guard the restructuring of the model that
## added them.
##
## Its age-structured model had 16 age groups, the first being all those
## under 5, with outputs and data for the band "04". That band has since
## been split into "00" and "01_04" (and the first age group in two), so the
## reference is run with its own 16 groups and its band "04" in place of
## "01_04", leaving band "00" empty: see legacy_ukhsa_band() and
## upgrade_legacy_names() in helper-gasworks.R.

test_that("deterministic trajectories match gasworks 0.3.6", {
  reference <- readRDS("legacy-reference.rds")
  ## With age groups, contact now follows the size of each group as it
  ## changes (see the model code), where in 0.3.6 the number of contacts
  ## with each group was fixed. The groups of the reference change in size
  ## by a little over its ten weeks, so it is matched only approximately.
  tolerance <- c(hydrogen = 1e-12, helium = 5e-3)
  for (nm in c("hydrogen", "helium")) {
    ref <- reference[[nm]]
    pars <- upgrade_legacy_parameters(ref$pars)
    y <- model_simulate(pars, ref$times, deterministic = TRUE)
    rownames(ref$y) <- upgrade_legacy_names(rownames(ref$y))
    expect_setequal(setdiff(rownames(ref$y), rownames(y)), character())
    y <- legacy_pharyngitis(y[rownames(ref$y), 1, ], ref$pars$p_F)
    expect_equal(y, ref$y, tolerance = tolerance[[nm]])
  }
})

test_that("compiled comparison matches gasworks 0.3.6", {
  reference <- readRDS("legacy-reference.rds")
  prepare <- list(hydrogen = hydrogen_prepare_data,
                  helium = helium_prepare_data,
                  helium_aggregated = helium_prepare_data)
  for (nm in names(reference)) {
    ref <- reference[[nm]]
    names(ref$observed) <- upgrade_legacy_names(names(ref$observed))
    if (nm != "hydrogen") {
      ## there are no data for the band that is empty
      ref$observed$daily_pharyngitis_rate_00 <- NA
      ref$observed$daily_scarlet_fever_rate_00 <- NA
    }
    sys <- system_at_week(upgrade_legacy_parameters(ref$pars), 4,
                          n_particles = 1, deterministic = TRUE)
    ll <- compare_compiled(sys, ref$observed, prepare[[nm]])
    ## Since 0.3.6 the density of the pharyngitis rates has gained a factor
    ## of the etiologic fraction for every observation (see the model code);
    ## remove it to compare with the legacy value
    state <- system_state(sys)
    data <- prepare[[nm]](data.frame(model_week = 1, ref$observed))
    nms <- grep("^obs_daily_pharyngitis_rate", names(data), value = TRUE)
    nms <- nms[!is.na(unlist(data[nms]))]
    fraction <- state[sub("obs_daily_pharyngitis_rate", "etiologic_fraction",
                          nms), 1]
    ll <- ll - sum(log(fraction))
    ## The legacy value includes exponential noise with mean 1e-6. With age
    ## groups the trajectories are matched only approximately (see above).
    tolerance <- if (nm == "hydrogen") 1e-6 else 2e-3
    expect_equal(ll, ref$ll, tolerance = tolerance)
  }
})
