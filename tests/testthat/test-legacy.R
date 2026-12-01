## Reference output created with gasworks 0.3.6, the last version built on
## odin.dust, dust and mcstate; see scripts/legacy_reference.R
##
## That version had no exposure classes. With a single class the model is
## unchanged, so these tests also guard the restructuring of the model that
## added them.

test_that("deterministic trajectories match gasworks 0.3.6", {
  reference <- readRDS("legacy-reference.rds")
  for (ref in reference[c("hydrogen", "helium")]) {
    pars <- upgrade_legacy_parameters(ref$pars)
    y <- model_simulate(pars, ref$times, deterministic = TRUE)
    expect_setequal(setdiff(rownames(ref$y), rownames(y)), character())
    expect_equal(y[rownames(ref$y), 1, ], ref$y, tolerance = 1e-12)
  }
})

test_that("compiled comparison matches gasworks 0.3.6", {
  reference <- readRDS("legacy-reference.rds")
  prepare <- list(hydrogen = hydrogen_prepare_data,
                  helium = helium_prepare_data,
                  helium_aggregated = helium_prepare_data)
  for (nm in names(reference)) {
    ref <- reference[[nm]]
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
    ## The legacy value includes exponential noise with mean 1e-6
    expect_equal(ll, ref$ll, tolerance = 1e-6)
  }
})
