## Create a system that has been run to the end of a given week
system_at_week <- function(pars, week = 1, n_particles = 5, seed = 1L,
                           deterministic = FALSE) {
  sys <- dust2::dust_system_create(model, pars, n_particles = n_particles,
                                   seed = seed, deterministic = deterministic,
                                   preserve_particle_dimension = TRUE)
  dust2::dust_system_set_state_initial(sys)
  dust2::dust_system_run_to_time(sys, week * 7)
  sys
}

system_state <- function(sys) {
  state <- dust2::dust_system_state(sys)
  rownames(state) <- model_state_names(sys)
  state
}

## Evaluate the comparison function compiled into the model for a single
## week of observed data, optionally replacing some of the model state first.
compare_compiled <- function(sys, observed, prepare, state = NULL) {
  if (!is.null(state)) {
    full_state <- system_state(sys)
    full_state[rownames(state), ] <- state
    dust2::dust_system_set_state(sys, unname(full_state))
  }
  data <- prepare(data.frame(model_week = 1, observed))
  dust2::dust_system_compare_data(sys, data_row(data, 1))
}

## One row of prepared data as the list that the compiled comparison takes;
## the columns that hold a value per study are lists of vectors
data_row <- function(data, i) {
  lapply(data[i, names(data) != "time"], function(x) {
    if (is.list(x)) x[[1]] else x
  })
}

## Simulate, returning a list of arrays with one element per model variable
simulate_unpacked <- function(pars, times, n_particles = 5, seed = 1L) {
  sys <- dust2::dust_system_create(model, pars, n_particles = n_particles,
                                   seed = seed)
  dust2::dust_system_set_state_initial(sys)
  dust2::dust_unpack_state(sys, dust2::dust_system_simulate(sys, times))
}

## Parameters created before exposure classes were added to the model have
## no dimension for the exposure class in their initial states. Add one, with
## a single class that has no effect, which is the model as it was.
upgrade_legacy_parameters <- function(pars) {
  n_group <- pars$n_group
  pars$n_class <- 1
  pars$rel_susceptibility <- 1
  pars$rel_symptoms <- 1
  pars$rel_scarlet_fever <- 1
  pars[names(no_study_parameters(n_group))] <- no_study_parameters(n_group)
  ## The contact matrix was the per-capita matrix C, held fixed; the model
  ## now takes the pairwise contact intensity gamma = C[i, j] / N[j], which
  ## gives the same contacts while the age groups are the size they start at
  pars$gamma <- pars$m / rep(pars$N0, each = n_group)
  pars$m <- NULL
  pars$gamma_school <- matrix(0, n_group, n_group)
  pars$school_open <- 1
  pars$omega <- matrix(pars$omega, n_group, 1)
  pars[names(no_igas_age_parameters(n_group))] <-
    no_igas_age_parameters(n_group)
  pars$U0 <- array(pars$U0, c(n_group, 1))
  for (nm in c("A0", "E0", "S0", "P0", "F0", "R0")) {
    pars[[nm]] <- array(pars[[nm]], c(n_group, 1, length(pars[[nm]]) / n_group))
  }
  pars
}

## Simulate deterministically, returning a list with one array per model
## variable; the last dimension of each is time
simulate_deterministic <- function(pars, times) {
  sys <- dust2::dust_system_create(model, pars, deterministic = TRUE)
  dust2::dust_system_set_state_initial(sys)
  dust2::dust_unpack_state(sys, dust2::dust_system_simulate(sys, times))
}

## Number of people in each age group and exposure class, in any
## compartment, from a list of unpacked states; any further dimensions
## (particles, time) are kept
people_by_class <- function(y) {
  compartments <- c("A", "E", "S", "P", "F", "R")
  total <- y$U
  for (nm in compartments) {
    ## sum over the stages of the compartment (the third dimension)
    d <- dim(y[[nm]])
    total <- total + apply(y[[nm]], seq_along(d)[-3], sum)
  }
  total
}

## Six weeks of data for the age-structured model: rates by age for the
## first five, and for all ages only in the last
example_helium_data <- function() {
  data.frame(model_week = 1:6,
             daily_pharyngitis_rate = 10:15,
             daily_scarlet_fever_rate = 1:6,
             scarlet_fever_cases = 100:105,
             igas_inc = 90:95,
             daily_pharyngitis_rate_04 = c(0:4, NA),
             daily_pharyngitis_rate_05_14 = c(1:5, NA),
             daily_pharyngitis_rate_15_44 = c(2:6, NA),
             daily_pharyngitis_rate_45_64 = c(3:7, NA),
             daily_pharyngitis_rate_65_74 = c(4:8, NA),
             daily_pharyngitis_rate_75 = c(5:9, NA),
             daily_scarlet_fever_rate_04 = 6:11,
             daily_scarlet_fever_rate_05_14 = 7:12,
             daily_scarlet_fever_rate_15_44 = 8:13,
             daily_scarlet_fever_rate_45_64 = 9:14,
             daily_scarlet_fever_rate_65_74 = 10:15,
             daily_scarlet_fever_rate_75 = 11:16)
}
