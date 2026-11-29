##' @name model
##' @title Stochastic model of GAS
##' @description A `dust2` system generator for the stochastic compartmental
##' model of group A Streptococcus transmission, compiled from the odin code
##' in `inst/odin/model.R`.
##'
##' The model runs in discrete time. Time and durations are measured in days,
##' and the default time step is one day; transmission and demographic rates
##' are given per week. Flows such as `igas_inc` accumulate over each week,
##' and are reset every seven days. The model includes a comparison to weekly
##' surveillance data, so it can be used with [dust2::dust_filter_create()].
##'
##' The population is divided by age group and by exposure class: the number
##' of infections that each person has completed, up to a maximum. Immunity
##' is partial and builds with exposure, in that each class has its own
##' susceptibility to infection and probability of symptoms if infected;
##' see [model_parameters()]. The uninfected compartment `U` is a matrix
##' with a row for each age group and a column for each exposure class. The
##' other compartments (`A`, `E`, `S`, `P`, `F` and `R`) are arrays with a
##' third dimension for their stages. `prev_class` gives the proportion of
##' each age group in each exposure class.
##'
##' Use [model_parameters()] to create a suitable list of parameters.
##' @export model
##' @examples
##' pars <- example_parameters()
##' sys <- dust2::dust_system_create(model, pars, n_particles = 5)
##' dust2::dust_system_set_state_initial(sys)
##' y <- dust2::dust_system_simulate(sys, c(0, 7, 14))
##' dust2::dust_unpack_state(sys, y)$igas_inc
NULL

##' @title Simulate the model
##' @description Simulate the model forwards from day zero (or from the
##' start of a burn-in period before it), returning the state at each of a
##' set of times.
##' @param pars A list of model parameters, as created by
##' [model_parameters()]
##' @param times A vector of increasing times (in days) at which to return
##' the state
##' @param n_particles The number of particles to simulate
##' @param seed The random number seed, see [dust2::dust_system_create()]
##' @param deterministic Logical, indicating if the model should be run
##' deterministically, replacing random draws by their expectations
##' @param n_threads The number of threads to use
##' @inheritParams hydrogen_filter
##' @return An array with dimensions state x particle x time. The rows are
##' named after the model states, with a numeric suffix for those that are
##' arrays (e.g. `prev_A1`, `prev_A2`), counting through the age groups for
##' each exposure class and stage in turn. Use [dust2::dust_unpack_state()]
##' to recover the arrays where there is more than one exposure class.
##' @export
##' @examples
##' y <- model_simulate(example_parameters(), c(0, 7, 14), n_particles = 5)
##' y["igas_inc", , ]
model_simulate <- function(pars, times, n_particles = 1, seed = NULL,
                           deterministic = FALSE, n_threads = 1, burnin = 0) {
  sys <- dust2::dust_system_create(model, pars, n_particles = n_particles,
                                   time = -assert_burnin(burnin),
                                   seed = seed, deterministic = deterministic,
                                   n_threads = n_threads,
                                   preserve_particle_dimension = TRUE)
  dust2::dust_system_set_state_initial(sys)
  y <- dust2::dust_system_simulate(sys, times)
  rownames(y) <- model_state_names(sys)
  y
}

model_state_names <- function(sys) {
  names(unlist(dust2::dust_unpack_index(sys)))
}
