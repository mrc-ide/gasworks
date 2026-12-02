# gasworks 0.10.0

* The period of complete immunity after infection (the compartment `R`) has been removed from the model: immunity is partial only, through the exposure classes (`n_class`, `eta_U`, `eta_S`, `eta_F`). Everybody whose infection ends returns at once to the uninfected, one exposure class up, as they already did when `delta_R` was zero (the default since 0.5.0), so a model that did not use complete immunity is unchanged. The model no longer has the state `R` or the output `prev_R`, which is also dropped from `hydrogen_saved_states()` and `helium_saved_states()`, and `initial_parameters()` no longer returns `R0`.
* The parameters `delta_R`, `p_R`, `k_R`, `prev_R` (in the age-structured model its spline coefficients `b0_prev_R`, `b1_prev_R` and `b2_prev_R`) and the initial state `R0` must no longer be given: `model_parameters()` and `initial_parameters()`, and so the transforms and packers, fail if any of them is. The parameters of `example_parameters()` had half the population start with complete immunity; they now have none, and a `beta` of 1 in place of 2.

# gasworks 0.9.0

* The risk of invasive disease on exposure can follow a curve by age with three or four parameters, in place of a risk for each of the eight bands of age: the fitted parameters `igas_age_infant`, `igas_age_decline` and `igas_age_rise` (see `helium_create_transform()`) are those of the new function `igas_age_curve()`, the sum of a risk that falls exponentially from birth and one that rises exponentially with age, relative to the risk at the age of 30. A fourth parameter, `igas_age_adult`, is optional: a risk that is reached in adult life (half of it by the age of 15) and then does not change with age, which lets the curve rise in adolescence, change little in early adult life and rise again in old age. The relative risk of an age group is the mean of the curve over its years of age. The parameters `rel_igas_<band>` remain as the alternative; the two cannot be given together.
# gasworks 0.8.1

* The probability that a symptomatic infection becomes scarlet fever can differ by age group, through `rel_scarlet_fever_age`, a value for each age group that is given to `model_parameters()` (by default one at every age). In the age-structured model it is set with fitted parameters `rel_scarlet_fever_<band>` for the UKHSA bands of age, for example `rel_scarlet_fever_00` for infants, in whom scarlet fever is uncommon.
* The model takes the probability that an infection is symptomatic, and that a symptomatic infection becomes scarlet fever, as matrices with a row for each age group and a column for each exposure class: the parameters `p_symptoms` and `p_scarlet_fever`, which replace `p_S`, `rel_symptoms`, `p_F`, `rel_scarlet_fever` and `rel_scarlet_fever_age` in the model itself. `model_parameters()` makes them from `p_S` and `p_F` (the probabilities for people who have never been infected) and the effects of exposure class and of age, which are given as before, so fitted parameters do not change; the vectors of effects are no longer in the list that it returns. Either matrix can be given in place of what it is made from. To change these probabilities in a list of model parameters, change the matrices: changing `p_S` or `p_F` there has no effect.
* `initial_exposure()` takes the two matrices, so the starting distribution between exposure classes allows for a probability of scarlet fever that differs by age.
* `rel_scarlet_fever_age` could be taken for `rel_scarlet_fever` when only the first was given to `model_parameters()`; it is now read by its full name.

# gasworks 0.8.0

* The age-structured model has 17 age groups: those under five are divided into under one and one to four (`helium_age_groups()`). The age bands of UK GP surveillance are therefore seven, with `00` and `01_04` in place of `04`: each model output and data stream that ended `_04` is replaced by two, ending `_00` and `_01_04` (for example `daily_scarlet_fever_rate_00` and `daily_scarlet_fever_rate_01_04`). The bands of age for invasive disease (`helium_igas_age_bands()`) are eight, with parameters `rel_igas_00` and `rel_igas_01_04` in place of `rel_igas_04`; a parameter for a band that does not exist is now an error.
* The rate of ageing `r_age` is a rate for each age group (that of the last is not used), so that age groups can differ in width. A single rate is still accepted by `model_parameters()` and `demographic_exit_rates()`, and applies to every age group.
* The age bands that each age group belongs to are a parameter of the model, `ukhsa_band` (a matrix with a row for each band and a column for each age group), which is set for the age groups of `helium_age_groups()`; the model no longer assumes them for 16 age groups. With other numbers of age groups the outputs by band are zero unless `ukhsa_band` is given.
* `mean_age_spline()` evaluates the spline at the middle of each year of age (at 0.5 for those under one, and so on) in place of the start, since that is the mean age of people of that age in whole years. A bracket can be a single year. Before, the value for those under one would have been that of the spline at birth, which is zero for `age_spline_gamma_dist()` without a level.

# gasworks 0.7.0

* Contact between age groups is now given as the pairwise contact intensity `gamma` (contacts per day between one person in age group `i` and one person in age group `j`, a symmetric matrix), which replaces the matrix `m` of numbers of contacts; the contacts made at school are `gamma_school`, which replaces `m_school`. The model calculates the per-capita contact matrix from the current size of each age group, `C[i, j] = gamma[i, j] * N[j]`, so that the total contacts between age groups, `M[i, j] = N[i] * C[i, j]`, are symmetric however the age groups change in size. Before, `m` was the per-capita matrix held fixed, and contacts did not balance unless the age groups were the sizes it was made for. `gamma` is scaled by the size of the whole population at the start over its current size, so that the contacts each person has do not rise as the whole population grows. To convert a per-capita matrix that balances for a population `N`, divide column `j` by `N[j]`. With a single age group the model is unchanged, and `demographic_parameters()` gives the same mixing as before.
* New model output `contacts`, the contacts per day of one person in each age group (the row sums of `C`).
* `age_spline_gamma()` is renamed `age_spline_gamma_dist()`, to distinguish the gamma distribution that gives its shape from the contact intensity `gamma`.

# gasworks 0.6.0

* The probability that a symptomatic infection becomes scarlet fever can fall with exposure: each completed infection multiplies it by `eta_F`, or the effect of each exposure class can be given as `rel_scarlet_fever`. By default there is no effect.
* `age_spline_gamma()` takes an optional fourth coefficient, the level that the spline starts from at age zero and returns to at older ages (zero if not given). In the age-structured model this is `b3_phi_S` for the etiologic fraction and `b3_prev_A` for carriage.
* The risk of invasive disease on exposure can differ by age (`rel_igas`, by age group; in the age-structured model the parameters `rel_igas_<band>` for the bands of `helium_igas_age_bands()`), and the age-structured model can be fitted to the age distribution of invasive disease: `helium_igas_by_age()` prepares counts of cases by age over a number of periods, which are passed to `helium_filter()` as `igas_by_age`. Only the proportion of each period's cases in each band is compared (beta-binomial, with parameter `rho_igas_age`); the number of cases is still fitted through the weekly count. New model output `igas_age_share`.
* Contact between age groups can fall in school holidays: on the days that schools are closed (`school_open`, the proportion open on each day from day zero) a proportion `kappa_school` of the contacts made at school (`m_school`, part of the contact matrix `m`) is lost. The starting position uses the contact matrix averaged over the calendar. By default there is no effect.
* The age-structured model can be fitted to studies of the share of pharyngitis that is GAS through its own share: its consultations for GAS pharyngitis divided by the consultations for pharyngitis of any cause that were observed, over chosen weeks and the ages each study covers. New function `helium_studies()` prepares the studies, which are passed to `helium_filter()` and `helium_prepare_data()` as `studies`, with their `parameters` given to `helium_packer()` as fixed parameters. The model is then not fitted to the weekly rates of consultation for pharyngitis, only to their mean level by age, and needs neither the etiologic fraction (`phi_S`, now optional) nor `k_gp` for pharyngitis. Studies vary around the model's share (beta-binomial, with parameter `rho_share`). New model output `study_share`, included in `helium_saved_states()`.
* The cross-sectional studies that the age-structured model is fitted to can vary around the model's value: with parameters `rho_phi_S` (etiologic fraction) or `rho_prev_A` (carriage), the number positive in each study is beta-binomial, so that no study is more informative than a binomial sample of size `1 / rho`. Without them the studies are binomial, as before.
* The net rate of leaving the population (`omega`) can vary by day, as births (`alpha`) already could: it is passed to the model as a matrix with a row for each age group and a column for each day from day zero, and the last column is used for later days. A vector is still accepted by `model_parameters()`, for rates that do not vary. New function `demographic_exit_rates()` calculates the rates that reproduce the observed size of each age group at a series of times, so that the demography of the model need not be fitted.

# gasworks 0.5.0

* Immunity can be partial, and build with exposure. The population is divided into `n_class` exposure classes by the number of infections each person has completed (the last class is absorbing). Each completed infection, with or without symptoms, multiplies susceptibility to infection by `eta_U` and the probability that an infection is symptomatic by `eta_S`; the effect of each class can instead be given as `rel_susceptibility` and `rel_symptoms`. With one class, the default, the model is unchanged.
* The period of complete immunity after infection (`R`) is now optional: with a duration `delta_R` of zero, the new default, there is none. `delta_R`, `p_R` and `prev_R` (or its spline coefficients in the age-structured model) need not be given.
* The initial states have a dimension for the exposure class: `U0` is a matrix (age group x class), and `A0`, `E0`, `S0`, `P0`, `F0` and `R0` are arrays (age group x class x stage). New function `initial_exposure()` gives the initial distribution of each age group between the classes, derived from the initial prevalence of carriage and the transmission parameters.
* The model can be started before day zero, to let it settle before the period of interest: `hydrogen_filter()`, `helium_filter()` and `model_simulate()` gain an argument `burnin`, the number of days (a whole number of weeks) of burn-in. The starting position then applies at the start of the burn-in. Births and the probability of reporting are held at their first values until day zero.
* With more than one exposure class, the initial prevalence of carriage `prev_A` is now its mean over the year (as `initial_exposure()` requires), and the number of carriers at the start is adjusted to the point of the season, so that the model starts on its seasonal cycle. New function `seasonal_carriage()` gives the adjustment. With a single class `prev_A` remains the prevalence at the start; `prev_A_mean` changes either.
* New model output `prev_class`, the proportion of each age group in each exposure class, which is included in `helium_saved_states()`.

# gasworks 0.4.1

* GP scarlet fever consultations can be fitted as weekly counts, given the exposure (covered person-days) they come from, with a negative binomial distribution: data `scarlet_fever_consultations[_<group>]` and `gp_exposure[_<group>]`, overdispersion `k_gp_sf`, and an optional background rate `gp_sf_background`. Counts are used wherever they are supplied; the comparison of rates is unchanged.
* The likelihood of the GP pharyngitis rates is now a density of the observed rate: observed ~ Normal(modelled GAS rate / etiologic fraction, `k_gp` / etiologic fraction). This multiplies the previous likelihood by the etiologic fraction for each observation; without that factor the likelihood was unbounded as the fraction, the modelled rate and `k_gp` approached zero.

# gasworks 0.4.0

* Port the model to `odin2` and `dust2`, and the fitting functions to `monty`, replacing `odin.dust`, `dust` and `mcstate`. In deterministic mode the model reproduces the trajectories and likelihood of version 0.3.6.
* Time is now measured in days (with a default time step of one day) and durations (`delta_*`) are passed to the model in days. Transmission and demographic rates are still given per week.
* The comparison to data is now written in odin, and is always compiled. `hydrogen_compare()` and `helium_compare()` remain as reference implementations in R.
* `hydrogen_filter()` and `helium_filter()` return `dust2` filters. The likelihood of the time-invariant data used by the helium model is now created with `helium_constant_likelihood()`.
* New functions `model_simulate()`, `hydrogen_packer()`, `helium_packer()`, `hydrogen_saved_states()` and `helium_saved_states()`; the last two replace `hydrogen_index()` and `helium_index()`.
* `model_parameters()` no longer replaces supplied values of `k_gp` and `k_hpr` with 1, which meant that the fitted values were not used in the likelihood.
* There is no transmission from an age group with no population (previously this gave a force of infection of `NaN`).

# gasworks 0.3.5

* Compiled compare function allowing running on a GPU

# gasworks 0.3.3

* helium_compare: use total daily pharyngitis rate when age-disaggregated unavaliable
* outputt UKHSA-aggregated etiologic fraction from model

# gasworks 0.3.2

* update helium and hydrogen compare to fit to GP scarlet fever incidence,
as well as notifiable cases (subject to time-varying under-reporting)

# gasworks 0.3.1

* update helium compare to use Normal for pharyngitis rates and Dirichlet for scarlet fever proportions

# gasworks 0.3.0

* add running and fitting functions for both hydrogen and helium models

# gasworks 0.2.0

* reduce helium age groups to 16, so max group is 75+

# gasworks 0.1.12

* output new model states: prev_A and prev_R, will scale by age

# gasworks 0.1.11

* output new model states: gas_pharyngitis_inc, pharyngitis_inc (all-cause
cases)
* when n_group == 19, additionally output: 
proportion of scarlet fever cases, proportion of all-cause pharyngitis cases,
proportion of all-cause pharyngitis or scarlet fever cases in each  UKHSA age
group

# gasworks 0.1.10

* update model date functions to align with UKHSA epi weeks, which end on Sunday
i.e. model week 1 ends on Sun 5 Jan 2014.

# gasworks 0.1.9

* output daily incidence rates (based on 7-day average) for scarlet fever and
pharyngitis-or-scarlet-fever
* allow fitting of daily incidence rates by age-groups reported in GP
surveillance


# gasworks 0.1.7

* allow time in each compartment to be Erlang distributed

# gasworks 0.1.6

* add pre scarlet fever compartment P (pharyngitis symptoms but no rash)

# gasworks 0.1.5

* remove iGAS compartment - output iGAS cases at observation level

# gasworks 0.1.4

* add time-varying births
* add under-reporting of pharyngitis (p_T)

# gasworks 0.1.3

* allow immigration via negative omega

# gasworks 0.1.2

* add aging between groups
* make all demographic processes deterministic

# gasworks 0.1.1

* add age-structure to model

# gasworks 0.1.0

* add stochastic compartmental model of GAS transmission and pmcmc fitting
capabilities via mrc-ide/mcstate.git

# gasworks 0.0.1

* initial setup
