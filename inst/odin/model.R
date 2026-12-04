## Stochastic model of group A Streptococcus transmission.
##
## Time and durations are measured in days. Transmission and demographic rates
## are given per week (as in the data, which are weekly), so we convert the time
## step into weeks here:
dt_week <- dt / 7
# Arrays are indexed by i: age group, j: exposure class, k: Erlang compartment
n_group <- parameter(1, type = "integer", constant = TRUE)

## Exposure classes. The population is divided by the number of infections
## that each person has completed: none, one, two, ... up to n_class - 1 or
## more (the last class is absorbing). Immunity is partial and accumulates
## with exposure: each class has a susceptibility to infection relative to
## that of people who have never been infected (rel_susceptibility), a
## probability of symptoms if infected (p_symptoms) and a probability that
## a symptomatic infection becomes scarlet fever (p_scarlet_fever), each of
## which can also differ by age group. Any infection, symptomatic or not,
## moves a person up one class when it ends. A person keeps the class they were infected in
## until then, so that an infected person's class counts the infections they
## had completed when they were infected.
##
## With one class (the default) there is no partial immunity, and the only
## protection is the period of complete immunity (R) described below.
n_class <- parameter(1, type = "integer", constant = TRUE)
rel_susceptibility <- parameter()
dim(rel_susceptibility) <- n_class

## Daily time-varying inputs; values are held at their last entry after the
## end of the series, and at their first before time zero (the model can be
## started earlier, to let it settle before the period of interest)
alpha_t <- alpha[max(1, min(as.integer(time) + 1, length(alpha)))]
## Net rate of leaving the population, by age group (rows) and day (columns)
omega_t[] <- omega[i, max(1, min(as.integer(time) + 1, ncol(omega)))]
## Probability of reporting a scarlet fever case (time-varying)
q_F_t <- q_F[max(1, min(as.integer(time) + 1, length(q_F)))]

## Core equations for transitions between compartments:
update(U[, ])   <- U[i, j]    + dem_U[i, j]    + gas_U[i, j]
update(A[, , ]) <- A[i, j, k] + dem_A[i, j, k] + gas_A[i, j, k]
update(E[, , ]) <- E[i, j, k] + dem_E[i, j, k] + gas_E[i, j, k]
update(S[, , ]) <- S[i, j, k] + dem_S[i, j, k] + gas_S[i, j, k]
update(P[, , ]) <- P[i, j, k] + dem_P[i, j, k] + gas_P[i, j, k]
update(F[, , ]) <- F[i, j, k] + dem_F[i, j, k] + gas_F[i, j, k]
update(R[, , ]) <- R[i, j, k] + dem_R[i, j, k] + gas_R[i, j, k]
update(N[])     <- N[i] + dem_N[i]

n_Nx[] <- sum(n_Ux[i, ]) + sum(n_Ex[i, , ]) + sum(n_Ax[i, , ]) +
  sum(n_Sx[i, , ]) + sum(n_Px[i, , ]) + sum(n_Fx[i, , ]) + sum(n_Rx[i, , ])

dem_N[] <- sum(dem_U[i, ]) + sum(dem_E[i, , ]) + sum(dem_A[i, , ]) +
  sum(dem_S[i, , ]) + sum(dem_P[i, , ]) + sum(dem_F[i, , ]) +
  sum(dem_R[i, , ])

## Output prevalence
update(prev_A[]) <- sum(A[i, , ]) / N[i]
update(prev_R[]) <- sum(R[i, , ]) / N[i]
## Proportion of each age group in each exposure class (in any compartment)
update(prev_class[, ]) <- (
  U[i, j] + sum(A[i, j, ]) + sum(E[i, j, ]) + sum(S[i, j, ]) +
    sum(P[i, j, ]) + sum(F[i, j, ]) + sum(R[i, j, ])) / N[i]

## Output incidence flows:
update(births_inc) <- births_inc + sum(n_xU[])

update(net_leavers_inc) <- net_leavers_inc + sum(n_Nx[])

update(infections_inc) <- infections_inc + sum(n_UE) + sum(n_UA)

## Cases of GAS pharyngitis are all symptomatic infections, counted as they
## leave incubation: those that will become scarlet fever (n_EP) have
## pharyngitis for delta_P days before the rash, and are counted with the
## rest (n_ES). A case of scarlet fever is therefore also a case of
## pharyngitis, counted earlier.
n_symptomatic[] <- sum(n_ES[i, ]) + sum(n_EP[i, ])
new_gas_pharyngitis_inc_by_group[] <-
  gas_pharyngitis_inc_by_group[i] + n_symptomatic[i]
update(gas_pharyngitis_inc_by_group[]) <- new_gas_pharyngitis_inc_by_group[i]

new_scarlet_fever_inc_by_group[] <-
  scarlet_fever_inc_by_group[i] + sum(n_PF[i, ])
update(scarlet_fever_inc_by_group[]) <- new_scarlet_fever_inc_by_group[i]

# output all-group incidence flows
update(gas_pharyngitis_inc) <- sum(new_gas_pharyngitis_inc_by_group[])
update(scarlet_fever_inc) <- sum(new_scarlet_fever_inc_by_group[])
update(scarlet_fever_cases) <- round(sum(new_scarlet_fever_inc_by_group[]) * q_F_t)
update(igas_inc) <- igas_inc + sum(n_I[])

## Output daily incidence rate per 100,000 population
 w[] <- N[i] / 1e5 * 7
update(daily_gas_pharyngitis_rate) <-
sum(new_gas_pharyngitis_inc_by_group[]) * p_T / sum(w[])
update(daily_scarlet_fever_rate) <-
  sum(new_scarlet_fever_inc_by_group[]) / sum(w[])

## When using the age-structured model (helium) output incidence rates for
## the age bands used by UK GP surveillance:
##   under 1, 1-4, 5-14, 15-44, 45-64, 65-74, 75+
## ukhsa_band[b, i] is 1 if age group i is in band b, and 0 otherwise (it is
## all zero if the model does not have these age groups, when the outputs
## by band are zero).
ukhsa_band <- parameter()
dim(ukhsa_band, band_w, band_pharyngitis, band_sf, band_phi, band_n) <-
  c(7, n_group)
band_w[, ] <- ukhsa_band[i, j] * w[j]
band_pharyngitis[, ] <- ukhsa_band[i, j] * new_gas_pharyngitis_inc_by_group[j]
band_sf[, ] <- ukhsa_band[i, j] * new_scarlet_fever_inc_by_group[j]

## Output daily GAS pharyngitis rates by band
update(daily_gas_pharyngitis_rate_00) <- (
  if (sum(band_w[1, ]) > 0)
    sum(band_pharyngitis[1, ]) * p_T / sum(band_w[1, ]) else 0)
update(daily_gas_pharyngitis_rate_01_04) <- (
  if (sum(band_w[2, ]) > 0)
    sum(band_pharyngitis[2, ]) * p_T / sum(band_w[2, ]) else 0)
update(daily_gas_pharyngitis_rate_05_14) <- (
  if (sum(band_w[3, ]) > 0)
    sum(band_pharyngitis[3, ]) * p_T / sum(band_w[3, ]) else 0)
update(daily_gas_pharyngitis_rate_15_44) <- (
  if (sum(band_w[4, ]) > 0)
    sum(band_pharyngitis[4, ]) * p_T / sum(band_w[4, ]) else 0)
update(daily_gas_pharyngitis_rate_45_64) <- (
  if (sum(band_w[5, ]) > 0)
    sum(band_pharyngitis[5, ]) * p_T / sum(band_w[5, ]) else 0)
update(daily_gas_pharyngitis_rate_65_74) <- (
  if (sum(band_w[6, ]) > 0)
    sum(band_pharyngitis[6, ]) * p_T / sum(band_w[6, ]) else 0)
update(daily_gas_pharyngitis_rate_75) <- (
  if (sum(band_w[7, ]) > 0)
    sum(band_pharyngitis[7, ]) * p_T / sum(band_w[7, ]) else 0)

## Output daily scarlet fever rates by band
update(daily_scarlet_fever_rate_00) <- (
  if (sum(band_w[1, ]) > 0) sum(band_sf[1, ]) / sum(band_w[1, ]) else 0)
update(daily_scarlet_fever_rate_01_04) <- (
  if (sum(band_w[2, ]) > 0) sum(band_sf[2, ]) / sum(band_w[2, ]) else 0)
update(daily_scarlet_fever_rate_05_14) <- (
  if (sum(band_w[3, ]) > 0) sum(band_sf[3, ]) / sum(band_w[3, ]) else 0)
update(daily_scarlet_fever_rate_15_44) <- (
  if (sum(band_w[4, ]) > 0) sum(band_sf[4, ]) / sum(band_w[4, ]) else 0)
update(daily_scarlet_fever_rate_45_64) <- (
  if (sum(band_w[5, ]) > 0) sum(band_sf[5, ]) / sum(band_w[5, ]) else 0)
update(daily_scarlet_fever_rate_65_74) <- (
  if (sum(band_w[6, ]) > 0) sum(band_sf[6, ]) / sum(band_w[6, ]) else 0)
update(daily_scarlet_fever_rate_75) <- (
  if (sum(band_w[7, ]) > 0) sum(band_sf[7, ]) / sum(band_w[7, ]) else 0)

## Output weekly scarlet fever cases by band
update(scarlet_fever_inc_00) <- sum(band_sf[1, ])
update(scarlet_fever_inc_01_04) <- sum(band_sf[2, ])
update(scarlet_fever_inc_05_14) <- sum(band_sf[3, ])
update(scarlet_fever_inc_15_44) <- sum(band_sf[4, ])
update(scarlet_fever_inc_45_64) <- sum(band_sf[5, ])
update(scarlet_fever_inc_65_74) <- sum(band_sf[6, ])
update(scarlet_fever_inc_75) <- sum(band_sf[7, ])

# weight phi_S by population size
weighted_phi_S[] <- phi_S[i] * N[i]

update(etiologic_fraction) <- sum(weighted_phi_S[]) / sum(N[])

## Output etiologic fraction by band
band_phi[, ] <- ukhsa_band[i, j] * weighted_phi_S[j]
band_n[, ] <- ukhsa_band[i, j] * N[j]
update(etiologic_fraction_00) <- (
  if (sum(band_n[1, ]) > 0) sum(band_phi[1, ]) / sum(band_n[1, ]) else 0)
update(etiologic_fraction_01_04) <- (
  if (sum(band_n[2, ]) > 0) sum(band_phi[2, ]) / sum(band_n[2, ]) else 0)
update(etiologic_fraction_05_14) <- (
  if (sum(band_n[3, ]) > 0) sum(band_phi[3, ]) / sum(band_n[3, ]) else 0)
update(etiologic_fraction_15_44) <- (
  if (sum(band_n[4, ]) > 0) sum(band_phi[4, ]) / sum(band_n[4, ]) else 0)
update(etiologic_fraction_45_64) <- (
  if (sum(band_n[5, ]) > 0) sum(band_phi[5, ]) / sum(band_n[5, ]) else 0)
update(etiologic_fraction_65_74) <- (
  if (sum(band_n[6, ]) > 0) sum(band_phi[6, ]) / sum(band_n[6, ]) else 0)
update(etiologic_fraction_75) <- (
  if (sum(band_n[7, ]) > 0) sum(band_phi[7, ]) / sum(band_n[7, ]) else 0)

## Force of infection
## The share of consultations for pharyngitis that are GAS, for comparison
## with studies that swabbed patients presenting with a sore throat. The
## model's consultations for GAS pharyngitis and the person-days they arise
## from are accumulated by age group over the days marked in share_window
## (the weeks for which the observed rate of consultation for pharyngitis of
## any cause, all_cause_rate, was calculated). For each study the share is
## the model's GAS consultations divided by the consultations of any cause
## that were observed, each summed over the age groups that the study covers
## (study_weight is the proportion of each age group that it includes).
share_t <- if (time < 0) 0 else
  share_window[max(1, min(as.integer(time) + 1, length(share_window)))]
new_cum_gas_pharyngitis[] <-
  cum_gas_pharyngitis[i] + n_symptomatic[i] * share_t
new_cum_person_days[] <- cum_person_days[i] + N[i] * dt * share_t
update(cum_gas_pharyngitis[]) <- new_cum_gas_pharyngitis[i]
update(cum_person_days[]) <- new_cum_person_days[i]
study_gas_part[, ] <- study_weight[i, j] * new_cum_gas_pharyngitis[j]
study_all_part[, ] <-
  study_weight[i, j] * new_cum_person_days[j] * all_cause_rate[j]
study_gas[] <- sum(study_gas_part[i, ]) * p_T
study_all[] <- sum(study_all_part[i, ])
update(study_share[]) <- if (study_all[i] > 0) study_gas[i] / study_all[i] else 0

## Invasive disease by age. Cases are counted for each of a number of
## observations, each of which covers some age groups (igas_age_group, one
## where an age group is included) over some days (igas_age_window, one on
## the days included, from day zero), along with the cases at all ages over
## the same days. The share of an observation is the first as a proportion
## of the second, for comparison with the age distribution of reported cases.
igas_age_t <- if (time < 0) 0 else
  min(as.integer(time) + 1, igas_age_n_day)
new_igas_age_part[, ] <- igas_age_group[i, j] * n_I[j]
new_igas_age_count[] <- igas_age_count[i] + sum(new_igas_age_part[i, ]) *
  (if (igas_age_t > 0) igas_age_window[i, igas_age_t] else 0)
new_igas_age_total[] <- igas_age_total[i] + sum(n_I[]) *
  (if (igas_age_t > 0) igas_age_window[i, igas_age_t] else 0)
update(igas_age_count[]) <- new_igas_age_count[i]
update(igas_age_total[]) <- new_igas_age_total[i]
update(igas_age_share[]) <- if (new_igas_age_total[i] > 0)
  new_igas_age_count[i] / new_igas_age_total[i] else 0

update(beta_t) <- beta * (1 + sigma * cos(2 * pi * (t0 + time - t_s) / 365.25))
## Contact between age groups, in the usual notation for contact matrices:
##
##   gamma[i, j]  the pairwise contact intensity: contacts per day between
##                one person in age group i and one person in age group j.
##                Symmetric. This is the parameter.
##   C[i, j]      the per-capita contact matrix: contacts per day that one
##                person in group i has with people in group j,
##                C[i, j] = gamma[i, j] * N[j]
##   c[i]         the contacts per day of one person in group i, the sum of
##                C[i, j] over j
##   M[i, j]      the total contacts per day between groups i and j,
##                M[i, j] = N[i] * C[i, j] = gamma[i, j] * N[i] * N[j]
##
## C is calculated from the current size of each age group, so that M is
## symmetric (contacts balance between age groups) however the age groups
## change in size. gamma is scaled by the size of the whole population
## relative to its size at the start (contact_scale), so that the contacts
## each person has do not rise as the whole population grows.
##
## Contact falls when schools are closed: a proportion kappa_school of the
## contacts made at school (gamma_school, which are part of gamma) is lost.
## school_open is the proportion of schools open on each day (from day zero;
## its first value is used before then, and its last value after it ends).
school_closed <-
  1 - school_open[max(1, min(as.integer(time) + 1, length(school_open)))]
gamma_t[, ] <-
  gamma[i, j] - kappa_school * school_closed * gamma_school[i, j]
N_total <- sum(N)
contact_scale <- if (N_total > 0) sum(N0_group) / N_total else 0
C[, ] <- contact_scale * gamma_t[i, j] * N[j]
## (there is no transmission from an age group with no population)
lambda[, ] <- if (N[j] > 0) beta_t * C[i, j] *
  (sum(A[j, , ]) * theta_A + sum(S[j, , ]) + sum(P[j, , ])) / N[j] else 0
foi[] <- sum(lambda[i, ])
## c[i], the contacts per day of one person in each age group
update(contacts[]) <- sum(C[i, ])

## Total rates of transmission out of each (sub)compartment. The force of
## infection is a rate per week; durations (delta) are in days, so the rates
## of progression are per day. Susceptibility to infection depends on the
## exposure class.
r_U[, ] <- foi[i] * rel_susceptibility[j]
r_A[]  <- k_A / delta_A
r_E[]  <- k_E / delta_E
r_S[]  <- k_S / delta_S
r_P[]  <- k_P / delta_P
r_F[]  <- k_F / delta_F
## Complete immunity (R) is optional: if its duration is zero then nobody
## enters R, and anybody who starts there leaves on the first step
p_leave_R <- if (delta_R > 0) 1 - exp(-k_R / delta_R * dt) else 1
# rate of developing iGAS
## (the risk of invasive disease on exposure can differ by age group)
r_I[]  <- foi[i] * p_I * rel_igas[i]

## Calculate number of births
n_xU[1] <- round(alpha_t * dt_week)

## Calculate net number of leavers from each compartment - deterministic
## note that this can be negative when there is a net population increase due
## to immigration > emigration + death. entrants are distributed across disease
## states in proportion to the general population.
n_Ux[, ]   <- round(U[i, j] * omega_t[i] * dt_week)
n_Ax[, , ] <- round(A[i, j, k] * omega_t[i] * dt_week)
n_Ex[, , ] <- round(E[i, j, k] * omega_t[i] * dt_week)
n_Sx[, , ] <- round(S[i, j, k] * omega_t[i] * dt_week)
n_Px[, , ] <- round(P[i, j, k] * omega_t[i] * dt_week)
n_Fx[, , ] <- round(F[i, j, k] * omega_t[i] * dt_week)
n_Rx[, , ] <- round(R[i, j, k] * omega_t[i] * dt_week)

## calculate net ageing, at the rate for each age group (r_age: the last,
## which nobody ages out of, is not used); people keep their exposure class
## as they age
n_Ui[, ] <- (if (i > 1) U[i - 1, j] * r_age[i - 1] else 0) -
  (if (i < n_group) U[i, j] * r_age[i] else 0)
n_Ai[, , ] <- (if (i > 1) A[i - 1, j, k] * r_age[i - 1] else 0) -
  (if (i < n_group) A[i, j, k] * r_age[i] else 0)
n_Ei[, , ] <- (if (i > 1) E[i - 1, j, k] * r_age[i - 1] else 0) -
  (if (i < n_group) E[i, j, k] * r_age[i] else 0)
n_Si[, , ] <- (if (i > 1) S[i - 1, j, k] * r_age[i - 1] else 0) -
  (if (i < n_group) S[i, j, k] * r_age[i] else 0)
n_Pi[, , ] <- (if (i > 1) P[i - 1, j, k] * r_age[i - 1] else 0) -
  (if (i < n_group) P[i, j, k] * r_age[i] else 0)
n_Fi[, , ] <- (if (i > 1) F[i - 1, j, k] * r_age[i - 1] else 0) -
  (if (i < n_group) F[i, j, k] * r_age[i] else 0)
n_Ri[, , ] <- (if (i > 1) R[i - 1, j, k] * r_age[i - 1] else 0) -
  (if (i < n_group) R[i, j, k] * r_age[i] else 0)

## Calculate all demographic changes; births have never been infected, so
## enter the first exposure class
dem_U[, ] <- (if (j == 1) n_xU[i] else 0) +
  round(n_Ui[i, j] * dt_week) - n_Ux[i, j]
dem_A[, , ] <- round(n_Ai[i, j, k] * dt_week) - n_Ax[i, j, k]
dem_E[, , ] <- round(n_Ei[i, j, k] * dt_week) - n_Ex[i, j, k]
dem_S[, , ] <- round(n_Si[i, j, k] * dt_week) - n_Sx[i, j, k]
dem_P[, , ] <- round(n_Pi[i, j, k] * dt_week) - n_Px[i, j, k]
dem_F[, , ] <- round(n_Fi[i, j, k] * dt_week) - n_Fx[i, j, k]
dem_R[, , ] <- round(n_Ri[i, j, k] * dt_week) - n_Rx[i, j, k]

## Draws from binomial distributions for numbers leaving each compartment
## all demographic transitions are done first
n_U[, ] <- Binomial(U[i, j] + dem_U[i, j], 1 - exp(-r_U[i, j] * dt_week))
n_A[, , ] <- Binomial(A[i, j, k] + dem_A[i, j, k], 1 - exp(-r_A[i] * dt))
n_E[, , ] <- Binomial(E[i, j, k] + dem_E[i, j, k], 1 - exp(-r_E[i] * dt))
n_S[, , ] <- Binomial(S[i, j, k] + dem_S[i, j, k], 1 - exp(-r_S[i] * dt))
n_P[, , ] <- Binomial(P[i, j, k] + dem_P[i, j, k], 1 - exp(-r_P[i] * dt))
n_F[, , ] <- Binomial(F[i, j, k] + dem_F[i, j, k], 1 - exp(-r_F[i] * dt))
n_R[, , ] <- Binomial(R[i, j, k] + dem_R[i, j, k], p_leave_R)

# Number developing iGAS, applies to whole population
n_I[] <- Binomial(N[i] + dem_N[i], 1 - exp(-r_I[i] * dt_week))

## Draw the numbers of transitions between compartments. The probability
## that an infection is symptomatic, and that a symptomatic infection
## becomes scarlet fever, depend on the age group and exposure class.
n_UE[, ] <- Binomial(n_U[i, j], p_symptoms[i, j])
n_UA[, ] <- n_U[i, j] - n_UE[i, j]
n_AR[, ] <- Binomial(n_A[i, j, k_A], p_R)
n_AU[, ] <- n_A[i, j, k_A] - n_AR[i, j]
n_EP[, ] <- Binomial(n_E[i, j, k_E], p_scarlet_fever[i, j])
n_ES[, ] <- n_E[i, j, k_E] - n_EP[i, j]
n_SR[, ] <- n_S[i, j, k_S]
n_PF[, ] <- n_P[i, j, k_P]
n_FR[, ] <- n_F[i, j, k_F]
n_RU[, ] <- n_R[i, j, k_R]

## Those whose infection ends with complete immunity enter R, unless it has
## no duration, in which case they return to U at once
use_R <- if (delta_R > 0) 1 else 0
n_xR[, ] <- n_AR[i, j] + n_SR[i, j] + n_FR[i, j]
## Everybody returning to U, by the exposure class they were infected in
n_return[, ] <- n_AU[i, j] + n_RU[i, j] + (1 - use_R) * n_xR[i, j]

## GAS transitions. Those returning to U move up one exposure class, except
## from the last class, which they stay in.
gas_U[, ] <- (if (j > 1) n_return[i, j - 1] else 0) +
  (if (j == n_class) n_return[i, j] else 0) - n_U[i, j]
gas_E[, , ] <- (if (k == 1) n_UE[i, j] else n_E[i, j, k - 1]) - n_E[i, j, k]
gas_A[, , ] <- (if (k == 1) n_UA[i, j] else n_A[i, j, k - 1]) - n_A[i, j, k]
gas_S[, , ] <- (if (k == 1) n_ES[i, j] else n_S[i, j, k - 1]) - n_S[i, j, k]
gas_P[, , ] <- (if (k == 1) n_EP[i, j] else n_P[i, j, k - 1]) - n_P[i, j, k]
gas_F[, , ] <- (if (k == 1) n_PF[i, j] else n_F[i, j, k - 1]) - n_F[i, j, k]
gas_R[, , ] <- (if (k == 1) use_R * n_xR[i, j]
                else n_R[i, j, k - 1]) - n_R[i, j, k]

## Initial states:
initial(U[, ]) <- U0[i, j]
initial(A[, , ]) <- A0[i, j, k]
initial(E[, , ]) <- E0[i, j, k]
initial(S[, , ]) <- S0[i, j, k]
initial(P[, , ]) <- P0[i, j, k]
initial(F[, , ]) <- F0[i, j, k]
initial(R[, , ]) <- R0[i, j, k]
N0_class[, ] <- U0[i, j] + sum(A0[i, j, ]) + sum(E0[i, j, ]) +
  sum(S0[i, j, ]) + sum(P0[i, j, ]) + sum(F0[i, j, ]) + sum(R0[i, j, ])
N0_group[] <- sum(N0_class[i, ])
initial(N[]) <- N0_group[i]
initial(prev_A[]) <- sum(A0[i, , ]) / N0_group[i]
initial(prev_R[]) <- sum(R0[i, , ]) / N0_group[i]
initial(prev_class[, ]) <- N0_class[i, j] / N0_group[i]
initial(contacts[]) <- 0

initial(gas_pharyngitis_inc_by_group[], zero_every = 7) <- 0
initial(scarlet_fever_inc_by_group[], zero_every = 7) <- 0
initial(infections_inc, zero_every = 7) <- 0
initial(gas_pharyngitis_inc) <- 0
initial(scarlet_fever_inc) <- 0
initial(scarlet_fever_cases) <- 0
initial(igas_inc, zero_every = 7) <- 0
initial(births_inc, zero_every = 7) <- 0
initial(net_leavers_inc, zero_every = 7) <- 0
initial(cum_gas_pharyngitis[]) <- 0
initial(cum_person_days[]) <- 0
initial(study_share[]) <- 0
initial(igas_age_count[]) <- 0
initial(igas_age_total[]) <- 0
initial(igas_age_share[]) <- 0
initial(beta_t) <- 0
initial(daily_gas_pharyngitis_rate) <- 0
initial(daily_scarlet_fever_rate) <- 0
initial(etiologic_fraction) <- 0

initial(daily_gas_pharyngitis_rate_00)   <-  0
initial(daily_gas_pharyngitis_rate_01_04)   <-  0
initial(daily_gas_pharyngitis_rate_05_14) <- 0
initial(daily_gas_pharyngitis_rate_15_44) <- 0
initial(daily_gas_pharyngitis_rate_45_64) <- 0
initial(daily_gas_pharyngitis_rate_65_74) <- 0
initial(daily_gas_pharyngitis_rate_75)    <- 0

initial(daily_scarlet_fever_rate_00)   <-  0
initial(daily_scarlet_fever_rate_01_04)   <-  0
initial(daily_scarlet_fever_rate_05_14) <- 0
initial(daily_scarlet_fever_rate_15_44) <- 0
initial(daily_scarlet_fever_rate_45_64) <- 0
initial(daily_scarlet_fever_rate_65_74) <- 0
initial(daily_scarlet_fever_rate_75)    <- 0

initial(scarlet_fever_inc_00)    <- 0
initial(scarlet_fever_inc_01_04)    <- 0
initial(scarlet_fever_inc_05_14) <- 0
initial(scarlet_fever_inc_15_44) <- 0
initial(scarlet_fever_inc_45_64) <- 0
initial(scarlet_fever_inc_65_74) <- 0
initial(scarlet_fever_inc_75)    <- 0

initial(etiologic_fraction_00)    <- 0
initial(etiologic_fraction_01_04)    <- 0
initial(etiologic_fraction_05_14) <- 0
initial(etiologic_fraction_15_44) <- 0
initial(etiologic_fraction_45_64) <- 0
initial(etiologic_fraction_65_74) <- 0
initial(etiologic_fraction_75)    <- 0

## User defined parameters - default in parentheses:
## Initial number in each state
U0 <- parameter()
A0 <- parameter()
E0 <- parameter()
S0 <- parameter()
P0 <- parameter()
F0 <- parameter()
R0 <- parameter()

beta <- parameter()
gamma <- parameter()
sigma <- parameter()
t0 <- parameter(0) # day of model initialisation
t_s <- parameter()
## The probability that an infection is symptomatic, and that a symptomatic
## infection becomes scarlet fever, by age group and exposure class
p_symptoms <- parameter()
p_scarlet_fever <- parameter()
dim(p_symptoms, p_scarlet_fever) <- c(n_group, n_class)
p_R <- parameter()
p_I <- parameter()
p_T <- parameter()
delta_A <- parameter()
delta_E <- parameter()
delta_S <- parameter()
delta_P <- parameter()
delta_F <- parameter()
delta_R <- parameter()
k_A <- parameter(type = "integer", constant = TRUE)
k_E <- parameter(type = "integer", constant = TRUE)
k_S <- parameter(type = "integer", constant = TRUE)
k_P <- parameter(type = "integer", constant = TRUE)
k_F <- parameter(type = "integer", constant = TRUE)
k_R <- parameter(type = "integer", constant = TRUE)
theta_A <- parameter()

alpha <- parameter() # time-varying number of births
dim(alpha) <- parameter(rank = 1)
omega <- parameter() # time-varying net rate of leaving the population
dim(omega) <- parameter(rank = 2)
r_age <- parameter() # rate of ageing out of each age group, per week

q_F <- parameter()
dim(q_F) <- parameter(rank = 1)

phi_S <- parameter()

## School holidays (see above); by default they have no effect
gamma_school <- parameter()
school_open <- parameter()
dim(school_open) <- parameter(rank = 1)
kappa_school <- parameter(0)

## Studies of the share of pharyngitis that is GAS (see above); by default
## there is one study, with no weight on any age group and no data
n_study <- parameter(1, type = "integer", constant = TRUE)
study_weight <- parameter()
all_cause_rate <- parameter()
share_window <- parameter()
dim(share_window) <- parameter(rank = 1)
dim(study_weight) <- c(n_study, n_group)
dim(all_cause_rate) <- n_group
dim(cum_gas_pharyngitis, new_cum_gas_pharyngitis) <- n_group
dim(cum_person_days, new_cum_person_days) <- n_group
dim(study_gas_part, study_all_part) <- c(n_study, n_group)
dim(study_gas, study_all, study_share) <- n_study

## Invasive disease by age (see above); by default the risk is the same at
## every age, and there is one observation, of no age group, with no data
rel_igas <- parameter()
n_igas_age <- parameter(1, type = "integer", constant = TRUE)
igas_age_n_day <- parameter(1, type = "integer", constant = TRUE)
igas_age_group <- parameter()
igas_age_window <- parameter()
dim(rel_igas) <- n_group
dim(igas_age_group, new_igas_age_part) <- c(n_igas_age, n_group)
dim(igas_age_window) <- c(n_igas_age, igas_age_n_day)
dim(igas_age_count, new_igas_age_count) <- n_igas_age
dim(igas_age_total, new_igas_age_total) <- n_igas_age
dim(igas_age_share) <- n_igas_age

## Object dimensions

dim(gamma, gamma_school, gamma_t, C) <- c(n_group, n_group)
dim(lambda) <- c(n_group, n_group)
dim(foi)   <- n_group
dim(omega_t) <- n_group
dim(phi_S) <- n_group

dim(U, U0) <- c(n_group, n_class)
dim(A, A0) <- c(n_group, n_class, k_A)
dim(E, E0) <- c(n_group, n_class, k_E)
dim(S, S0) <- c(n_group, n_class, k_S)
dim(P, P0) <- c(n_group, n_class, k_P)
dim(F, F0) <- c(n_group, n_class, k_F)
dim(R, R0) <- c(n_group, n_class, k_R)
dim(N, N0_group, r_age) <- n_group
dim(N0_class) <- c(n_group, n_class)

dim(prev_A) <- n_group
dim(prev_R) <- n_group
dim(prev_class) <- c(n_group, n_class)
dim(contacts) <- n_group

dim(r_U) <- c(n_group, n_class)
dim(r_A) <- n_group
dim(r_E) <- n_group
dim(r_S) <- n_group
dim(r_P) <- n_group
dim(r_F) <- n_group
dim(r_I) <- n_group

dim(n_xU) <- n_group

dim(n_U, n_Ux, n_Ui, dem_U, gas_U) <- c(n_group, n_class)
dim(n_A, n_Ax, n_Ai, dem_A, gas_A) <- c(n_group, n_class, k_A)
dim(n_E, n_Ex, n_Ei, dem_E, gas_E) <- c(n_group, n_class, k_E)
dim(n_S, n_Sx, n_Si, dem_S, gas_S) <- c(n_group, n_class, k_S)
dim(n_P, n_Px, n_Pi, dem_P, gas_P) <- c(n_group, n_class, k_P)
dim(n_F, n_Fx, n_Fi, dem_F, gas_F) <- c(n_group, n_class, k_F)
dim(n_R, n_Rx, n_Ri, dem_R, gas_R) <- c(n_group, n_class, k_R)
dim(n_I) <- n_group
dim(n_Nx) <- n_group
dim(dem_N) <- n_group

dim(n_UE, n_UA, n_AR, n_AU, n_EP, n_ES, n_SR, n_PF, n_FR, n_RU) <-
  c(n_group, n_class)
dim(n_xR, n_return) <- c(n_group, n_class)

dim(w) <- n_group
dim(gas_pharyngitis_inc_by_group) <- n_group
dim(n_symptomatic) <- n_group
dim(new_gas_pharyngitis_inc_by_group) <- n_group
dim(scarlet_fever_inc_by_group) <- n_group
dim(new_scarlet_fever_inc_by_group) <- n_group
dim(weighted_phi_S)   <- n_group

## Comparison to data
##
## Data are weekly. Any missing observation is skipped, so that the same
## comparison serves both the single-group (hydrogen) and age-structured
## (helium) models: the former supplies the all-age scarlet fever rate, the
## latter supplies rates by UKHSA age group.
exp_noise <- parameter(1e6) # rate of exponential noise added to case counts
k_gp <- parameter() # standard deviation of GP surveillance rates
k_hpr <- parameter() # overdispersion of notified cases

## Notified scarlet fever and iGAS cases
obs_scarlet_fever_cases <- data()
obs_igas_inc <- data()
noise_scarlet_fever_cases <- Exponential(rate = exp_noise)
noise_igas_inc <- Exponential(rate = exp_noise)
obs_scarlet_fever_cases ~ NegativeBinomial(
  size = 1 / k_hpr, mu = scarlet_fever_cases + noise_scarlet_fever_cases)
obs_igas_inc ~ NegativeBinomial(
  size = 1 / k_hpr, mu = igas_inc + noise_igas_inc)

## GP consultation rates for scarlet fever
obs_daily_scarlet_fever_rate <- data()
obs_daily_scarlet_fever_rate ~ Normal(daily_scarlet_fever_rate, k_gp)
obs_daily_scarlet_fever_rate_00 <- data()
obs_daily_scarlet_fever_rate_01_04 <- data()
obs_daily_scarlet_fever_rate_05_14 <- data()
obs_daily_scarlet_fever_rate_15_44 <- data()
obs_daily_scarlet_fever_rate_45_64 <- data()
obs_daily_scarlet_fever_rate_65_74 <- data()
obs_daily_scarlet_fever_rate_75 <- data()
obs_daily_scarlet_fever_rate_00 ~
  Normal(daily_scarlet_fever_rate_00, k_gp)
obs_daily_scarlet_fever_rate_01_04 ~
  Normal(daily_scarlet_fever_rate_01_04, k_gp)
obs_daily_scarlet_fever_rate_05_14 ~
  Normal(daily_scarlet_fever_rate_05_14, k_gp)
obs_daily_scarlet_fever_rate_15_44 ~
  Normal(daily_scarlet_fever_rate_15_44, k_gp)
obs_daily_scarlet_fever_rate_45_64 ~
  Normal(daily_scarlet_fever_rate_45_64, k_gp)
obs_daily_scarlet_fever_rate_65_74 ~
  Normal(daily_scarlet_fever_rate_65_74, k_gp)
obs_daily_scarlet_fever_rate_75 ~
  Normal(daily_scarlet_fever_rate_75, k_gp)

## GP consultations for scarlet fever, as weekly counts. This is an alternative
## to the comparison of rates above, for use where the population covered by
## the surveillance system is known: gp_exposure is the number of person-days
## (in units of 100,000) that the observed count was drawn from, so that the
## expected count is the modelled daily rate multiplied by the exposure.
## Counts suit streams with few consultations (and many zeros) better than
## a normal distribution on the rate.
k_gp_sf <- parameter(1) # overdispersion of GP scarlet fever consultations
## Rate (per 100,000 per day) of consultations coded as scarlet fever that do
## not arise from the modelled infections (e.g. miscoding), so that the odd
## consultation in a group with no modelled cases that week is not impossible
gp_sf_background <- parameter(0)
obs_scarlet_fever_consultations <- data()
gp_exposure <- data()
noise_scarlet_fever_consultations <- Exponential(rate = exp_noise)
obs_scarlet_fever_consultations ~ NegativeBinomial(
  size = 1 / k_gp_sf,
  mu = (daily_scarlet_fever_rate + gp_sf_background) * gp_exposure +
    noise_scarlet_fever_consultations)
obs_scarlet_fever_consultations_00 <- data()
obs_scarlet_fever_consultations_01_04 <- data()
gp_exposure_00 <- data()
gp_exposure_01_04 <- data()
noise_scarlet_fever_consultations_00 <- Exponential(rate = exp_noise)
noise_scarlet_fever_consultations_01_04 <- Exponential(rate = exp_noise)
obs_scarlet_fever_consultations_00 ~ NegativeBinomial(
  size = 1 / k_gp_sf,
  mu = (daily_scarlet_fever_rate_00 + gp_sf_background) * gp_exposure_00 +
    noise_scarlet_fever_consultations_00)
obs_scarlet_fever_consultations_01_04 ~ NegativeBinomial(
  size = 1 / k_gp_sf,
  mu = (daily_scarlet_fever_rate_01_04 + gp_sf_background) * gp_exposure_01_04 +
    noise_scarlet_fever_consultations_01_04)
obs_scarlet_fever_consultations_05_14 <- data()
gp_exposure_05_14 <- data()
noise_scarlet_fever_consultations_05_14 <- Exponential(rate = exp_noise)
obs_scarlet_fever_consultations_05_14 ~ NegativeBinomial(
  size = 1 / k_gp_sf,
  mu = (daily_scarlet_fever_rate_05_14 + gp_sf_background) * gp_exposure_05_14 +
    noise_scarlet_fever_consultations_05_14)
obs_scarlet_fever_consultations_15_44 <- data()
gp_exposure_15_44 <- data()
noise_scarlet_fever_consultations_15_44 <- Exponential(rate = exp_noise)
obs_scarlet_fever_consultations_15_44 ~ NegativeBinomial(
  size = 1 / k_gp_sf,
  mu = (daily_scarlet_fever_rate_15_44 + gp_sf_background) * gp_exposure_15_44 +
    noise_scarlet_fever_consultations_15_44)
obs_scarlet_fever_consultations_45_64 <- data()
gp_exposure_45_64 <- data()
noise_scarlet_fever_consultations_45_64 <- Exponential(rate = exp_noise)
obs_scarlet_fever_consultations_45_64 ~ NegativeBinomial(
  size = 1 / k_gp_sf,
  mu = (daily_scarlet_fever_rate_45_64 + gp_sf_background) * gp_exposure_45_64 +
    noise_scarlet_fever_consultations_45_64)
obs_scarlet_fever_consultations_65_74 <- data()
gp_exposure_65_74 <- data()
noise_scarlet_fever_consultations_65_74 <- Exponential(rate = exp_noise)
obs_scarlet_fever_consultations_65_74 ~ NegativeBinomial(
  size = 1 / k_gp_sf,
  mu = (daily_scarlet_fever_rate_65_74 + gp_sf_background) * gp_exposure_65_74 +
    noise_scarlet_fever_consultations_65_74)
obs_scarlet_fever_consultations_75 <- data()
gp_exposure_75 <- data()
noise_scarlet_fever_consultations_75 <- Exponential(rate = exp_noise)
obs_scarlet_fever_consultations_75 ~ NegativeBinomial(
  size = 1 / k_gp_sf,
  mu = (daily_scarlet_fever_rate_75 + gp_sf_background) * gp_exposure_75 +
    noise_scarlet_fever_consultations_75)

## GP consultation rates for pharyngitis (all causes). The modelled rate of
## GAS pharyngitis is a fraction (the etiologic fraction) of all pharyngitis,
## so the modelled rate of all pharyngitis is the GAS rate divided by that
## fraction. The standard deviation is scaled in the same way, so that k_gp is
## the standard deviation on the scale of GAS pharyngitis: this is the
## density of obs * etiologic_fraction ~ Normal(modelled GAS rate, k_gp)
## expressed as a density of the observation, which differs from it by a
## factor of the etiologic fraction. Without that factor the likelihood
## increases without limit as the fraction, the modelled rate and k_gp all
## approach zero.
obs_daily_pharyngitis_rate <- data()
obs_daily_pharyngitis_rate ~ Normal(
  daily_gas_pharyngitis_rate / etiologic_fraction,
  k_gp / etiologic_fraction)
obs_daily_pharyngitis_rate_00 <- data()
obs_daily_pharyngitis_rate_01_04 <- data()
obs_daily_pharyngitis_rate_05_14 <- data()
obs_daily_pharyngitis_rate_15_44 <- data()
obs_daily_pharyngitis_rate_45_64 <- data()
obs_daily_pharyngitis_rate_65_74 <- data()
obs_daily_pharyngitis_rate_75 <- data()
obs_daily_pharyngitis_rate_00 ~ Normal(
  daily_gas_pharyngitis_rate_00 / etiologic_fraction_00,
  k_gp / etiologic_fraction_00)
obs_daily_pharyngitis_rate_01_04 ~ Normal(
  daily_gas_pharyngitis_rate_01_04 / etiologic_fraction_01_04,
  k_gp / etiologic_fraction_01_04)
obs_daily_pharyngitis_rate_05_14 ~ Normal(
  daily_gas_pharyngitis_rate_05_14 / etiologic_fraction_05_14,
  k_gp / etiologic_fraction_05_14)
obs_daily_pharyngitis_rate_15_44 ~ Normal(
  daily_gas_pharyngitis_rate_15_44 / etiologic_fraction_15_44,
  k_gp / etiologic_fraction_15_44)
obs_daily_pharyngitis_rate_45_64 ~ Normal(
  daily_gas_pharyngitis_rate_45_64 / etiologic_fraction_45_64,
  k_gp / etiologic_fraction_45_64)
obs_daily_pharyngitis_rate_65_74 ~ Normal(
  daily_gas_pharyngitis_rate_65_74 / etiologic_fraction_65_74,
  k_gp / etiologic_fraction_65_74)
obs_daily_pharyngitis_rate_75 ~ Normal(
  daily_gas_pharyngitis_rate_75 / etiologic_fraction_75,
  k_gp / etiologic_fraction_75)

## Studies of the share of pharyngitis that is GAS: the number of patients
## positive for GAS, of those swabbed, in each study. The share in a study
## varies around the model's share, as studies differ in setting, methods
## and time, with variance rho_share * share * (1 - share); no study is then
## more informative than a binomial sample of size 1 / rho_share. The share
## is kept inside the unit interval, so that a model with more consultations
## for GAS than were observed for any cause is very unlikely, not impossible.
rho_share <- parameter(0.01)
obs_study_positive <- data()
study_tested <- data()
dim(obs_study_positive, study_tested, study_prob) <- n_study
study_prob[] <- min(max(study_share[i], 1e-6), 1 - 1e-6)
obs_study_positive[] ~ BetaBinomial(
  size = study_tested[i], prob = study_prob[i], rho = rho_share)

## Invasive disease by age: the number of reported cases in the age groups
## of each observation, of the number reported at all ages over the same
## period. The proportion varies around the model's share (beta-binomial,
## with variance rho_igas_age * share * (1 - share)), as for the studies
## above. Only the age distribution is compared: the number of cases is
## fitted through the weekly count at all ages.
rho_igas_age <- parameter(0.01)
obs_igas_age <- data()
igas_age_size <- data()
dim(obs_igas_age, igas_age_size, igas_age_prob) <- n_igas_age
igas_age_prob[] <- min(max(igas_age_share[i], 1e-6), 1 - 1e-6)
obs_igas_age[] ~ BetaBinomial(
  size = igas_age_size[i], prob = igas_age_prob[i], rho = rho_igas_age)
