# RUBELLA VACCINATION
#
# Age-structured rubella model adapted from the Berkeley Madonna model
# `rubvacc_cb.mmd` used in the modelling course (Week 2, session 10).
#
# 60 single-year age cohorts (R 1-indexed: position 1 is age 0, position 14
# is age 13). Within each year, normal SEIR-style dynamics. At year-end
# everyone ages one step; cohort 14 (age 13) receives vaccination.

library(modeller)

n_ages = 60

init = list(
    S = rep(999, n_ages),
    E = rep(0, n_ages),
    I = rep(1, n_ages),
    R = rep(0, n_ages)
)

# vacc[k] is the proportion of the entering cohort at age k-1 that gets
# vaccinated during their move into age k-1. Only 13-year-olds vaccinated.
prop_vacc_13   = 0.7
yr_start_vacc  = 150
vacc_at_age_13 = rep(0, n_ages)
vacc_at_age_13[14] = prop_vacc_13

params = list(
    R0 = 6.95,
    latent_period = 10,
    infectious_period = 11,
    births = 1000,
    vacc           = vacc_at_age_13,
    yr_start_vacc  = yr_start_vacc,
    time           = c(0, 300 * 365, 1)
)

equations = function()
{
    N = sum(S + E + I + R)
    beta     = R0 / (N * infectious_period)
    delta    = 1 / latent_period
    gamma    = 1 / infectious_period
    lambda   = beta * sum(I)
    year     = t / 365
    vacc_now = if (year > yr_start_vacc) vacc else rep(0, length(vacc))

    if (t %% 365 == 0) {
        # Aging step. Cohort i takes the values of cohort i-1; cohort 1
        # (newborns) starts fresh from `births`. Vaccination is applied to
        # the cohort moving into age k-1: vacc_now[k] of the entering
        # cohort goes straight to R.
        new(S) = c(births, S[1:59]) * (1 - vacc_now) * (1 - lambda * dt)
        new(E) = c(0, E[1:59]) + lambda * c(births, S[1:59]) * (1 - vacc_now) * dt - c(0, E[1:59]) * delta * dt
        new(I) = c(0, I[1:59]) + (c(0, E[1:59]) * delta - c(0, I[1:59]) * gamma) * dt
        new(R) = c(0, R[1:59]) + c(0, I[1:59]) * gamma * dt + c(births, S[1:59]) * vacc_now
    } else {
        # Within-year disease dynamics, no aging
        new(S) = S - lambda * S * dt
        new(E) = E + (lambda * S - E * delta) * dt
        new(I) = I + (E * delta - I * gamma) * dt
        new(R) = R + I * gamma * dt
    }

    # Quantities of interest, in scalar form for plotting
    record(year         = year)
    record(prop_sus_5   = S[6]  / 1000)   # age 5  -> R index 6
    record(prop_sus_20  = S[21] / 1000)   # age 20 -> R index 21
    record(prop_sus_30  = S[31] / 1000)
    record(prop_sus_all = sum(S) / N)
    record(infous_total = sum(I))
    record(new_infns_per_day = lambda * sum(S))
}

m = difference_model(init, params, equations)

# This is a 300-year run with 1-day steps. ~3 seconds on a modern laptop.
system.time({result = run_model(m)})

show_model(m)

# show_model() doesn't yet support vector-valued compartments. Plot the
# scalar recordings directly instead.
library(ggplot2)

# Susceptibles by age, over time
ggplot(result, aes(x = year)) +
    geom_line(aes(y = prop_sus_5,   colour = "age 05")) +
    geom_line(aes(y = prop_sus_20,  colour = "age 20")) +
    geom_line(aes(y = prop_sus_30,  colour = "age 30")) +
    geom_line(aes(y = prop_sus_all, colour = "all"),  linetype = "dashed") +
    labs(y = "Proportion susceptible", colour = NULL) +
    coord_cartesian(xlim = c(0, 300))

# Total infectious per day
ggplot(result, aes(x = year, y = infous_total)) +
    geom_line() +
    labs(y = "Total infectious") +
    coord_cartesian(xlim = c(0, 300))
