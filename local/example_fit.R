# Fitting example
library(modeller)

# Data
cases = c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 1, 4, 0, 6,
8, 15, 16, 23, 23, 29, 65, 49, 128, 154, 78, 69, 96, 102, 55,
34, 36, 19, 9, 12, 6, 5, 2, 5, 0, 5, 1, 3, 1, 1, 2, 0, 1, 0,
0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)
data = data.frame(t = 0:75, infection = cases)

# Compartments with initial conditions
init = list(
    S = 99999,
    E = 0,
    I = 1,
    R = 0,
    total_infection = 0
)

# Model parameters
params = list(
    latent_period = 2,
    infectious_period = 5,
    R0 = 3, # to fit
    reporting_rate = 0.5, # to fit
    time = c(0, 75)
)

# Model equations
equations = function()
{
    infectious_rate = 1 / latent_period
    rec_rate = 1 / infectious_period
    beta = R0 / infectious_period
    N = S + E + I + R

    d(S) = -beta * I/N * S
    d(E) =  beta * I/N * S - infectious_rate * E
    d(I) =                   infectious_rate * E - rec_rate * I
    d(R) =                                         rec_rate * I
    d(total_infection) = beta * I/N * S * reporting_rate
}

# Build model
m = ode_model(init, params, equations)


# Fitting demo
objective = function(data, predicted, theta)
{
    sum(dpois(data$infection, predicted$infection, log = TRUE))
}

fit = fit_model(m, objective, data = data,
    theta = c(R0 = 3, reporting_rate = 0.1),
    lower = c(R0 = 0, reporting_rate = 0),
    upper = c(R0 = 10, reporting_rate = 1))
fit$theta

# Plot the fitted model against the data
plot(fit$results, series = "infection", overlay = data)

# Log-likelihood surface over a grid of R0 and reporting rate values
library(ggplot2)
surface = expand.grid(
    R0 = seq(0.5, 10, length.out = 60),
    reporting_rate = 10^seq(-3, 0, length.out = 60)
)
surface$ll = NA
for (i in seq_len(nrow(surface))) {
    theta = c(R0 = surface$R0[i], reporting_rate = surface$reporting_rate[i])
    predicted = modeller:::predict_model(m, theta, data)
    surface$ll[i] = objective(data, predicted, theta)
}

# Colour by distance below the best log-likelihood, on a log scale, so that
# both the peak and the rest of the surface are visible
surface$below_best = max(surface$ll) - surface$ll + 1
ggplot(surface, aes(x = R0, y = reporting_rate)) +
    geom_raster(aes(fill = below_best)) +
    geom_contour(aes(z = log10(below_best)), colour = "white", linewidth = 0.2, bins = 15) +
    annotate("point", x = fit$theta[["R0"]], y = fit$theta[["reporting_rate"]],
        shape = 4, size = 3, colour = "red") +
    scale_fill_viridis_c(trans = "log10", direction = -1,
        name = "Log-likelihood\nbelow best (+1)") +
    scale_y_log10() +
    labs(x = "R0", y = "Reporting rate")
