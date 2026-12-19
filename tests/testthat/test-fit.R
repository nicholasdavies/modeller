# Tests for fit_model() and predict_model().

sir_init = list(S = 999, I = 1, R = 0, total_infection = 0)
sir_params = list(beta = 0.3, gamma = 0.1, reporting = 0.5, time = 30)
sir_eq = function() {
    d(S) = -beta * S * I / 1000
    d(I) =  beta * S * I / 1000 - gamma * I
    d(R) =  gamma * I
    d(total_infection) = beta * S * I / 1000 * reporting
}
sse = function(data, predicted, theta) {
    -sum((predicted$infection - data$infection)^2)
}

test_that("fit_model recovers a known parameter", {
    m = ode_model(sir_init, sir_params, sir_eq)
    truth = run_model(m)
    data = data.frame(t = 0:29, infection = truth$infection[1:30])

    fit = fit_model(m, sse, data = data,
        theta = c(beta = 0.5), lower = c(beta = 0.01), upper = c(beta = 1.0), maxit = 200)
    expect_equal(fit$theta[["beta"]], 0.3, tolerance = 0.05)
    expect_named(fit$theta, "beta")
})

test_that("fit_model uses the supplied theta as the starting point", {
    m = ode_model(sir_init, sir_params, sir_eq)
    truth = run_model(m)
    data = data.frame(t = 0:29, infection = truth$infection[1:30])

    # Start exactly at the truth: a properly-coded fit should stay there.
    fit = fit_model(m, sse, data = data,
        theta = c(beta = 0.3), lower = c(beta = 0.01), upper = c(beta = 1.0), maxit = 5)
    expect_equal(fit$theta[["beta"]], 0.3, tolerance = 1e-3)
})

test_that("the model is run past the last data time", {
    m = ode_model(sir_init, sir_params, sir_eq)
    # Data up to the model's end time, t = 30: incidence on day 30 needs t = 31
    data = data.frame(t = 0:30, infection = 0)
    predicted = predict_model(m, c(beta = 0.3), data)
    expect_equal(dim(predicted), dim(data))
    expect_equal(predicted$t, data$t)
    expect_false(anyNA(predicted$infection))

    fit = fit_model(m, sse, data = data,
        theta = c(beta = 0.3), lower = c(beta = 0.01), upper = c(beta = 1.0), maxit = 5)
    expect_true(max(fit$results$t) >= 31)
})

test_that("predicted matches data for several series and irregular times", {
    m = ode_model(sir_init, sir_params, sir_eq)
    r = run_model(m)
    data = data.frame(t = c(3, 10, 20), I = 0, infection = 0)
    predicted = predict_model(m, c(beta = 0.3), data)
    expect_equal(names(predicted), names(data))
    expect_equal(predicted$I, r$I[match(c(3, 10, 20), r$t)])
    expect_equal(predicted$infection, r$infection[match(c(3, 10, 20), r$t)])
})

test_that("objective-only parameters reach the objective but not the model", {
    m = ode_model(sir_init, sir_params, sir_eq)
    truth = run_model(m)
    data = data.frame(t = 0:29, infection = truth$infection[1:30])
    seen = NULL
    objective = function(data, predicted, theta) {
        seen <<- names(theta)
        -sum((predicted$infection - data$infection)^2) - (theta[["k"]] - 2)^2
    }
    expect_message(
        fit <- fit_model(m, objective, data = data,
            theta = c(beta = 0.5, k = 1), lower = c(beta = 0.01, k = 0),
            upper = c(beta = 1, k = 10), maxit = 500),
        "`k` in the objective only")
    expect_equal(seen, c("beta", "k"))
    expect_equal(fit$theta[["k"]], 2, tolerance = 0.01)
})

test_that("elements of vector-valued parameters can be fitted by name", {
    vec_init = list(S = c(495, 495), I = c(5, 5), total_infection = c(0, 0))
    vec_params = list(beta = c(0.2, 0.4), gamma = 0.1, time = 30)
    vec_eq = function() {
        d(S) = -beta * S * sum(I) / 1000
        d(I) =  beta * S * sum(I) / 1000 - gamma * I
        d(total_infection) = beta * S * sum(I) / 1000
    }
    m = ode_model(vec_init, vec_params, vec_eq)
    truth = run_model(m)
    data = data.frame(t = 0:29, infection.2 = truth$infection.2[1:30])
    objective = function(data, predicted, theta) {
        -sum((predicted$infection.2 - data$infection.2)^2)
    }
    fit = fit_model(m, objective, data = data,
        theta = c(beta.2 = 0.2), lower = c(beta.2 = 0), upper = c(beta.2 = 1), maxit = 200)
    expect_equal(fit$theta[["beta.2"]], 0.4, tolerance = 0.01)

    expect_error(
        fit_model(m, objective, data = data,
            theta = c(beta = 0.2), lower = c(beta = 0), upper = c(beta = 1)),
        "beta.1")
})

test_that("fit_model rejects an ill-formed objective", {
    m = ode_model(sir_init, sir_params, sir_eq)
    data = data.frame(t = 0:5, infection = 0)
    bad_obj = function(x, y) sum(x)
    expect_error(
        fit_model(m, bad_obj, data = data,
            theta = c(beta = 0.5), lower = c(beta = 0), upper = c(beta = 1)),
        "objective")

    vector_obj = function(data, predicted, theta) predicted$infection
    expect_error(
        fit_model(m, vector_obj, data = data,
            theta = c(beta = 0.5), lower = c(beta = 0), upper = c(beta = 1)),
        "single number")
})

test_that("fit_model rejects unnamed or mismatched theta and bounds", {
    m = ode_model(sir_init, sir_params, sir_eq)
    data = data.frame(t = 0:5, infection = 0)
    obj = function(data, predicted, theta) 0

    expect_error(
        fit_model(m, obj, data = data, theta = 0.5, lower = 0, upper = 1),
        "name")
    expect_error(
        fit_model(m, obj, data = data,
            theta = c(beta = 0.5), lower = c(gamma = 0), upper = c(beta = 1)),
        "same names")
    expect_error(
        fit_model(m, obj, data = data,
            theta = c(beta = 0.5), lower = c(beta = 1), upper = c(beta = 0)),
        "lower")
})

test_that("data columns must match model outputs", {
    m = ode_model(sir_init, sir_params, sir_eq)
    data = data.frame(t = 0:5, cases = 0)
    obj = function(data, predicted, theta) 0
    expect_error(
        fit_model(m, obj, data = data,
            theta = c(beta = 0.5), lower = c(beta = 0), upper = c(beta = 1)),
        "`cases`.*Model outputs are")
})
