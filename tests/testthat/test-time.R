# Tests for the `time` parameter parsing inside validate_inputs().

sir_eq = function() {
    d(S) = -beta * S * I
    d(I) =  beta * S * I - gamma * I
}
sir_init = list(S = 999, I = 1)

test_that("single positive number becomes c(0, N, min(1, N))", {
    m = ode_model(sir_init, list(beta = 0.3, gamma = 0.1, time = 50), sir_eq)
    expect_equal(m$params$time, c(0, 50, 1))

    m = ode_model(sir_init, list(beta = 0.3, gamma = 0.1, time = 0.5), sir_eq)
    expect_equal(m$params$time, c(0, 0.5, 0.5))
})

test_that("two-element vector becomes c(start, stop, 1)", {
    m = ode_model(sir_init, list(beta = 0.3, gamma = 0.1, time = c(10, 50)), sir_eq)
    expect_equal(m$params$time, c(10, 50, 1))
})

test_that("two-element vector with duration < 1 clamps step to duration", {
    m = ode_model(sir_init, list(beta = 0.3, gamma = 0.1, time = c(0, 0.5)), sir_eq)
    expect_equal(m$params$time, c(0, 0.5, 0.5))
})

test_that("three-element vector clamps step to (stop - start) max", {
    m = ode_model(sir_init, list(beta = 0.3, gamma = 0.1, time = c(0, 50, 0.5)), sir_eq)
    expect_equal(m$params$time, c(0, 50, 0.5))

    m = ode_model(sir_init, list(beta = 0.3, gamma = 0.1, time = c(0, 50, 100)), sir_eq)
    expect_equal(m$params$time, c(0, 50, 50))
})

test_that("invalid time forms raise informative errors", {
    expect_error(
        ode_model(sir_init, list(beta = 0.3, gamma = 0.1, time = -5), sir_eq),
        "time"
    )
    expect_error(
        ode_model(sir_init, list(beta = 0.3, gamma = 0.1, time = c(50, 0)), sir_eq),
        "time"
    )
    expect_error(
        ode_model(sir_init, list(beta = 0.3, gamma = 0.1, time = c(0, 50, -1)), sir_eq),
        "time"
    )
    expect_error(
        ode_model(sir_init, list(beta = 0.3, gamma = 0.1, time = c(0, 1, 2, 3)), sir_eq),
        "time"
    )
})

test_that("missing time triggers warning and falls back to default", {
    expect_warning(
        m <- ode_model(sir_init, list(beta = 0.3, gamma = 0.1), sir_eq),
        "time"
    )
    expect_equal(m$params$time, c(0, 100, 1))
})

test_that("a parameter whose name starts with `time` is not mistaken for it", {
    # `$` partial-matches on lists, so params$time would pick up a parameter
    # such as time_of_intervention when no `time` parameter is supplied.
    expect_warning(
        m <- ode_model(sir_init,
            list(beta = 0.3, gamma = 0.1, time_of_intervention = 30), sir_eq),
        "no `time` parameter"
    )
    expect_equal(m$params[["time"]], c(0, 100, 1))
    expect_equal(m$params[["time_of_intervention"]], 30)

    decay = function() d(S) = -gamma * S
    m = ode_model(list(S = 100),
        list(gamma = 0.05, times = 7, time = c(0, 20, 2)), decay)
    expect_equal(m$params[["time"]], c(0, 20, 2))
    r = run_model(m)
    expect_equal(r$t[nrow(r)], 20)
})

test_that("run_model overrides do not partial-match `time` either", {
    decay = function() d(S) = -gamma * S
    m = ode_model(list(S = 100), list(gamma = 0.05, time = c(0, 20, 1)), decay)
    expect_warning(
        r <- run_model(m, params = list(time = NULL, time_of_intervention = 5)),
        "no `time` parameter"
    )
    expect_equal(r$t[nrow(r)], 100)
})

test_that("a parameter named `time_...` is visible inside equations", {
    eq = function() {
        d(S) = -beta * S * I * (t < time_switch)
        d(I) =  beta * S * I * (t < time_switch) - gamma * I
    }
    m = ode_model(sir_init,
        list(beta = 3e-4, gamma = 0.1, time_switch = 10, time = c(0, 40, 1)), eq)
    r = run_model(m)
    expect_equal(m$params[["time"]], c(0, 40, 1))
    expect_true(all(abs(diff(r$S[r$t >= 10])) < 1e-6))
})
