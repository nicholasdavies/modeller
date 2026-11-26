# Tests for total_ → incidence conversion via compute_incidence().

sir_init = list(S = 999, I = 1, R = 0, total_infection = 0)
sir_params = list(beta = 0.3, gamma = 0.1, time = c(0, 50, 1))
sir_eq = function() {
    lambda = beta * I / 1000
    d(S) = -lambda * S
    d(I) =  lambda * S - gamma * I
    d(R) =  gamma * I
    d(total_infection) = lambda * S
}
diff_eq = function() {
    lambda = beta * I / 1000
    new(S) = S - lambda * S * dt
    new(I) = I + (lambda * S - gamma * I) * dt
    new(R) = R + gamma * I * dt
    new(total_infection) = total_infection + lambda * S * dt
}
ssa_eq = function() {
    tx(S -> I + total_infection) = beta * I / 1000 * S
    tx(I -> R) = gamma * I
}

# Rows of `r` at whole time units from the start
unit_rows = function(r) r[(r$t - r$t[1]) == round(r$t - r$t[1]), ]

test_that("results contain both total_X and its incidence column X", {
    r = run_model(ode_model(sir_init, sir_params, sir_eq))
    expect_named(r, c("t", "S", "I", "R", "total_infection", "infection"))
})

test_that("incidence at t counts events during [t, t + 1), NA at the end", {
    r = run_model(ode_model(sir_init, sir_params, sir_eq))
    expect_equal(r$infection, c(diff(r$total_infection), NA))
})

test_that("ODE results include every whole time unit when there are totals", {
    p = modifyList(sir_params, list(time = c(0, 50, 7)))
    r = run_model(ode_model(sir_init, p, sir_eq))
    expect_true(all(0:50 %in% r$t))
    expect_true(all(seq(0, 50, 7) %in% r$t))

    no_totals = sir_init[c("S", "I", "R")]
    no_totals_eq = function() {
        lambda = beta * I / 1000
        d(S) = -lambda * S
        d(I) =  lambda * S - gamma * I
        d(R) =  gamma * I
    }
    r = run_model(ode_model(no_totals, p, no_totals_eq))
    expect_equal(r$t, c(seq(0, 49, 7), 50))
})

test_that("ODE incidence does not depend on the time step", {
    r1 = run_model(ode_model(sir_init, sir_params, sir_eq))
    p = modifyList(sir_params, list(time = c(0, 50, 0.1)))
    r2 = run_model(ode_model(sir_init, p, sir_eq))
    u2 = unit_rows(r2)
    expect_equal(u2$t, r1$t)
    expect_equal(u2$infection, r1$infection, tolerance = 1e-4)
})

test_that("rows within a time unit hold the count for that unit", {
    p = modifyList(sir_params, list(time = c(0, 50, 0.1)))
    r = run_model(ode_model(sir_init, p, sir_eq))
    u = unit_rows(r)
    expect_equal(r$infection, u$infection[findInterval(r$t, u$t)])
})

test_that("output times are snapped to whole time units", {
    p = modifyList(sir_params, list(time = c(0, 100, 0.7)))
    r = run_model(difference_model(sir_init, p, diff_eq))
    expect_true(49 %in% r$t)
    expect_false(any(abs(r$t - round(r$t)) > 0 & abs(r$t - round(r$t)) < 1e-9))
})

test_that("difference model incidence counts the steps in each time unit", {
    p = modifyList(sir_params, list(time = c(0, 50, 0.5)))
    r = run_model(difference_model(sir_init, p, diff_eq))
    u = unit_rows(r)
    expect_equal(u$infection, c(diff(u$total_infection), NA))

    # With steps longer than a time unit, rows are inserted at whole units
    p = modifyList(sir_params, list(time = c(0, 49, 7)))
    r = run_model(difference_model(sir_init, p, diff_eq))
    expect_true(all(0:49 %in% r$t))
    u = unit_rows(r)
    expect_equal(sum(u$infection, na.rm = TRUE), r$total_infection[nrow(r)])
    expect_equal(sum(u$infection > 0, na.rm = TRUE), 7)
})

test_that("SSA incidence sums to the total and leaps stop at whole units", {
    init = list(S = 9990, I = 10, R = 0, total_infection = 0)
    p = list(beta = 0.5, gamma = 0.25, time = c(0, 100))
    eq = function() {
        tx(S -> I + total_infection) = beta * I / 10000 * S
        tx(I -> R) = gamma * I
    }
    r = run_model(ssa_model(init, p, eq), options = list(seed = 1))
    expect_true(all(0:100 %in% r$t))
    u = unit_rows(r)
    expect_equal(sum(u$infection, na.rm = TRUE), r$total_infection[nrow(r)])

    # A step from one time unit into the next is a single event, not a leap
    crosses = floor(r$t[-1]) > floor(r$t[-nrow(r)]) & r$t[-1] != floor(r$t[-1])
    expect_true(all(diff(r$total_infection)[crosses] <= 1))
})

test_that("difference and SSA results also keep total_X columns", {
    r = run_model(difference_model(sir_init, sir_params, diff_eq))
    expect_true(all(c("total_infection", "infection") %in% names(r)))

    r = run_model(ssa_model(sir_init, sir_params, ssa_eq),
        options = list(seed = 1))
    expect_true(all(c("total_infection", "infection") %in% names(r)))
    expect_true(all(diff(r$total_infection) >= 0))
    expect_equal(r$total_infection[nrow(r)], r$I[nrow(r)] + r$R[nrow(r)] - 1)
})

test_that("the NA at the end of incidence columns raises no warning", {
    expect_no_warning(run_model(ode_model(sir_init, sir_params, sir_eq)))
})

test_that("plot omits total_X columns unless requested in series", {
    r = run_model(ode_model(sir_init, sir_params, sir_eq))
    plotted = function(p) p$layers[[2]]$data$name

    p = plot(r)
    expect_setequal(unique(as.character(plotted(p))), c("S", "I", "R", "infection"))
    expect_equal(levels(plotted(p)), c("S", "I", "R", "infection"))

    p = plot(r, series = c("I", "total_infection"))
    expect_setequal(unique(as.character(plotted(p))), c("I", "total_infection"))
    # Requested totals go last, so other series keep their colours
    expect_equal(levels(plotted(p)), c("S", "I", "R", "infection", "total_infection"))

    p = plot(r, series = "S", vline = 10)
    expect_s3_class(p, "ggplot")
})

test_that("plot draws incidence only at whole time units", {
    p = modifyList(sir_params, list(time = c(0, 50, 0.1)))
    r = run_model(ode_model(sir_init, p, sir_eq))
    d = plot(r, series = c("I", "infection"))$layers[[2]]$data
    expect_equal(d$t[d$name == "infection"], 0:49)
    expect_equal(sum(d$name == "I"), nrow(r))
})

test_that("incidence column is non-negative", {
    r = run_model(ode_model(sir_init, sir_params, sir_eq))
    expect_true(all(r$infection >= -1e-6, na.rm = TRUE))
})
