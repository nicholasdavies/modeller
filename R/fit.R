# Helper to transform theta from its natural bounded scale (each element
# between corresponding entries in (lower, upper) to an unbounded scale for
# fitting.
to_unbounded = function(theta, lower, upper)
{
    for (i in seq_along(theta)) {
        if (lower[[i]] != -Inf && upper[[i]] != Inf) {
            # Two bounds
            theta[[i]] = qlogis((theta[[i]] - lower[[i]]) / (upper[[i]] - lower[[i]]))
        } else if (lower[[i]] == -Inf && upper[[i]] != Inf) {
            # Upper bound only
            theta[[i]] = log(upper[[i]] - theta[[i]])
        } else if (lower[[i]] != -Inf && upper[[i]] == Inf) {
            # Lower bound only
            theta[[i]] = log(theta[[i]] - lower[[i]])
        }
    }
    return (theta)
}

# Helper to reverse the to_unbounded transformation.
to_bounded = function(theta, lower, upper)
{
    for (i in seq_along(theta)) {
        if (lower[[i]] != -Inf && upper[[i]] != Inf) {
            # Two bounds
            theta[[i]] = lower[[i]] + (upper[[i]] - lower[[i]]) * plogis(theta[[i]])
        } else if (lower[[i]] == -Inf && upper[[i]] != Inf) {
            # Upper bound only
            theta[[i]] = upper[[i]] - exp(theta[[i]])
        } else if (lower[[i]] != -Inf && upper[[i]] == Inf) {
            # Lower bound only
            theta[[i]] = exp(theta[[i]]) + lower[[i]]
        }
    }
    return (theta)
}

# Which names in `nms` refer to parameters of `model`: either a whole
# parameter (`beta`) or one element of a vector-valued parameter (`beta.2`,
# using the same element naming as vector compartments in results).
is_model_param = function(nms, model)
{
    vapply(nms, function(n) !is.null(param_target(n, model$params)), logical(1))
}

# Where the value named `n` goes in `params`: a list with the parameter name
# and the element index (NULL for a whole parameter), or NULL if `n` is not a
# parameter. Exact names take precedence over element names.
param_target = function(n, params)
{
    if (n %in% names(params)) return (list(name = n, index = NULL))
    m = regmatches(n, regexec("^(.+)\\.([0-9]+)$", n))[[1]]
    if (length(m) == 3 && m[2] %in% names(params)) {
        index = as.integer(m[3])
        if (index >= 1 && index <= length(params[[m[2]]])) {
            return (list(name = m[2], index = index))
        }
    }
    NULL
}

# Parameter overrides for run_model() from the named values `values`, all of
# which must be parameters of `model`.
param_overrides = function(model, values)
{
    params = list()
    for (n in names(values)) {
        target = param_target(n, model$params)
        if (is.null(target$index)) {
            if (length(model$params[[target$name]]) > 1) {
                stop("`", target$name, "` has ", length(model$params[[target$name]]),
                    " elements; fit them individually as `", target$name, ".1`, `",
                    target$name, ".2`, and so on.", call. = FALSE)
            }
            params[[target$name]] = values[[n]]
        } else {
            if (is.null(params[[target$name]])) {
                params[[target$name]] = model$params[[target$name]]
            }
            params[[target$name]][target$index] = values[[n]]
        }
    }
    params
}

# Run `model` with parameter values `values` (see param_overrides()), for long
# enough that every time in `data$t` has a model value, including incidence
# over the whole time unit starting at the last time in `data$t`.
run_for_data = function(model, values, data)
{
    params = param_overrides(model, values)
    time = validate_params(modifyList(model$params, params), ".BYPASS")[["time"]]
    if (min(data$t) < time[1]) {
        stop("`data$t` starts at ", min(data$t), ", before the model's start time of ",
            time[1], ".", call. = FALSE)
    }
    time[2] = max(time[2], max(data$t) + 1)
    params[["time"]] = time
    run_model(model, params = params)
}

#' Model predictions in the shape of a data frame
#'
#' Runs a model and returns its values at the times and for the columns of a
#' data frame of observations. This is the `predicted` data frame that
#' [fit_model()] passes to the objective function.
#'
#' @param model A model object created by [ode_model()],
#'   [difference_model()] or [ssa_model()].
#' @param values Named numeric vector of parameter values that override the
#'   model's parameters. Elements of a vector-valued parameter are named as
#'   in model results: `beta.2` is the second element of `beta`.
#' @param data A data frame with a `t` column and one or more columns named
#'   after model outputs: compartments, incidence columns, or quantities
#'   passed to `record()`. The model is run until at least `max(data$t) + 1`,
#'   so that incidence is available for every time in `data$t`.
#'
#' @return A data frame with the same columns and number of rows as `data`
#'   and the same `t` column, in which every other column holds the model's
#'   value at that time.
#'
#' @keywords internal
predict_model = function(model, values, data)
{
    predict_from_results(run_for_data(model, values, data), data)
}

# Values of `results` at the times and for the columns of `data`.
predict_from_results = function(results, data)
{
    series = setdiff(names(data), "t")
    unknown = setdiff(series, names(results))
    if (length(unknown) > 0) {
        stop("`data` column(s) ", paste0("`", unknown, "`", collapse = ", "),
            " do not match any model output. Model outputs are: ",
            paste(setdiff(names(results), "t"), collapse = ", "), ".", call. = FALSE)
    }
    rows = match(data$t, results$t)
    if (anyNA(rows)) {
        stop("The model has no output at time(s) ",
            paste(head(data$t[is.na(rows)], 5), collapse = ", "),
            " in `data$t`. Data times should be whole time units from the model's start time.",
            call. = FALSE)
    }
    predicted = data
    for (col in series) {
        predicted[[col]] = results[[col]][rows]
    }
    predicted
}

#' Fit a model to data
#'
#' Fits model parameters by maximising the value returned by `objective`,
#' usually a log-likelihood, using Nelder-Mead optimisation via [optim()].
#' Parameters are internally transformed to an unbounded scale so that the
#' bounds are respected without requiring a bounded optimiser.
#'
#' For each candidate set of parameter values, `fit_model()` runs the model
#' for long enough to cover every time in `data$t` and passes `objective`
#' the model's values in the same shape as `data`.
#'
#' @param model A model object created by [ode_model()],
#'   [difference_model()] or [ssa_model()].
#' @param objective A function with signature
#'   `function(data, predicted, theta)` that returns a single number to be
#'   maximised, usually a log-likelihood. `data` is the data frame passed to
#'   `fit_model()`; `predicted` has the same columns, number of rows and `t`
#'   column, with each other column holding the model's value at that time;
#'   `theta` is the named vector of current parameter values.
#' @param data A data frame with a `t` column and one or more columns named
#'   after model outputs: compartments, incidence columns, or quantities
#'   passed to `record()`.
#' @param theta Named numeric vector of initial parameter values. Names that
#'   match a model parameter set that parameter; elements of a vector-valued
#'   parameter are named as in model results (`beta.2` is the second element
#'   of `beta`). Other names are parameters of the objective only, such as
#'   the size parameter of a negative binomial likelihood. Values must lie
#'   strictly between `lower` and `upper`.
#' @param lower Named numeric vector of lower bounds, with the same names as
#'   `theta`. Use `-Inf` for unbounded below.
#' @param upper Named numeric vector of upper bounds, with the same names as
#'   `theta`. Use `Inf` for unbounded above.
#' @param maxit Maximum number of iterations (default 500).
#'
#' @return A list with components:
#'   \describe{
#'     \item{theta}{Named vector of fitted parameter values.}
#'     \item{value}{Maximised value of `objective`.}
#'     \item{iterations}{Number of function evaluations.}
#'     \item{convergence}{Character string describing convergence status.}
#'     \item{results}{Model results at the fitted parameter values, covering
#'       every time in `data$t`; for example, use
#'       `plot(fit$results, overlay = data)` to compare the fit with the
#'       data.}
#'   }
#'
#' @export
fit_model = function(model, objective, data, theta, lower, upper, maxit = 500)
{
    # Check arguments
    if (!is.function(objective) || !identical(names(formals(objective)), c("data", "predicted", "theta"))) {
        stop("`objective` must be a function with parameters `data, predicted, theta`.", call. = FALSE)
    }
    if (!is.data.frame(data) || !("t" %in% names(data)) || ncol(data) < 2) {
        stop("`data` must be a data frame with a `t` column and at least one other column.", call. = FALSE)
    }
    if (!is.numeric(theta) || length(theta) == 0) {
        stop("`theta` must be a numeric vector of length one or greater.", call. = FALSE)
    }
    if (is.null(names(theta)) || any(names(theta) == "") || anyDuplicated(names(theta))) {
        stop("Every element of `theta` must have a unique name, e.g. `theta = c(R0 = 2, rho = 0.5)`.", call. = FALSE)
    }
    if (!is.numeric(lower) || !is.numeric(upper) ||
            !setequal(names(lower), names(theta)) || !setequal(names(upper), names(theta)) ||
            length(lower) != length(theta) || length(upper) != length(theta)) {
        stop("`lower` and `upper` must be numeric vectors with the same names as `theta`.", call. = FALSE)
    }
    lower = lower[names(theta)]
    upper = upper[names(theta)]
    if (any(lower >= upper)) {
        stop("All values of `lower` must be lower than the corresponding value of `upper`.", call. = FALSE)
    }

    # Put initial guess for theta on the unbounded scale.
    theta_unbounded = to_unbounded(theta, lower, upper)
    if (any(!is.finite(theta_unbounded))) {
        stop("Initial values in `theta` cannot lie on or outside the bounds.", call. = FALSE)
    }

    # Parameters not belonging to the model are passed to the objective only.
    in_model = is_model_param(names(theta), model)
    if (any(!in_model)) {
        message("Fitting ", paste0("`", names(theta)[!in_model], "`", collapse = ", "),
            " in the objective only (not model parameters).")
    }

    # Value to maximise, as a function of theta on the unbounded scale.
    fn = function(theta_u)
    {
        theta_b = to_bounded(theta_u, lower, upper)
        predicted = predict_model(model, theta_b[in_model], data)
        value = objective(data, predicted, theta_b)
        if (!is.numeric(value) || length(value) != 1) {
            stop("`objective` must return a single number.", call. = FALSE)
        }
        value
    }

    fit = optim(theta_unbounded, fn = fn,
        control = list(warn.1d.NelderMead = FALSE, maxit = maxit, fnscale = -1))

    # Process convergence results and any message.
    conv = "Converged."
    if (fit$convergence == 1) {
        conv = "Reached maximum number of iterations."
    } else if (fit$convergence == 10) {
        conv = "Nelder-Mead simplex degenerated."
    }
    if (!is.null(fit$message)) {
        conv = paste(conv, "Message:", fit$message)
    }

    theta_fit = to_bounded(fit$par, lower, upper)
    return (list(theta = theta_fit, value = fit$value,
        iterations = fit$counts[["function"]], convergence = conv,
        results = run_for_data(model, theta_fit[in_model], data)))
}
