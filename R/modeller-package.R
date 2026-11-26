#' Interactive dynamical systems modelling
#'
#' Build, run, and interactively explore compartmental dynamical systems
#' models using deterministic (ODE), stochastic (SSA), and discrete-time
#' (difference equation) solvers.
#'
#' The typical workflow is:
#'
#' 1. Define a model with [ode_model()], [ssa_model()], or [difference_model()]
#' 2. Run it with [run_model()]
#' 3. Visualise results with [plot()][plot.model_result]
#' 4. Explore interactively with [show_model()]
#'
#' @section Model specification:
#' Equations are written as specially-formatted R functions that reference
#' compartment and parameter names directly. The package transforms these into
#' the form needed by the underlying solvers (`deSolve` for ODEs, `adaptivetau`
#' for SSA, simple iteration for difference equations).
#'
#' @keywords internal
#' @importFrom utils head modifyList
#' @importFrom stats optim plogis qlogis
"_PACKAGE"

## usethis namespace: start
## usethis namespace: end
NULL

# Symbols used in non-standard evaluation contexts (elixir pattern matching
# in expr_match/expr_replace and ggplot2 aesthetic mappings) that R CMD
# check otherwise flags as undefined globals.
utils::globalVariables(c(
    "?", "d", "d<-", "new", "new<-", "tx", "tx<-",
    "..A", "..B", "..C", "...A", ".params",
    ".data", "name", "value"
))

#' Run a model
#'
#' Runs a model with default or overridden parameters, initial conditions,
#' and time settings. Returns a data frame of class `model_result`.
#'
#' Any argument except `model` can be omitted to use the defaults stored in
#' the model object. Partial overrides are supported: e.g.
#' `params = list(R0 = 5)` overrides only `R0`, keeping all other parameters
#' at their defaults.
#'
#' @param model A model object created by [ode_model()], [ssa_model()], or
#'   [difference_model()].
#' @param init Named list of initial conditions to override defaults, or a
#'   function with no arguments returning such a list. As for the `init`
#'   argument of the model constructors, a function can use parameter names
#'   and `t` (the start time) as plain variables. Only the compartments given
#'   are overridden; each must be a compartment of the model, with the same
#'   length.
#' @param params Named list of parameters to override defaults. If the model's
#'   initial conditions were given as a function, it is re-evaluated with these
#'   parameters.
#' @param options Named list of solver options to override defaults.
#'
#'   For ODE models (default: `list(method = "lsode")`):
#'   - `method`: integration method passed to [deSolve::ode()]. Common
#'     choices include `"lsode"` (default, adaptive Adams/BDF), `"lsoda"`
#'     (adaptive with automatic stiffness switching), `"rk4"` (fixed-step
#'     Runge-Kutta), and `"euler"`.
#'
#'   For SSA models (default: `list(seed = NULL, method = "adaptive-tau",
#'   epsilon = 0.05)`):
#'   - `seed`: random number seed for reproducibility, or `NULL` (default)
#'     for non-deterministic results.
#'   - `method`: `"adaptive-tau"` (default, faster approximate) or `"exact"`
#'     (Gillespie's direct method).
#'   - `epsilon`: tau-leaping error control. Smaller is more accurate but
#'     slower. Default `0.05`. Ignored when `method = "exact"`.
#'
#'   For difference equation models: no solver options are available.
#' @param ... Ignored.
#'
#' @return A `model_result` data frame with a `t` column, one column per
#'   compartment, an incidence column `X` for each cumulative `total_X`
#'   compartment, and a column for each quantity passed to `record()`. The
#'   incidence at time `t` is the number of events during the whole time
#'   unit containing `t`, counting whole units from the start time; it is
#'   `NA` from the last whole unit onwards. Has
#'   attributes `dt` (time step; 0 for SSA) and `geom`
#'   (`"line"` for ODE, `"step"` for SSA and difference equation models).
#'
#' @examples
#' m = ode_model(
#'     init = list(S = 999, I = 1),
#'     params = list(beta = 0.3, gamma = 0.1, time = 50),
#'     equations = function() {
#'         d(S) = -beta * S * I
#'         d(I) =  beta * S * I - gamma * I
#'     }
#' )
#' result = run_model(m)
#' result = run_model(m, params = list(beta = 0.5))
#' result = run_model(m, options = list(method = "rk4"))
#'
#' @export
run_model = function(model, init = NULL, params = NULL,
    options = NULL, ...) UseMethod("run_model")

#' @export
print.modeller = function(x, ...)
{
    type = if (!is.null(x$type)) x$type else "Unknown"

    param_names = setdiff(names(x$params), "time")

    fmt_compartment = function(nm, val) {
        if (length(val) == 1) sprintf("%s(0) = %s", nm, format(val))
        else if (all(val == val[1])) sprintf("%s[%d](0) = %s", nm, length(val), format(val[1]))
        else sprintf("%s[%d](0) = c(%s, ...)", nm, length(val), format(val[1]))
    }
    fmt_param = function(nm, val) {
        if (length(val) == 1) sprintf("%s = %s", nm, format(val))
        else sprintf("%s[%d] = c(%s, ...)", nm, length(val), format(val[1]))
    }

    cat(type, "model\n")
    cat("  Compartments: ",
        paste(mapply(fmt_compartment, names(x$init), x$init), collapse = ", "),
        if (!is.null(x$init_fn)) " (from init function)",
        "\n", sep = "")
    cat("  Parameters:   ",
        paste(mapply(fmt_param, param_names, x$params[param_names]), collapse = ", "),
        "\n", sep = "")
    cat("  Time:         ", x$params[["time"]][1], " to ", x$params[["time"]][2],
        ", step ", x$params[["time"]][3], "\n", sep = "")
    invisible(x)
}

# Check that the equations body doesn't reference helpers from other model
# types. Called from each model constructor after that model's own helper
# rewrites have been applied; any remaining d()/new()/tx() calls indicate
# either the wrong helper for this model type or a malformed call.
check_helpers = function(eq, model_type)
{
    if (model_type != "ODE" && elixir::expr_detect(eq, { d(..A) })) {
        stop("`d()` is the syntax for ODE models. Use ",
            if (model_type == "SSA") "`tx()`" else "`new()`",
            " for ", model_type, " models.", call. = FALSE)
    }
    if (model_type != "difference" && elixir::expr_detect(eq, { new(..A) })) {
        stop("`new()` is the syntax for difference equation models. Use ",
            if (model_type == "SSA") "`tx()`" else "`d()`",
            " for ", model_type, " models.", call. = FALSE)
    }
    if (elixir::expr_detect(eq, { tx(..A) })) {
        if (model_type != "SSA") {
            stop("`tx()` is the syntax for SSA models. Use ",
                if (model_type == "ODE") "`d()`" else "`new()`",
                " for ", model_type, " models.", call. = FALSE)
        } else {
            stop("malformed `tx()` call. Expected `tx(A -> B) = rate`.",
                call. = FALSE)
        }
    }
}

# Validate inputs common to all model constructors. `init` is either a named
# list or a no-argument function returning one; a function is evaluated at the
# default parameters to fix the model's compartments. Returns a list with the
# evaluated `init`, the compiled init function (or NULL), and `params`.
validate_inputs = function(init, params, equations)
{
    params = validate_params(params, equations)
    init_fn = build_init_fn(init)
    if (!is.null(init_fn)) init = init_fn(params)
    check_init_list(init)

    reserved = c("t", "dt", "time")
    bad_init = names(init) %in% reserved | startsWith(names(init), ".")
    if (any(bad_init)) {
        stop("`init` names cannot be `t`, `dt`, `time`, or start with `.`: ",
            paste(names(init)[bad_init], collapse = ", "), call. = FALSE)
    }
    overlap = intersect(names(init), names(params))
    if (length(overlap) > 0) {
        stop("`init` and `params` cannot share names: ",
            paste(overlap, collapse = ", "), call. = FALSE)
    }

    list(init = init, init_fn = init_fn, params = params)
}

# Check that `x` is a named list of numeric initial values. If `schema` is
# given, also check that every name is a known compartment of the right length.
check_init_list = function(x, schema = NULL)
{
    if (!is.list(x) || is.null(names(x)) || any(names(x) == ""))
        stop("`init` must be a named list, or a function with no arguments ",
            "returning a named list", call. = FALSE)
    if (!all(vapply(x, is.numeric, logical(1))))
        stop("all elements of `init` must be numeric", call. = FALSE)
    if (!is.null(schema)) {
        unknown = setdiff(names(x), names(schema))
        if (length(unknown) > 0)
            stop("`init` refers to unknown compartment(s): ",
                paste(unknown, collapse = ", "), call. = FALSE)
        bad_len = names(x)[lengths(x) != schema[names(x)]]
        if (length(bad_len) > 0)
            stop("`init` has the wrong length for compartment(s): ",
                paste(bad_len, collapse = ", "), call. = FALSE)
    }
}

# Compile an init function into function(.params) that evaluates its body
# with the parameters and `t` (the start time) available as plain names.
# Returns NULL if `init` is not a function.
build_init_fn = function(init)
{
    if (!is.function(init)) return (NULL)
    if (length(formals(init)) > 0)
        stop("`init` must be a named list, or a function with no arguments ",
            "returning a named list", call. = FALSE)
    init_body = body(init)
    init_env = environment(init)
    function(.params) {
        env = list2env(c(list(t = .params[["time"]][1]), .params), parent = init_env)
        eval(init_body, env)
    }
}

# Resolve the initial state and parameters for a run. Parameter overrides are
# applied first so that init functions see them. The model's own initial state
# (evaluated from its init function, if it has one) is then overridden by
# `init`, which may be a list or an init function covering some compartments.
resolve_inputs = function(model, init, params)
{
    params = modifyList(model$params, params %||% list())
    params = validate_params(params, ".BYPASS")
    schema = vapply(model$init, length, integer(1))
    overlap = intersect(names(schema), names(params))
    if (length(overlap) > 0) {
        stop("`init` and `params` cannot share names: ",
            paste(overlap, collapse = ", "), call. = FALSE)
    }

    base = model$init
    if (!is.null(model$init_fn)) {
        base = model$init_fn(params)
        check_init_list(base, schema)
        missing = setdiff(names(schema), names(base))
        if (length(missing) > 0)
            stop("model's `init` function did not return compartment(s): ",
                paste(missing, collapse = ", "), call. = FALSE)
        base = base[names(schema)]
    }

    override = init %||% list()
    init_fn = build_init_fn(override)
    if (!is.null(init_fn)) override = init_fn(params)
    if (length(override) > 0) check_init_list(override, schema)

    list(init = modifyList(base, override), params = params)
}

# Validate the params list and normalise `params$time`.
validate_params = function(params, equations)
{
    if (!is.list(params) || is.null(names(params)) || any(names(params) == ""))
        stop("`params` must be a named list", call. = FALSE)
    if (!all(vapply(params, is.numeric, logical(1))))
        stop("all elements of `params` must be numeric", call. = FALSE)
    if (!identical(equations, ".BYPASS")) {
        if (!is.function(equations))
            stop("`equations` must be a function", call. = FALSE)
        if (length(formals(equations)) > 0)
            stop("`equations` must be a function with no arguments", call. = FALSE)
    }

    # Reserved names: `t` is the simulation time, `dt` is the difference
    # equation step, names starting with `.` are internal.
    bad_params = names(params) %in% c("t", "dt") | startsWith(names(params), ".")
    if (any(bad_params)) {
        stop("`params` names cannot be `t`, `dt`, or start with `.`: ",
            paste(names(params)[bad_params], collapse = ", "), call. = FALSE)
    }

    # Times
    if (length(params[["time"]]) == 0) {
        warning("no `time` parameter supplied; setting duration to 100.")
        params[["time"]] = c(0, 100, 1)
    } else if (length(params[["time"]]) == 1 && params[["time"]] > 0) {
        params[["time"]] = c(0, params[["time"]], min(params[["time"]], 1))
    } else if (length(params[["time"]]) == 2 && params[["time"]][2] > params[["time"]][1]) {
        params[["time"]] = c(params[["time"]], min(params[["time"]][2] - params[["time"]][1], 1))
    } else if (length(params[["time"]]) == 3 && params[["time"]][2] > params[["time"]][1] && params[["time"]][3] > 0) {
        params[["time"]] = c(params[["time"]][1], params[["time"]][2],
            min(params[["time"]][2] - params[["time"]][1], params[["time"]][3]))
    } else {
        stop("`params$time` must either be: duration; c(start_time, stop_time); or c(start_time, stop_time, time_step)", call. = FALSE)
    }

    return (params)
}

# Build the flat state-vector column names from a schema (named integer
# vector of compartment lengths). Scalars get the bare name; vectors get
# "name.1", "name.2", ... (R 1-indexed for consistency with R subscripting).
build_flat_names = function(schema)
{
    parts = character(0)
    for (i in seq_along(schema)) {
        nm = names(schema)[i]
        n = schema[[i]]
        if (n == 1L) {
            parts = c(parts, nm)
        } else {
            parts = c(parts, paste0(nm, ".", seq_len(n)))
        }
    }
    parts
}

# Pack a named list of vectors into a single named numeric vector, using
# the build_flat_names convention. The complement of unpack_state.
pack_state = function(state_list)
{
    schema = vapply(state_list, length, integer(1))
    flat = unlist(state_list, use.names = FALSE)
    names(flat) = build_flat_names(schema)
    flat
}

# Unpack a flat numeric vector into a named list of vectors using a schema.
# The complement of pack_state.
# Build a literal list expression that slices a flat state vector into a
# named list of compartments, with the slice indices baked in at model
# construction time. Used in equations bodies to avoid the per-call cost of
# unpack_state's schema loop.
build_unpack_expr = function(schema)
{
    ends = cumsum(schema)
    starts = c(1L, head(ends, -1L) + 1L)
    parts = sprintf("%s = .state[%d:%d]", names(schema), starts, ends)
    parse(text = sprintf("list(%s)", paste(parts, collapse = ", ")))[[1]]
}

unpack_state = function(flat, schema)
{
    out = vector("list", length(schema))
    names(out) = names(schema)
    idx = 1L
    for (i in seq_along(schema)) {
        n = schema[[i]]
        v = flat[idx:(idx + n - 1L)]
        names(v) = NULL
        out[[i]] = v
        idx = idx + n
    }
    out
}

# Prefix for cumulative counter compartments that get converted to incidence.
cumulative_prefix = "total_"

# Whether a model has any cumulative total_ compartments.
has_totals = function(init)
{
    any(is_total(names(init)))
}

# Times at which cumulative totals are read to compute incidence: whole time
# units from the start time t0 up to t1.
incidence_grid = function(t0, t1)
{
    seq(t0, t1, by = 1)
}

# Output times from `time` = c(start, stop, step), with any time that lies
# within rounding error of a whole time unit from the start set exactly to
# that whole unit, so that output times match incidence_grid() times.
output_times = function(time)
{
    tval = seq(time[1], time[2], time[3])
    whole = time[1] + round(tval - time[1])
    near = abs(tval - whole) < 1e-9
    tval[near] = whole[near]
    tval
}

# Add an incidence column (without the prefix) for each cumulative total_
# column; the total_ columns are kept. The incidence at time t is the number
# of events during the whole time unit containing t, i.e. during [g, g + 1)
# where g is the last incidence_grid() time at or before t. It is NA from the
# last grid time onwards, where no whole time unit follows.
#
# Grid times missing from the results are inserted as copies of the
# preceding row. This is exact for SSA and difference equation models, whose
# state is constant between events or steps; ODE results already contain
# every grid time.
compute_incidence = function(data)
{
    prefix = paste0("^", cumulative_prefix)
    total_cols = grep(prefix, names(data), value = TRUE)
    if (length(total_cols) == 0) return(data)

    orig_class = class(data)
    orig_dt = attr(data, "dt")
    orig_geom = attr(data, "geom")
    grid = incidence_grid(data$t[1], data$t[nrow(data)])

    missing = grid[!(grid %in% data$t)]
    if (length(missing) > 0) {
        extra = data[findInterval(missing, data$t), , drop = FALSE]
        extra$t = missing
        data = rbind(data, extra)
        data = data[order(data$t), , drop = FALSE]
        rownames(data) = NULL
    }

    grid_rows = findInterval(grid, data$t)
    unit = findInterval(data$t, grid)
    for (col in total_cols) {
        counts = c(diff(data[[col]][grid_rows]), NA)
        data[[sub(prefix, "", col)]] = counts[unit]
    }

    attr(data, "dt") = orig_dt
    attr(data, "geom") = orig_geom
    class(data) = orig_class
    data
}

# Which of `nms` are cumulative total_ columns. These are kept in results but
# not plotted unless requested.
is_total = function(nms)
{
    startsWith(nms, cumulative_prefix)
}

# Names of the incidence columns derived from the total_ columns in `nms`.
incidence_names = function(nms)
{
    substring(nms[is_total(nms)], nchar(cumulative_prefix) + 1)
}

# Drop rows of incidence series in long-format plot data `long` that are not
# at a whole time unit from t0, or are NA, so that each count is drawn once,
# at the start of its time unit.
unit_rows_only = function(long, nms, t0)
{
    inc = long$name %in% incidence_names(nms)
    whole = (long$t - t0) == round(long$t - t0)
    long[!inc | (whole & !is.na(long$value)), , drop = FALSE]
}

# Compute "record" statements for each row of the data.
compute_recordings = function(model, params, data)
{
    if (is.null(model$recorder)) return(data)

    schema = vapply(model$init, length, integer(1))
    flat_state_names = build_flat_names(schema)
    # Other columns (e.g. incidence) are passed via .params so they appear
    # alongside compartments inside the recorder body's `with(...)` env.
    other_cols = setdiff(names(data), c("t", flat_state_names))

    state_mat = as.matrix(data[, flat_state_names, drop = FALSE])
    other_data = lapply(other_cols, function(col) data[[col]])
    names(other_data) = other_cols
    t_vec = data[[1]]
    n = length(t_vec)

    recordings = vector(mode = "list", n)
    if (model$type == "ODE" || model$type == "difference") {
        for (r in seq_len(n)) {
            params_r = params
            for (col in other_cols) params_r[[col]] = other_data[[col]][r]
            recordings[[r]] = model$recorder(t_vec[r], state_mat[r, ], params_r)
        }
    } else if (model$type == "SSA") {
        # SSA equations body converts t from relative to absolute by adding
        # params$time[1]. Recorder shares that body, so we pass relative t
        # here (data t is already absolute) to avoid double-counting.
        start_time = params[["time"]][1]
        for (r in seq_len(n)) {
            params_r = params
            for (col in other_cols) params_r[[col]] = other_data[[col]][r]
            recordings[[r]] = model$recorder(state_mat[r, ], params_r, t_vec[r] - start_time)
        }
    } else {
        stop("Unknown model type.")
    }
    recordings = as.data.frame(data.table::rbindlist(recordings, fill = TRUE))
    result = cbind(data, recordings)
    attr(result, "dt") = attr(data, "dt")
    attr(result, "geom") = attr(data, "geom")
    result
}

# Give every unnamed argument of a record() call a name from the deparsed argument.
name_record_args = function(expr)
{
    elixir::expr_apply(expr, function(x) {
        if (is.call(x) && is.symbol(x[[1]]) &&
            identical(x[[1]], quote(record)) && length(x) > 1L) {
            args = as.list(x)[-1L]
            nms = names(args)
            if (is.null(nms)) nms = rep("", length(args))
            for (i in seq_along(args)) {
                if (is.na(nms[i]) || nms[i] == "") {
                    nms[i] = paste(deparse(args[[i]]), collapse = " ")
                }
            }
            x = as.call(c(list(quote(record)), args))
            names(x) = c("", nms)
        }
        x
    }, into = TRUE)
}

# Build recorder function from equations function.
# The first statement of body(equations) is the no-op `record` assignment,
# which is swapped for one that captures values into a local `.rlist`. The
# return statement is then rewritten to return that list.
build_recorder = function(equations)
{
    recorder = NULL
    if (elixir::expr_detect(body(equations), { record(...A) })) {
        recorder = equations
        rec = body(recorder)
        rec[[2]] = rlang::expr({
            .rlist = list()
            record = function(...) .rlist <<- c(.rlist, list(...))
        })
        rec = elixir::expr_replace(rec, { return(..B) }, { return (.rlist) })
        body(recorder) = rec
    }
    return (recorder)
}

# Helper to detect and issue a warning about some problem with the model
# results.
detect_problem = function(result, predicate, description, fix)
{
    # apply() with margin = 2 was the bottleneck for large outputs (it
    # builds a transposed copy via aperm). Coerce once to a matrix and let
    # the predicate work on the whole numeric vector.
    mat = as.matrix(result[, -1, drop = FALSE])
    flagged = predicate(mat)
    if (any(flagged, na.rm = TRUE)) {
        first_row = which(flagged, arr.ind = TRUE)[1, 1]
        warning(description, " detected at time t = ",
            result[first_row, 1], ". ", fix, call. = FALSE)
    }
}

standard_checks = function(result)
{
    detect_problem(result, \(x) x < 0, "Negative compartment",
        "This may be because parameters or initial conditions are negative, step size is too large, or the model logic is incorrect.")
    # Incidence columns are NA by design from the last whole time unit onwards
    checked = result[, !(names(result) %in% incidence_names(names(result))), drop = FALSE]
    detect_problem(checked, \(x) !is.finite(x), "Non-finite number",
        paste("This may be because the model is generating NAs or conducting undefined mathematical operations (such as log(-1) or division by zero).",
            "Some ODE-solving methods may generate undefined numbers."))
}
