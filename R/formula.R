#' Specify an impulse-response term
#'
#' `irf()` is used inside a [cdrgam()] formula. Its predictor arguments name
#' numeric columns in the impulse stream, or the sole predictor is literal `1`
#' for the
#' deconvolutional intercept. Ordinary formula terms retain their usual
#' `mgcv` meaning and are evaluated against the response stream. Use `irf()`
#' only as a top-level additive term.
#'
#' By default each predictor enters linearly as a convolution weight. Numeric
#' `k_p` entries add smooth predictor marginals, and `k_t` adds a
#' response-time marginal. Smooth non-lag marginals are centered, so a tensor
#' term represents the interaction beyond its lower-order terms, and the
#' formula must include those terms: the same IRF with `k_t=NULL` for a
#' response-time marginal, and the IRF without a smooth predictor, such as
#' `irf(1)`, for that predictor. Preparation warns when one is missing. Linear
#' predictors are centered at their training means by default; see `center`
#' and the `center_predictors` argument of [cdrgam()].
#'
#' Before constraints, a tensor term's coefficient count is the product of its
#' axis dimensions. Each added axis therefore multiplies preparation, fitting,
#' and inference costs.
#'
#' With `group`, the term is expanded into factor-specific deviations, and
#' `group_penalty` selects their shared penalty decomposition.
#'
#' Unless removed with `- irf(1)`, the formula compiler inserts an implicit
#' `irf(1)`. An implicit rate term whose design is zero after the required
#' centering constraint is removed with a warning. The same condition is an
#' error when `irf(1)` was requested explicitly.
#'
#' Requested axis basis dimensions are upper bounds. When the linked data
#' contain fewer distinct values, preparation reduces the dimension, subject
#' to the marginal basis minimum, and records the change in the prepared
#' design.
#'
#' @param predictor Unquoted numeric impulse-stream column, or literal `1`
#'   for the deconvolutional intercept.
#' @param ... Additional unquoted numeric impulse-stream predictors. Multiple
#'   predictors define one interaction IRF.
#' @param window Inclusive lag window as `c(minimum, maximum)`, where lag is
#'   response time minus impulse time. Negative lags include impulses after the
#'   response time. `NULL` inherits the model-level `window`; without either,
#'   the default is `c(0, Inf)`. The minimum must be finite; the maximum may be
#'   infinite.
#' @param max_events Optional maximum number of impulses in each response's
#'   history. When more impulses of a series fall in `window`, only the
#'   `max_events` with the latest impulse times are linked, so with a minimum
#'   lag of 0 the count includes an impulse at the response time. `NULL`, the
#'   default, inherits the model-level `max_events`; without either, every
#'   impulse in the window is linked.
#' @param knots_l Optional strictly increasing lag-basis construction points in
#'   the original lag units. Supply exactly `k_l` values spanning the linked
#'   training lags. This control is unavailable for `bs_l="ps"`, whose knot
#'   contract differs from the other supported numeric marginals.
#' @param k_l Lag-basis dimension. This axis is always smooth and cannot be
#'   `NULL`.
#' @param k_t Optional response-time basis dimension. `NULL` makes the IRF
#'   stationary; a number models nonstationarity against `response_time`.
#' @param k_p Predictor-axis dimensions. Supply one value to recycle it or one
#'   entry per predictor. `NULL` means that predictor enters linearly, while a
#'   number gives a smooth marginal. Use a list, such as `list(NULL, 4)`, when
#'   mixing linear and smooth predictors because base R reduces `c(NULL, 4)`
#'   to `4`.
#' @param bs_l,bs_t Lag and response-time marginal basis names accepted by
#'   `mgcv`.
#' @param bs_p Predictor marginal basis names. Supply one value to recycle it
#'   or one entry per predictor.
#' @param k,bs,nonlinear,varying Compatibility controls for the original
#'   single-predictor API. They cannot be mixed with explicitly supplied
#'   axis-specific controls.
#' @param by Optional unquoted response-aligned numeric covariate multiplying
#'   the complete IRF contribution.
#' @param group Optional unquoted response-stream factor defining grouped IRF
#'   deviations. Add a corresponding ungrouped `irf()` term for a
#'   population-plus-group-specific model.
#' @param center Centering of linear predictors. `NULL` inherits the
#'   model-level `center_predictors` setting. `TRUE` or `FALSE` centers all or
#'   none of this term's linear predictors. For interactions, a logical vector
#'   with one entry per predictor, such as `c(FALSE, TRUE)`, or a character
#'   vector of predictor names selects the predictors to center. A centered
#'   predictor enters as its value minus its mean over the training history
#'   links, so the term is zero for an event at that mean. Predictors with a
#'   single linked value are not centered. Smooth predictor axes are always
#'   centered by their own constraint and are unaffected. `irf(1)` has no
#'   predictors to center.
#' @param group_penalty Penalty construction for a grouped IRF. `"re"` keeps
#'   the parsimonious tensor marginal penalties plus one full-rank group
#'   shrinkage penalty. `"t2"` uses the grouped-null-space construction from
#'   `mgcv::t2(full=FALSE)`. `"fs"` separates every null-space component as in
#'   `mgcv::t2(full=TRUE)` and a univariate `bs="fs"` factor smooth. `"t2"`
#'   and `"fs"` introduce progressively more smoothing parameters as the
#'   number of smooth IRF axes increases.
#' @return An internal `cdrgam_irf_spec` when evaluated by the formula compiler.
#'   Before constraints, a tensor term's coefficient count is the product of
#'   its axis dimensions.
#' @export
irf <- function(
        predictor,
        ...,
        window=NULL,
        max_events=NULL,
        knots_l=NULL,
        k_l=10,
        k_t=NULL,
        k_p=NULL,
        bs_l='cr',
        bs_t='cr',
        bs_p='cr',
        by=NULL,
        group=NULL,
        group_penalty=c('re', 't2', 'fs'),
        center=NULL,
        k=NULL,
        bs=NULL,
        nonlinear=NULL,
        varying=NULL
) {
    predictor_exprs <- as.list(substitute(list(predictor, ...)))[-1L]
    varying_expr <- substitute(varying)
    by_expr <- substitute(by)
    group_expr <- substitute(group)
    group_penalty <- match.arg(group_penalty)
    symbol_name <- function(expr, argument, allow_null=TRUE) {
        if (allow_null && identical(expr, quote(NULL))) {
            return(NULL)
        }
        if (!is.symbol(expr)) {
            stop(argument, ' must be an unquoted column name')
        }
        as.character(expr)
    }
    validate_window <- function(value) {
        if (is.null(value)) return(NULL)
        if (length(value) != 2L || !is.numeric(value) ||
                !is.finite(value[[1L]]) || is.na(value[[2L]]) ||
                value[[2L]] < value[[1L]]) {
            stop('window must satisfy finite min <= max; max may be Inf')
        }
        as.numeric(value)
    }
    validate_k <- function(value, argument, allow_null=FALSE) {
        if (allow_null && is.null(value)) return(NULL)
        if (!is.numeric(value) || length(value) != 1L ||
                !is.finite(value) || value < 3 || value != as.integer(value)) {
            stop(argument, ' must be NULL or one integer of at least 3')
        }
        as.integer(value)
    }
    validate_knots <- function(value, k, basis, window) {
        if (is.null(value)) return(NULL)
        if (!is.numeric(value) || length(value) != k ||
                any(!is.finite(value)) || any(diff(value) <= 0)) {
            stop('knots_l must contain exactly k_l strictly increasing finite values')
        }
        if (identical(basis, 'ps')) {
            stop('knots_l is not supported with bs_l="ps"')
        }
        value <- as.numeric(value)
        if (!is.null(window) && (value[[1L]] < window[[1L]] ||
                value[[length(value)]] > window[[2L]])) {
            stop('knots_l values must lie inside the IRF window')
        }
        value
    }
    validate_bs <- function(value, argument) {
        if (!is.character(value) || length(value) != 1L || is.na(value) ||
                !nzchar(value)) {
            stop(argument, ' must be one nonempty mgcv basis name')
        }
        value
    }
    window <- validate_window(window)
    if (!is.null(max_events) && (!is.numeric(max_events) ||
            length(max_events) != 1L || !is.finite(max_events) ||
            max_events < 1 || max_events != round(max_events))) {
        stop('max_events must be NULL or one positive integer')
    }
    if (!is.null(max_events)) max_events <- as.integer(max_events)
    by_name <- symbol_name(by_expr, 'by')
    group_name <- symbol_name(group_expr, 'group')
    if (is.null(group_name) && !identical(group_penalty, 're')) {
        stop('group_penalty requires group')
    }
    if (!length(predictor_exprs)) stop('irf requires at least one predictor')
    constants <- vapply(predictor_exprs, function(expr) {
        is.numeric(expr) && length(expr) == 1L &&
            isTRUE(all.equal(as.numeric(expr), 1))
    }, logical(1))
    symbols <- vapply(predictor_exprs, is.symbol, logical(1))
    if (any(!(constants | symbols)) || (any(constants) &&
            (length(predictor_exprs) != 1L || !all(constants)))) {
        stop('IRF predictors must be unquoted column names or the sole literal 1')
    }
    constant <- all(constants)
    predictors <- if (constant) character() else
        vapply(predictor_exprs, as.character, character(1))
    if (anyDuplicated(predictors)) stop('IRF predictors must be unique')
    if (!is.null(center)) {
        if (constant) stop('irf(1) has no predictors to center')
        if (is.logical(center)) {
            if (anyNA(center) || !(length(center) %in% c(1L, length(predictors)))) {
                stop(
                    'center must be NULL, TRUE, FALSE, one logical value per ',
                    'predictor, or predictor names'
                )
            }
            if (length(center) > 1L) center <- predictors[center]
        } else if (is.character(center)) {
            unknown <- setdiff(center, predictors)
            if (anyNA(center) || length(unknown)) {
                stop(
                    'center names predictors that are not in this IRF: ',
                    paste(unknown, collapse=', ')
                )
            }
            center <- unique(center)
        } else {
            stop(
                'center must be NULL, TRUE, FALSE, one logical value per ',
                'predictor, or predictor names'
            )
        }
    }

    legacy <- !is.null(k) || !is.null(bs) || !is.null(nonlinear) ||
        !missing(varying)
    new_supplied <- !missing(knots_l) || !missing(k_l) || !missing(k_t) ||
        !missing(k_p) ||
        !missing(bs_l) || !missing(bs_t) || !missing(bs_p)
    time_name <- NULL
    if (legacy) {
        if (new_supplied) {
            stop('Legacy k, bs, nonlinear, and varying cannot be mixed with axis-specific controls')
        }
        if (length(predictor_exprs) != 1L) {
            stop('Legacy IRF controls support one predictor only')
        }
        nonlinear <- if (is.null(nonlinear)) FALSE else nonlinear
        if (length(nonlinear) != 1L || !is.logical(nonlinear) ||
                is.na(nonlinear)) {
            stop('nonlinear must be TRUE or FALSE')
        }
        time_name <- symbol_name(varying_expr, 'varying')
        tensor <- nonlinear || !is.null(time_name)
        k <- if (is.null(k)) 10 else k
        bs <- if (is.null(bs)) 'cr' else bs
        dimensions <- if (tensor) 2L else 1L
        if (!is.numeric(k) || any(!is.finite(k)) || any(k < 3) ||
                !(length(k) %in% c(1L, dimensions))) {
            stop('k must supply dimensions of at least 3 for lag and predictor')
        }
        if (length(k) == 1L && tensor) k <- rep.int(k, 2L)
        if (!is.character(bs) || !(length(bs) %in% c(1L, dimensions))) {
            stop('bs must supply a basis name for lag and predictor')
        }
        if (length(bs) == 1L && tensor) bs <- rep.int(bs, 2L)
        k_l <- validate_k(k[[1L]], 'k')
        bs_l <- validate_bs(bs[[1L]], 'bs')
        k_t <- if (is.null(time_name)) NULL else
            validate_k(k[[2L]], 'k')
        bs_t <- if (is.null(time_name)) validate_bs(bs_l, 'bs') else
            validate_bs(bs[[2L]], 'bs')
        k_p <- if (isTRUE(nonlinear)) list(validate_k(k[[2L]], 'k')) else
            rep.int(list(NULL), length(predictors))
        bs_p <- if (isTRUE(nonlinear)) list(validate_bs(bs[[2L]], 'bs')) else
            rep.int(list(bs_l), length(predictors))
    } else {
        k_l <- validate_k(k_l, 'k_l')
        k_t <- validate_k(k_t, 'k_t', allow_null=TRUE)
        bs_l <- validate_bs(bs_l, 'bs_l')
        bs_t <- validate_bs(bs_t, 'bs_t')
        predictor_count <- length(predictors)
        if (!predictor_count) {
            if (!is.null(k_p)) stop('irf(1) cannot define predictor bases')
            k_p <- bs_p <- list()
        } else {
            if (is.null(k_p)) {
                k_p <- rep.int(list(NULL), predictor_count)
            } else if (is.list(k_p)) {
                if (length(k_p) == 1L && predictor_count > 1L) {
                    k_p <- rep(k_p, predictor_count)
                }
            } else {
                k_p <- as.list(k_p)
                if (length(k_p) == 1L && predictor_count > 1L) {
                    k_p <- rep(k_p, predictor_count)
                }
            }
            if (length(k_p) != predictor_count) {
                stop('k_p must have one entry per IRF predictor')
            }
            k_p <- lapply(k_p, validate_k, argument='k_p', allow_null=TRUE)
            if (is.list(bs_p)) {
                if (length(bs_p) == 1L && predictor_count > 1L) {
                    bs_p <- rep(bs_p, predictor_count)
                }
            } else if (length(bs_p) == 1L) {
                bs_p <- rep.int(list(bs_p), predictor_count)
            } else {
                bs_p <- as.list(bs_p)
            }
            if (length(bs_p) != predictor_count) {
                stop('bs_p must have one entry per IRF predictor')
            }
            bs_p <- lapply(bs_p, validate_bs, argument='bs_p')
        }
    }
    knots_l <- validate_knots(knots_l, k_l, bs_l, window)
    out <- list(
        predictors=predictors,
        predictor=if (constant) '1' else if (length(predictors) == 1L)
            predictors[[1L]] else paste(predictors, collapse=':'),
        constant=constant,
        window=window,
        max_events=max_events,
        knots_l=knots_l,
        k_l=k_l,
        k_t=k_t,
        k_p=k_p,
        bs_l=bs_l,
        bs_t=bs_t,
        bs_p=bs_p,
        time=time_name,
        k=c(k_l, if (!is.null(k_t)) k_t else
            unlist(k_p[!vapply(k_p, is.null, logical(1))])),
        bs=c(bs_l, if (!is.null(k_t)) bs_t else
            unlist(bs_p[!vapply(k_p, is.null, logical(1))])),
        nonlinear=any(!vapply(k_p, is.null, logical(1))),
        varying=time_name,
        by=by_name,
        group=group_name,
        group_penalty=group_penalty,
        center=center,
        api=if (legacy) 'legacy' else 'axis'
    )
    class(out) <- 'cdrgam_irf_spec'
    out
}

.format_irf_spec <- function(spec) {
    format_vector <- function(value) {
        paste0('c(', paste(format(value, trim=TRUE, scientific=FALSE), collapse=', '), ')')
    }
    format_nullable <- function(value) {
        if (is.null(value)) 'NULL' else format(value, trim=TRUE)
    }
    predictors <- if (isTRUE(spec$constant)) '1' else spec$predictors
    arguments <- c(
        predictors,
        paste0('window=', format_vector(spec$window)),
        if (!is.null(spec$max_events)) {
            paste0('max_events=', spec$max_events)
        },
        paste0('knots_l=', if (is.null(spec$knots_l)) 'NULL' else
            format_vector(spec$knots_l)),
        paste0('k_l=', spec$k_l),
        paste0('k_t=', format_nullable(spec$k_t)),
        paste0('k_p=', if (!length(spec$k_p)) 'NULL' else paste0(
            'list(', paste(vapply(
                spec$k_p, format_nullable, character(1)
            ), collapse=', '), ')'
        )),
        paste0('bs_l=', encodeString(spec$bs_l, quote='"')),
        paste0('bs_t=', encodeString(spec$bs_t, quote='"')),
        paste0('bs_p=', if (!length(spec$bs_p)) {
            encodeString(spec$bs_l, quote='"')
        } else paste0('list(', paste(vapply(
            spec$bs_p, encodeString, character(1), quote='"'
        ), collapse=', '), ')'))
    )
    if (!is.null(spec$center)) arguments <- c(arguments, paste0(
        'center=',
        if (is.logical(spec$center)) as.character(spec$center) else
            paste0('c(', paste(encodeString(spec$center, quote='"'), collapse=', '), ')')
    ))
    if (!is.null(spec$by)) arguments <- c(arguments, paste0('by=', spec$by))
    if (!is.null(spec$group)) arguments <- c(
        arguments,
        paste0('group=', spec$group),
        paste0('group_penalty=', encodeString(spec$group_penalty, quote='"'))
    )
    paste0('irf(', paste(arguments, collapse=', '), ')')
}

.compose_cdr_formula <- function(ordinary_formula, specs) {
    response <- paste(deparse(ordinary_formula[[2L]]), collapse='')
    rhs <- paste(deparse(ordinary_formula[[3L]]), collapse='')
    if (length(specs)) {
        rhs <- paste(c(rhs, vapply(specs, .format_irf_spec, character(1))), collapse=' + ')
    }
    stats::as.formula(
        paste(response, '~', rhs),
        env=environment(ordinary_formula)
    )
}

.parse_cdr_formula <- function(formula, window=NULL, irf_defaults=list()) {
    if (!inherits(formula, 'formula') || length(formula) != 3L) {
        stop('formula must be a two-sided formula')
    }
    terms_object <- stats::terms(formula, specials='irf', keep.order=TRUE)
    labels <- attr(terms_object, 'term.labels')
    factors <- attr(terms_object, 'factors')
    special_variables <- attr(terms_object, 'specials')$irf
    special_text <- rownames(factors)[special_variables]
    special_terms <- match(special_text, labels)
    included <- !is.na(special_terms)
    excluded_text <- special_text[!included]
    if (length(excluded_text) && any(excluded_text != 'irf(1)')) {
        stop('Only irf(1) may be removed as a formula term')
    }
    included_text <- special_text[included]
    included_terms <- special_terms[included]

    evaluate_irf <- function(call, defaults=irf_defaults) {
        call_names <- names(call)
        if (is.null(call_names)) call_names <- rep.int('', length(call))
        legacy <- any(c('k', 'bs', 'nonlinear', 'varying') %in% call_names)
        predictor <- if ('predictor' %in% call_names) {
            call[['predictor']]
        } else if (length(call) >= 2L) {
            call[[2L]]
        } else NULL
        constant <- is.numeric(predictor) && length(predictor) == 1L &&
            isTRUE(all.equal(as.numeric(predictor), 1))
        inherited <- if (legacy) character() else names(defaults)
        if (constant) inherited <- setdiff(inherited, c('k_p', 'bs_p'))
        for (field in setdiff(inherited, call_names)) {
            value <- defaults[[field]]
            call[[field]] <- if (is.null(value)) quote(NULL) else value
        }
        call[[1L]] <- irf
        eval(call, envir=environment(formula), enclos=parent.frame())
    }
    specs <- lapply(included_text, function(text) evaluate_irf(str2lang(text)))
    if (!is.null(window) && (length(window) != 2L || !is.numeric(window) ||
            !is.finite(window[[1L]]) || is.na(window[[2L]]) ||
            window[[2L]] < window[[1L]])) {
        stop('window must satisfy finite min <= max; max may be Inf')
    }
    inherited_window <- if (is.null(window)) NULL else as.numeric(window)
    specs <- lapply(specs, function(spec) {
        if (is.null(spec$window)) {
            spec$window <- if (is.null(inherited_window)) c(0, Inf) else
                inherited_window
        }
        if (!is.null(spec$knots_l) &&
                (spec$knots_l[[1L]] < spec$window[[1L]] ||
                spec$knots_l[[length(spec$knots_l)]] > spec$window[[2L]])) {
            stop('knots_l values must lie inside the IRF window')
        }
        spec
    })
    is_fixed_rate <- function(spec) {
        isTRUE(spec$constant) && is.null(spec$k_t) &&
            is.null(spec$by) && is.null(spec$group)
    }
    explicit_rate <- which(vapply(
        specs,
        is_fixed_rate,
        logical(1)
    ))
    if (length(explicit_rate) > 1L) {
        stop('The formula may contain at most one fixed irf(1) term')
    }
    rate_suppressed <- 'irf(1)' %in% excluded_text
    if (!length(explicit_rate) && !rate_suppressed) {
        if (length(specs)) {
            lag_k <- vapply(specs, function(spec) spec$k_l, integer(1))
            rate_window <- if (!is.null(inherited_window)) {
                inherited_window
            } else c(
                min(vapply(specs, function(spec) spec$window[[1L]], numeric(1))),
                max(vapply(specs, function(spec) spec$window[[2L]], numeric(1)))
            )
            rate_call <- call('irf', 1, window=rate_window)
            if (!('k_l' %in% names(irf_defaults))) {
                rate_call$k_l <- max(lag_k)
            }
            if (!('bs_l' %in% names(irf_defaults))) {
                rate_call$bs_l <- specs[[1L]]$bs_l
            }
            rate_spec <- evaluate_irf(
                rate_call,
                irf_defaults[intersect(
                    names(irf_defaults), c('knots_l', 'k_l', 'bs_l', 'max_events')
                )]
            )
        } else {
            rate_spec <- evaluate_irf(call(
                'irf', 1,
                window=if (is.null(inherited_window)) c(0, Inf) else
                    inherited_window
            ), irf_defaults[intersect(
                names(irf_defaults), c('knots_l', 'k_l', 'bs_l', 'max_events')
            )])
        }
        rate_spec$implicit <- TRUE
        specs <- c(list(rate_spec), specs)
    }
    specs <- lapply(specs, function(spec) {
        if (is.null(spec$implicit)) spec$implicit <- FALSE
        spec
    })
    .cdr_warn_irf_hierarchy(specs)
    ordinary_indices <- setdiff(seq_along(labels), included_terms)
    ordinary_formula <- if (!length(ordinary_indices)) {
        response_text <- paste(deparse(formula[[2L]]), collapse='')
        intercept <- attr(terms_object, 'intercept')
        stats::as.formula(
            paste(response_text, '~', if (intercept) '1' else '0')
        )
    } else {
        ordinary_terms <- stats::drop.terms(
            terms_object,
            dropx=included_terms,
            keep.response=TRUE
        )
        stats::formula(ordinary_terms)
    }
    environment(ordinary_formula) <- environment(formula)
    normalized_formula <- .compose_cdr_formula(ordinary_formula, specs)
    list(
        formula=formula,
        ordinary_formula=ordinary_formula,
        irfs=specs,
        rate_suppressed=rate_suppressed,
        normalized_formula=normalized_formula
    )
}

.stream_keys <- function(data, columns) {
    if (!length(columns)) {
        return(rep.int('__all__', nrow(data)))
    }
    missing <- setdiff(columns, names(data))
    if (length(missing)) {
        stop('Missing series columns: ', paste(missing, collapse=', '))
    }
    values <- data[columns]
    if (anyNA(values)) {
        stop('series columns must not contain missing values')
    }
    do.call(paste, c(lapply(values, as.character), sep='\034'))
}

.build_history_links <- function(
        impulses,
        responses,
        series,
        impulse_time,
        response_time,
        window,
        max_events=NULL
) {
    impulse_keys <- .stream_keys(impulses, series)
    response_keys <- .stream_keys(responses, series)
    impulse_times <- impulses[[impulse_time]]
    response_times <- responses[[response_time]]
    if (!is.numeric(impulse_times) || any(!is.finite(impulse_times))) {
        stop('impulse_time must name a finite numeric column in impulses')
    }
    if (!is.numeric(response_times) || any(!is.finite(response_times))) {
        stop('response_time must name a finite numeric column in responses')
    }

    impulse_groups <- split(seq_len(nrow(impulses)), impulse_keys)
    response_groups <- split(seq_len(nrow(responses)), response_keys)
    counts <- integer(nrow(responses))
    group_cache <- vector('list', length(response_groups))
    names(group_cache) <- names(response_groups)
    for (key in names(response_groups)) {
        response_rows <- response_groups[[key]]
        impulse_rows <- impulse_groups[[key]]
        if (is.null(impulse_rows) || !length(impulse_rows)) {
            next
        }
        impulse_rows <- impulse_rows[order(impulse_times[impulse_rows])]
        times <- impulse_times[impulse_rows]
        lower <- response_times[response_rows] - window[[2L]]
        upper <- response_times[response_rows] - window[[1L]]
        starts <- findInterval(lower, times, left.open=TRUE) + 1L
        ends <- findInterval(upper, times)
        if (!is.null(max_events)) {
            starts <- pmax.int(starts, ends - max_events + 1L)
        }
        counts[response_rows] <- pmax.int(0L, ends - starts + 1L)
        group_cache[[key]] <- list(
            response_rows=response_rows,
            impulse_rows=impulse_rows,
            starts=starts,
            ends=ends
        )
    }

    offsets <- c(0, cumsum(counts))
    link_count <- offsets[[length(offsets)]]
    impulse_index <- integer(link_count)
    for (group in group_cache) {
        if (is.null(group)) {
            next
        }
        for (j in seq_along(group$response_rows)) {
            response_row <- group$response_rows[[j]]
            if (!counts[[response_row]]) {
                next
            }
            destination <- seq.int(
                offsets[[response_row]] + 1L,
                offsets[[response_row + 1L]]
            )
            impulse_index[destination] <- group$impulse_rows[
                group$starts[[j]]:group$ends[[j]]
            ]
        }
    }
    response_index <- rep.int(seq_len(nrow(responses)), counts)
    delay <- response_times[response_index] - impulse_times[impulse_index]
    list(
        response_index=response_index,
        impulse_index=impulse_index,
        delay=delay,
        counts=counts,
        offsets=offsets
    )
}

.choose_history_layout <- function(counts, strategy) {
    strategy <- match.arg(strategy, c('auto', 'dense', 'ragged'))
    maximum <- if (length(counts)) max(counts) else 0L
    links <- sum(counts)
    slots <- length(counts) * maximum
    padding <- if (slots) 1 - links / slots else 0
    selected <- strategy
    if (identical(strategy, 'auto')) {
        selected <- if (maximum <= 64L && padding <= 0.5) 'dense' else 'ragged'
    }
    list(
        requested=strategy,
        selected=selected,
        responses=length(counts),
        links=links,
        maximum_history=maximum,
        median_history=stats::median(counts),
        dense_slots=slots,
        dense_padding=padding
    )
}

.compress_cdr_links <- function(
        links,
        weights,
        n,
        k,
        bs,
        knots=NULL,
        chunk_size,
        name,
        response_multiplier=NULL
) {
    if (!length(weights) || length(weights) != length(links$delay)) {
        stop('An IRF has no impulse-response links or invalid weights')
    }
    by_sum <- numeric(n)
    summed <- rowsum(weights, links$response_index, reorder=FALSE)
    by_sum[as.integer(rownames(summed))] <- summed[, 1L]
    effective_sum <- if (is.null(response_multiplier)) {
        by_sum
    } else {
        by_sum * response_multiplier
    }
    centered <- .cdr_constant_sum(effective_sum)
    values <- unique(links$delay)
    if (length(values) < k) {
        stop('An IRF has fewer unique delays than its basis dimension k')
    }
    knots <- if (is.null(knots)) {
        as.numeric(stats::quantile(
            values,
            seq(0, 1, length.out=k),
            names=FALSE
        ))
    } else as.numeric(knots)
    if (length(knots) != k || any(!is.finite(knots))) {
        stop('Lag knots must contain exactly k finite numeric values')
    }
    if (any(diff(knots) <= 0)) {
        stop('Computed IRF knots are not strictly increasing')
    }
    cdr_delta <- NULL
    spec <- mgcv::s(cdr_delta, k=k, bs=bs)
    marginal <- mgcv::smoothCon(
        spec,
        data=list(cdr_delta=knots),
        knots=if (identical(bs, 'ps')) NULL else list(cdr_delta=knots),
        absorb.cons=FALSE,
        scale.penalty=FALSE,
        n=length(knots)
    )[[1L]]
    marginal_dimension <- ncol(marginal$X)
    transform <- if (centered) {
        constraint <- .cdr_basis_mean_constraint(
            marginal,
            'cdr_delta',
            links$delay,
            chunk_size
        )
        .cdr_constraint_transform(constraint, marginal_dimension)
    } else {
        diag(marginal_dimension)
    }
    basis_dimension <- ncol(transform)
    design <- matrix(0, nrow=n, ncol=basis_dimension)
    max_basis_row_norm <- 0
    for (start in seq.int(1L, length(weights), by=chunk_size)) {
        end <- min(length(weights), start + chunk_size - 1L)
        rows <- start:end
        raw_basis <- mgcv::PredictMat(
            marginal,
            list(cdr_delta=links$delay[rows]),
            n=length(rows)
        )
        max_basis_row_norm <- max(
            max_basis_row_norm,
            max(rowSums(abs(raw_basis)))
        )
        basis <- raw_basis %*% transform
        accumulated <- rowsum(
            basis * weights[rows],
            links$response_index[rows],
            reorder=FALSE
        )
        response_rows <- as.integer(rownames(accumulated))
        design[response_rows, ] <- design[response_rows, , drop=FALSE] +
            accumulated
    }
    basis_scale <- max_basis_row_norm^2
    penalties <- marginal$S
    penalty_scales <- numeric(length(penalties))
    for (i in seq_along(penalties)) {
        penalty_norm <- norm(penalties[[i]], type='I')
        penalty_scales[[i]] <- penalty_norm / basis_scale
        penalties[[i]] <- penalties[[i]] * basis_scale / penalty_norm
        penalties[[i]] <- crossprod(
            transform,
            penalties[[i]] %*% transform
        )
    }
    out <- list(
        X=design,
        S=penalties,
        rank=vapply(penalties, function(penalty) qr(penalty)$rank, integer(1)),
        null.space.dim=basis_dimension - qr(Reduce(`+`, penalties))$rank,
        knots=knots,
        basis=marginal,
        S.scale=penalty_scales,
        by_sum=effective_sum,
        name=name,
        type='linear',
        predictor_knots=NULL,
        transform=if (centered) transform else NULL,
        constraints=if (centered) 'linear-functional-centering' else character()
    )
    class(out) <- c('cdrgam_term', 'cdr_compressed_term')
    out
}

.compress_cdr_tensor_links <- function(
        links,
        predictor_values,
        n,
        k,
        bs,
        chunk_size,
        name,
        link_weights=NULL,
        type='nonlinear',
        response_multiplier=NULL
) {
    if (!length(links$delay) ||
            length(predictor_values) != length(links$delay)) {
        stop('A nonlinear IRF has no links or invalid predictor values')
    }
    if (!is.null(link_weights) &&
            (length(link_weights) != length(links$delay) ||
             any(!is.finite(link_weights)))) {
        stop('A tensor IRF has invalid convolution weights')
    }
    by_sum <- if (is.null(link_weights)) {
        tabulate(links$response_index, nbins=n)
    } else {
        output <- numeric(n)
        summed <- rowsum(link_weights, links$response_index, reorder=FALSE)
        output[as.integer(rownames(summed))] <- summed[, 1L]
        output
    }
    effective_sum <- if (is.null(response_multiplier)) {
        by_sum
    } else {
        by_sum * response_multiplier
    }
    centered <- .cdr_constant_sum(effective_sum)
    delay_values <- unique(links$delay)
    predictor_unique <- unique(predictor_values)
    if (length(delay_values) < k[[1L]] ||
            length(predictor_unique) < k[[2L]]) {
        stop('A nonlinear IRF has fewer unique values than a basis dimension')
    }
    delay_knots <- as.numeric(stats::quantile(
        delay_values,
        seq(0, 1, length.out=k[[1L]]),
        names=FALSE
    ))
    predictor_knots <- as.numeric(stats::quantile(
        predictor_unique,
        seq(0, 1, length.out=k[[2L]]),
        names=FALSE
    ))
    if (any(diff(delay_knots) <= 0) || any(diff(predictor_knots) <= 0)) {
        stop('Computed tensor knots are not strictly increasing')
    }
    cdr_delay <- NULL
    cdr_value <- NULL
    spec <- mgcv::te(cdr_delay, cdr_value, k=k, bs=bs)
    knot_grid <- expand.grid(
        cdr_delay=delay_knots,
        cdr_value=predictor_knots
    )
    tensor <- mgcv::smoothCon(
        spec,
        data=knot_grid,
        knots=list(
            cdr_delay=delay_knots,
            cdr_value=predictor_knots
        ),
        absorb.cons=FALSE,
        scale.penalty=FALSE,
        n=nrow(knot_grid)
    )[[1L]]
    full_basis_dimension <- prod(k)
    # A nonlinear predictor surface is defined as a deviation from the
    # predictor-independent rate IRF. Enforce zero mean over observed linked
    # predictor values separately across the lag marginal. This also prevents
    # multiple nonlinear IRFs from sharing identical lag-only columns.
    delay_constraint_basis <- mgcv::PredictMat(
        tensor$margin[[1L]],
        list(cdr_delay=delay_knots),
        n=length(delay_knots)
    )
    predictor_basis_mean <- numeric(k[[2L]])
    for (start in seq.int(1L, length(predictor_values), by=chunk_size)) {
        end <- min(length(predictor_values), start + chunk_size - 1L)
        rows <- start:end
        predictor_basis_mean <- predictor_basis_mean + colSums(
            mgcv::PredictMat(
                tensor$margin[[2L]],
                list(cdr_value=predictor_values[rows]),
                n=length(rows)
            )
        )
    }
    predictor_basis_mean <- predictor_basis_mean / length(predictor_values)
    constraint <- mgcv::tensor.prod.model.matrix(list(
        delay_constraint_basis,
        matrix(
            predictor_basis_mean,
            nrow=length(delay_knots),
            ncol=k[[2L]],
            byrow=TRUE
        )
    ))
    constraint_qr <- qr(t(constraint))
    constraint_rank <- constraint_qr$rank
    complete_q <- qr.Q(constraint_qr, complete=TRUE)
    transform <- complete_q[, seq.int(
        constraint_rank + 1L,
        full_basis_dimension
    ), drop=FALSE]
    constraints <- 'predictor-deviation-centering'
    if (centered) {
        centering_constraint <- tensor$C %*% transform
        centering_transform <- .cdr_constraint_transform(
            centering_constraint,
            ncol(transform)
        )
        if (ncol(centering_transform) < ncol(transform)) {
            transform <- transform %*% centering_transform
            constraints <- c(constraints, 'linear-functional-centering')
        }
    }
    basis_dimension <- ncol(transform)
    design <- matrix(0, nrow=n, ncol=basis_dimension)
    max_basis_row_norm <- 0
    for (start in seq.int(1L, length(predictor_values), by=chunk_size)) {
        end <- min(length(predictor_values), start + chunk_size - 1L)
        rows <- start:end
        basis <- mgcv::PredictMat(
            tensor,
            list(
                cdr_delay=links$delay[rows],
                cdr_value=predictor_values[rows]
            ),
            n=length(rows)
        ) %*% transform
        if (!is.null(link_weights)) basis <- basis * link_weights[rows]
        max_basis_row_norm <- max(
            max_basis_row_norm,
            max(rowSums(abs(basis)))
        )
        accumulated <- rowsum(
            basis,
            links$response_index[rows],
            reorder=FALSE
        )
        response_rows <- as.integer(rownames(accumulated))
        design[response_rows, ] <- design[response_rows, , drop=FALSE] +
            accumulated
    }
    basis_scale <- max_basis_row_norm^2
    penalties <- lapply(tensor$S, function(penalty) {
        crossprod(transform, penalty %*% transform)
    })
    penalty_scales <- numeric(length(penalties))
    for (i in seq_along(penalties)) {
        penalty_norm <- norm(penalties[[i]], type='I')
        penalty_scales[[i]] <- penalty_norm / basis_scale
        penalties[[i]] <- penalties[[i]] * basis_scale / penalty_norm
    }
    out <- list(
        X=design,
        S=penalties,
        rank=vapply(penalties, function(penalty) qr(penalty)$rank, integer(1)),
        null.space.dim=basis_dimension - qr(Reduce(`+`, penalties))$rank,
        knots=delay_knots,
        predictor_knots=predictor_knots,
        basis=tensor,
        transform=transform,
        S.scale=penalty_scales,
        by_sum=effective_sum,
        name=name,
        type=type,
        constraints=constraints
    )
    class(out) <- c('cdrgam_term', 'cdr_compressed_term')
    out
}

.compress_cdr_multi_tensor_links <- function(
        links,
        axes,
        linear_weights,
        n,
        chunk_size,
        name,
        response_multiplier=NULL
) {
    if (length(axes) < 2L || !length(links$delay) ||
            length(linear_weights) != length(links$delay)) {
        stop('A tensor IRF has no links or invalid axes')
    }
    if (any(!is.finite(linear_weights))) {
        stop('A tensor IRF has invalid linear predictor weights')
    }
    link_count <- length(links$delay)
    for (axis in axes) {
        if (length(axis$values) != link_count ||
                !is.numeric(axis$values) || any(!is.finite(axis$values))) {
            stop('Tensor IRF axes must contain one finite numeric value per link')
        }
    }
    by_sum <- numeric(n)
    summed <- rowsum(linear_weights, links$response_index, reorder=FALSE)
    by_sum[as.integer(rownames(summed))] <- summed[, 1L]
    effective_sum <- if (is.null(response_multiplier)) by_sum else
        by_sum * response_multiplier
    centered <- .cdr_constant_sum(effective_sum)

    internal_names <- paste0('cdr_axis_', seq_along(axes))
    representatives <- lapply(axes, function(axis) {
        unique_values <- unique(axis$values)
        if (length(unique_values) < axis$k) {
            stop(
                'IRF axis ', axis$label, ' has fewer unique values than ',
                'its basis dimension'
            )
        }
        values <- if (is.null(axis$knots)) {
            as.numeric(stats::quantile(
                unique_values,
                seq(0, 1, length.out=max(axis$k, min(20L, length(unique_values)))),
                names=FALSE
            ))
        } else as.numeric(axis$knots)
        unique(values)
    })
    names(representatives) <- internal_names
    basis_call <- as.call(c(
        list(quote(mgcv::te)),
        lapply(internal_names, as.name),
        list(
            k=vapply(axes, `[[`, integer(1), 'k'),
            bs=vapply(axes, `[[`, character(1), 'bs')
        )
    ))
    specification <- eval(basis_call)
    construction_data <- do.call(expand.grid, c(
        representatives,
        list(KEEP.OUT.ATTRS=FALSE, stringsAsFactors=FALSE)
    ))
    supplied_knots <- stats::setNames(lapply(seq_along(axes), function(index) {
        axes[[index]]$knots
    }), internal_names)
    supplied_knots <- supplied_knots[!vapply(supplied_knots, is.null, logical(1))]
    tensor <- mgcv::smoothCon(
        specification,
        data=construction_data,
        knots=if (length(supplied_knots)) supplied_knots else NULL,
        absorb.cons=FALSE,
        scale.penalty=FALSE,
        n=nrow(construction_data)
    )[[1L]]
    margin_dimensions <- vapply(tensor$margin, function(margin) {
        ncol(mgcv::PredictMat(
            margin,
            stats::setNames(list(representatives[[margin$term]]), margin$term),
            n=length(representatives[[margin$term]])
        ))
    }, integer(1))
    full_dimension <- prod(margin_dimensions)

    constraints <- list()
    constraint_labels <- character()
    for (target in seq.int(2L, length(axes))) {
        mean_basis <- numeric(margin_dimensions[[target]])
        for (start in seq.int(1L, link_count, by=chunk_size)) {
            end <- min(link_count, start + chunk_size - 1L)
            rows <- start:end
            mean_basis <- mean_basis + colSums(mgcv::PredictMat(
                tensor$margin[[target]],
                stats::setNames(
                    list(axes[[target]]$values[rows]), internal_names[[target]]
                ),
                n=length(rows)
            ))
        }
        mean_basis <- mean_basis / link_count
        other <- setdiff(seq_along(axes), target)
        index_grid <- do.call(expand.grid, c(
            lapply(other, function(index) seq_len(margin_dimensions[[index]])),
            list(KEEP.OUT.ATTRS=FALSE)
        ))
        matrices <- vector('list', length(axes))
        for (index in seq_along(axes)) {
            matrices[[index]] <- if (index == target) {
                matrix(mean_basis, nrow=nrow(index_grid),
                    ncol=length(mean_basis), byrow=TRUE)
            } else {
                position <- match(index, other)
                diag(margin_dimensions[[index]])[
                    index_grid[[position]], , drop=FALSE
                ]
            }
        }
        constraints[[length(constraints) + 1L]] <-
            mgcv::tensor.prod.model.matrix(matrices)
        constraint_labels <- c(
            constraint_labels,
            paste0('deviation-centering:', axes[[target]]$label)
        )
    }
    transform <- .cdr_constraint_transform(
        do.call(rbind, constraints),
        full_dimension
    )
    design <- matrix(0, nrow=n, ncol=ncol(transform))
    max_basis_row_norm <- 0
    for (start in seq.int(1L, link_count, by=chunk_size)) {
        end <- min(link_count, start + chunk_size - 1L)
        rows <- start:end
        newdata <- stats::setNames(lapply(axes, function(axis) axis$values[rows]),
            internal_names)
        basis <- mgcv::PredictMat(tensor, newdata, n=length(rows)) %*%
            transform
        basis <- basis * linear_weights[rows]
        max_basis_row_norm <- max(
            max_basis_row_norm,
            max(rowSums(abs(basis)))
        )
        accumulated <- rowsum(
            basis,
            links$response_index[rows],
            reorder=FALSE
        )
        response_rows <- as.integer(rownames(accumulated))
        design[response_rows, ] <- design[response_rows, , drop=FALSE] +
            accumulated
    }
    if (centered && ncol(design)) {
        centering_transform <- .cdr_constraint_transform(
            matrix(colSums(design), nrow=1L),
            ncol(design)
        )
        if (ncol(centering_transform) < ncol(design)) {
            design <- design %*% centering_transform
            transform <- transform %*% centering_transform
            constraint_labels <- c(
                constraint_labels,
                'linear-functional-centering'
            )
        }
    }
    basis_scale <- max_basis_row_norm^2
    if (!is.finite(basis_scale) || basis_scale <= 0) {
        stop('A tensor IRF produced a zero or non-finite basis')
    }
    penalties <- lapply(tensor$S, function(penalty) {
        crossprod(transform, penalty %*% transform)
    })
    penalty_scales <- numeric(length(penalties))
    for (index in seq_along(penalties)) {
        penalty_norm <- norm(penalties[[index]], type='I')
        if (!is.finite(penalty_norm) || penalty_norm <= 0) {
            stop('A tensor IRF produced a zero or non-finite penalty')
        }
        penalty_scales[[index]] <- penalty_norm / basis_scale
        penalties[[index]] <- penalties[[index]] * basis_scale / penalty_norm
    }
    axis_metadata <- lapply(seq_along(axes), function(index) {
        axis <- axes[[index]]
        probabilities <- c(0, 0.1, 0.25, 0.5, 0.75, 0.9, 1)
        axis$summary <- list(
            mean=mean(axis$values),
            sd=stats::sd(axis$values),
            quantiles=stats::setNames(
                as.numeric(stats::quantile(
                    axis$values, probabilities, names=FALSE
                )),
                format(probabilities, trim=TRUE, scientific=FALSE)
            )
        )
        axis$values <- NULL
        axis$internal <- internal_names[[index]]
        axis$grid <- representatives[[index]]
        axis
    })
    out <- list(
        X=design,
        S=penalties,
        rank=vapply(penalties, function(penalty) qr(penalty)$rank, integer(1)),
        null.space.dim=ncol(design) - qr(Reduce(`+`, penalties))$rank,
        knots=representatives[[1L]],
        predictor_knots=representatives[[2L]],
        axis=axis_metadata,
        basis=tensor,
        transform=transform,
        S.scale=penalty_scales,
        by_sum=effective_sum,
        name=name,
        type='tensor',
        constraints=constraint_labels
    )
    class(out) <- c('cdrgam_term', 'cdr_compressed_term')
    out
}

.cdr_group_axis_specification <- function(term, specification) {
    if (!is.null(term$axis)) {
        return(lapply(term$axis, function(axis) list(
            name=axis$internal,
            values=axis$grid,
            k=axis$k,
            bs=axis$bs,
            knots=axis$knots
        )))
    }
    list(list(
        name=term$basis$term[[1L]],
        values=term$knots,
        k=specification$k_l,
        bs=specification$bs_l,
        knots=if (identical(specification$bs_l, 'ps')) NULL else term$knots
    ))
}

.cdr_group_t2_penalties <- function(term, specification, full) {
    axes <- .cdr_group_axis_specification(term, specification)
    group_name <- 'cdr_group_factor'
    construction <- do.call(expand.grid, c(
        stats::setNames(lapply(axes, `[[`, 'values'),
            vapply(axes, `[[`, character(1), 'name')),
        stats::setNames(list(factor(c('a', 'b', 'c'))), group_name),
        list(KEEP.OUT.ATTRS=FALSE, stringsAsFactors=FALSE)
    ))
    axis_names <- vapply(axes, `[[`, character(1), 'name')
    basis_call <- as.call(c(
        list(quote(mgcv::t2)),
        lapply(c(axis_names, group_name), as.name),
        list(
            k=c(vapply(axes, `[[`, integer(1), 'k'), 3L),
            bs=c(vapply(axes, `[[`, character(1), 'bs'), 're'),
            full=full
        )
    ))
    knots <- stats::setNames(lapply(axes, `[[`, 'knots'), axis_names)
    knots <- knots[!vapply(knots, is.null, logical(1))]
    native <- mgcv::smoothCon(
        eval(basis_call),
        data=construction,
        knots=if (length(knots)) knots else NULL,
        absorb.cons=FALSE,
        scale.penalty=FALSE,
        n=nrow(construction)
    )[[1L]]
    base <- mgcv::PredictMat(
        term$basis,
        construction[axis_names],
        n=nrow(construction)
    )
    if (!is.null(term$transform)) base <- base %*% term$transform
    dimension <- ncol(base)
    groups <- nlevels(construction[[group_name]])
    grouped <- matrix(0, nrow=nrow(construction), ncol=groups * dimension)
    for (index in seq_len(groups)) {
        rows <- which(as.integer(construction[[group_name]]) == index)
        columns <- (index - 1L) * dimension + seq_len(dimension)
        grouped[rows, columns] <- base[rows, , drop=FALSE]
    }
    mapping <- qr.solve(native$X, grouped, tol=1e-10)
    error <- max(abs(native$X %*% mapping - grouped))
    tolerance <- max(1, max(abs(grouped))) * sqrt(.Machine$double.eps)
    if (!is.finite(error) || error > tolerance) {
        stop('Could not map the grouped IRF onto the requested mgcv t2 basis')
    }
    transformed <- lapply(native$S, function(penalty) {
        value <- crossprod(mapping, penalty %*% mapping)
        value <- (value + t(value)) / 2
        value[abs(value) <= tolerance] <- 0
        value
    })
    local <- lapply(transformed, function(penalty) {
        penalty[seq_len(dimension), seq_len(dimension), drop=FALSE]
    })
    for (penalty_index in seq_along(transformed)) {
        expected <- kronecker(diag(groups), local[[penalty_index]])
        if (max(abs(transformed[[penalty_index]] - expected)) > tolerance) {
            stop('The requested mgcv t2 penalty is not group separable')
        }
    }
    local
}

.group_cdr_term <- function(
        term,
        group,
        group_name,
        group_penalty='re',
        specification=NULL
) {
    if (anyNA(group)) {
        stop('Grouped-IRF factors must not contain missing values')
    }
    group <- as.factor(group)
    levels <- levels(group)
    if (length(levels) < 2L) {
        stop('A grouped IRF deviation requires at least two observed levels')
    }
    base_dimension <- ncol(term$X)
    group_count <- length(levels)
    # Keep the response-by-basis matrix compact. Backends expand it either to
    # a dense matrix (native mgcv/reference block solver) or directly to a
    # sparse grouped matrix. Since each response belongs to exactly one group,
    # the infinity norm of the expanded design equals that of the base design.
    penalties <- switch(
        group_penalty,
        re={
            value <- term$S
            value[[length(value) + 1L]] <- diag(base_dimension)
            value
        },
        t2=.cdr_group_t2_penalties(term, specification, full=FALSE),
        fs=.cdr_group_t2_penalties(term, specification, full=TRUE),
        stop('Unknown grouped-IRF penalty: ', group_penalty)
    )
    design_scale <- norm(term$X, type='I')^2
    penalty_scales <- numeric(length(penalties))
    for (i in seq_along(penalties)) {
        penalty_norm <- norm(penalties[[i]], type='I')
        penalty_scales[[i]] <- penalty_norm / design_scale
        penalties[[i]] <- penalties[[i]] * design_scale / penalty_norm
    }
    term$S <- penalties
    term$rank <- vapply(
        penalties,
        function(penalty) group_count * qr(penalty)$rank,
        integer(1)
    )
    term$null.space.dim <- 0L
    term$S.scale <- penalty_scales
    term$group <- group_name
    term$group_penalty <- group_penalty
    term$group_levels <- levels
    term$group_index <- as.integer(group)
    term$base_dimension <- base_dimension
    term$expanded_dimension <- base_dimension * group_count
    term$type <- paste0(term$type, '_group')
    term$name <- paste0(term$name, '|', group_name)
    term
}

.materialize_cdr_term <- function(term, sparse=FALSE) {
    if (is.null(term$group) || !length(term$group_levels)) {
        if (isTRUE(sparse)) {
            term$X <- Matrix::Matrix(term$X, sparse=TRUE)
            term$S <- lapply(term$S, Matrix::Matrix, sparse=TRUE)
        }
        return(term)
    }
    n <- nrow(term$X)
    k <- term$base_dimension
    groups <- length(term$group_levels)
    row_index <- rep(seq_len(n), each=k)
    column_index <- rep((term$group_index - 1L) * k, each=k) +
        rep.int(seq_len(k), times=n)
    values <- as.vector(t(term$X))
    if (isTRUE(sparse)) {
        term$X <- Matrix::sparseMatrix(
            i=row_index,
            j=column_index,
            x=values,
            dims=c(n, groups * k)
        )
        identity <- Matrix::Diagonal(groups)
        term$S <- lapply(term$S, function(penalty) {
            Matrix::kronecker(identity, Matrix::Matrix(penalty, sparse=TRUE))
        })
    } else {
        design <- matrix(0, nrow=n, ncol=groups * k)
        for (i in seq_len(groups)) {
            rows <- which(term$group_index == i)
            columns <- (i - 1L) * k + seq_len(k)
            design[rows, columns] <- term$X[rows, , drop=FALSE]
        }
        term$X <- design
        term$S <- lapply(term$S, function(penalty) {
            kronecker(diag(groups), penalty)
        })
    }
    term
}

.materialize_cdr_design <- function(design, sparse=FALSE) {
    design$terms <- lapply(
        design$terms,
        .materialize_cdr_term,
        sparse=sparse
    )
    names(design$terms) <- names(design$specification)
    # Specification names are not guaranteed to have been assigned; preserve
    # the compiler's term labels in that case.
    if (is.null(names(design$terms)) || any(!nzchar(names(design$terms)))) {
        names(design$terms) <- vapply(
            design$terms,
            `[[`,
            character(1),
            'name'
        )
    }
    design
}

.warn_unattested_random_effect_combinations <- function(formula, data) {
    labels <- attr(stats::terms(formula, keep.order=TRUE), 'term.labels')
    for (label in labels) {
        call <- tryCatch(str2lang(label), error=function(error) NULL)
        if (!is.call(call) || !identical(as.character(call[[1L]]), 's')) next
        arguments <- as.list(call)[-1L]
        argument_names <- names(arguments)
        bs_index <- which(argument_names == 'bs')
        if (length(bs_index) != 1L ||
                !identical(tryCatch(eval(arguments[[bs_index]]),
                    error=function(error) NULL), 're')) next
        unnamed <- which(is.na(argument_names) | argument_names == '')
        if (length(unnamed) < 2L ||
                !all(vapply(arguments[unnamed], is.symbol, logical(1)))) next
        variables <- vapply(arguments[unnamed], as.character, character(1))
        if (!all(variables %in% names(data)) ||
                !all(vapply(data[variables], is.factor, logical(1)))) next
        values <- data[variables]
        complete <- stats::complete.cases(values)
        marginal_levels <- vapply(
            values, function(value) nlevels(droplevels(value[complete])), integer(1)
        )
        cartesian <- prod(as.double(marginal_levels))
        attested <- if (any(complete)) {
            nrow(unique(values[complete, , drop=FALSE]))
        } else 0
        empty <- cartesian - attested
        if (empty > 0) warning(
            'Random-effect term ', label, ' retains ',
            format(empty, scientific=FALSE, big.mark=','),
            ' unattested factor combination(s) as zero design columns (',
            format(attested, scientific=FALSE, big.mark=','), ' attested of ',
            format(cartesian, scientific=FALSE, big.mark=','),
            '). Create a composite factor from the attested combinations and ',
            'use a one-factor bs="re" term to avoid those columns.',
            call.=FALSE
        )
    }
    invisible(NULL)
}

#' Compile untiled impulse and response streams for CDR-GAM fitting
#'
#' `prepare_cdrgam()` validates and aligns untiled streams, selects or applies
#' a history layout, and constructs response-level spline designs in
#' bounded-memory chunks. The returned design can be fitted with
#' [cdrgam.fit()].
#'
#' Requested axis basis dimensions are reduced when the linked data support
#' fewer distinct values and the marginal basis minimum remains. Nonlinear
#' IRFs with one or two linked predictor values are represented as linear
#' IRFs using their original numeric coding.
#'
#' Optional scaling is an upstream data transformation and does not modify the
#' raw, normalized, or effective model formula. Its training-data divisors and
#' exclusions are stored in the returned object's `scaling` component.
#'
#' @param formula Extended model formula containing ordinary `mgcv` terms and
#'   optional [irf()] terms. An implicit `irf(1)` is added unless suppressed.
#'   For `family="gaulss"`, this may instead be a named list with `location`
#'   and `scale` formulas. The location formula supplies the response; the
#'   scale formula may be one-sided.
#' @param window Default inclusive lag window inherited by every [irf()] term
#'   that does not define its own `window`. `NULL` retains the term-level
#'   default `c(0, Inf)`. Every impulse in the applicable series and window is
#'   included in the response-level design unless `max_events` caps it.
#' @param max_events Optional model-level default for the [irf()] history cap:
#'   the most recent impulses linked to each response. Term-level
#'   `max_events` takes precedence.
#' @param knots_l Optional model-level default for [irf()] lag-basis
#'   construction points. Term-level `knots_l`, including `NULL`, takes
#'   precedence.
#' @param k_l,k_t,k_p Optional model-level defaults for the corresponding
#'   [irf()] axis dimensions. An argument supplied by an individual term,
#'   including an explicit `NULL`, overrides its model-level default.
#' @param bs_l,bs_t,bs_p Optional model-level defaults for the corresponding
#'   [irf()] marginal basis names. Term-level arguments take precedence.
#' @param impulses Data frame with one row per impulse.
#' @param responses Data frame with one row per response.
#' @param series Character vector of columns identifying independent series.
#' @param impulse_time Name of the impulse-time column.
#' @param response_time Name of the response-time column.
#' @param history One of `"auto"`, `"dense"`, or `"ragged"`.
#' @param chunk_size Maximum history links transformed at once in ragged mode,
#'   or responses transformed at once in dense mode.
#' @param rescale_predictors Divide continuous numeric predictors and internal
#'   lag coordinates by training-data standard deviations. Scaling is enabled
#'   by default; set `FALSE` to fit in native units. Binary, constant,
#'   categorical, grouping, and series variables are not changed. Lag and
#'   explicit time coordinates share one divisor, the standard deviation of
#'   the untiled impulse-time column, applied after history links are built
#'   in native time units.
#' @param center_predictors Center linear IRF predictors, including binary
#'   ones, at their means over the training history links. Every term is then
#'   defined relative to an average event: removing `irf(1)` removes the
#'   response to an average event, and omitting a lower-order term of an
#'   interaction removes that effect at the other predictors' means. The
#'   prepared design's `centering` table records each predictor's center. With centering,
#'   `irf(1)` is the response to an event whose linear predictors are at those
#'   means, and each linear term is the deviation from that response. Lower-
#'   order terms of a linear interaction are effects with the other predictors
#'   at their means. Effects and predictions still use source predictor
#'   values. `FALSE` restores uncentered predictors, where `irf(1)` is the
#'   response at zero. Individual terms can override this with
#'   `irf(center=)`. Response-aligned `by` covariates are never centered.
#' @param drop.unused.levels Drop factor levels without training observations.
#'   The default matches [mgcv::gam()]. Retained levels remain part of the
#'   fitted factor vocabulary. For `cdrgam.fit()`, use `NULL` to inherit the
#'   choice already compiled into `design`; a supplied value must match it.
#' @param quiet Suppress the preparation plan message.
#' @return A reusable `cdrgam_design` object. Its `simplifications` data frame
#'   records automatic reductions of axis basis dimensions and
#'   lower-dimensional representations of discrete predictor axes.
#' @export
prepare_cdrgam <- function(
        formula,
        impulses,
        responses,
        window=NULL,
        max_events=NULL,
        knots_l=NULL,
        k_l=NULL,
        k_t=NULL,
        k_p=NULL,
        bs_l=NULL,
        bs_t=NULL,
        bs_p=NULL,
        series=character(),
        impulse_time='time',
        response_time='time',
        history=c('auto', 'dense', 'ragged'),
        chunk_size=10000,
        rescale_predictors=TRUE,
        center_predictors=TRUE,
        quiet=FALSE,
        drop.unused.levels=TRUE
) {
    if (is.list(formula) && !inherits(formula, 'formula')) {
        arguments <- list(
            impulses=impulses,
            responses=responses,
            window=window,
            series=series,
            impulse_time=impulse_time,
            response_time=response_time,
            history=history,
            chunk_size=chunk_size,
            rescale_predictors=rescale_predictors,
            center_predictors=center_predictors,
            quiet=quiet,
            drop.unused.levels=drop.unused.levels
        )
        if (!missing(max_events)) arguments['max_events'] <- list(max_events)
        if (!missing(knots_l)) arguments['knots_l'] <- list(knots_l)
        if (!missing(k_l)) arguments['k_l'] <- list(k_l)
        if (!missing(k_t)) arguments['k_t'] <- list(k_t)
        if (!missing(k_p)) arguments['k_p'] <- list(k_p)
        if (!missing(bs_l)) arguments['bs_l'] <- list(bs_l)
        if (!missing(bs_t)) arguments['bs_t'] <- list(bs_t)
        if (!missing(bs_p)) arguments['bs_p'] <- list(bs_p)
        return(.prepare_cdrgam_distributional(formula, arguments))
    }
    if (!is.data.frame(impulses) || !is.data.frame(responses)) {
        stop('impulses and responses must be data frames')
    }
    history <- match.arg(history)
    if (length(center_predictors) != 1L || !is.logical(center_predictors) ||
            is.na(center_predictors)) {
        stop('center_predictors must be TRUE or FALSE')
    }
    if (length(drop.unused.levels) != 1L ||
            !is.logical(drop.unused.levels) || is.na(drop.unused.levels)) {
        stop('drop.unused.levels must be TRUE or FALSE')
    }
    if (isTRUE(drop.unused.levels)) {
        impulses <- droplevels(impulses)
        responses <- droplevels(responses)
    }
    irf_defaults <- list()
    if (!missing(max_events)) irf_defaults['max_events'] <- list(max_events)
    if (!missing(knots_l)) irf_defaults['knots_l'] <- list(knots_l)
    if (!missing(k_l)) irf_defaults['k_l'] <- list(k_l)
    if (!missing(k_t)) irf_defaults['k_t'] <- list(k_t)
    if (!missing(k_p)) irf_defaults['k_p'] <- list(k_p)
    if (!missing(bs_l)) irf_defaults['bs_l'] <- list(bs_l)
    if (!missing(bs_t)) irf_defaults['bs_t'] <- list(bs_t)
    if (!missing(bs_p)) irf_defaults['bs_p'] <- list(bs_p)
    parsed <- .parse_cdr_formula(
        formula, window=window, irf_defaults=irf_defaults
    )
    parsed$irfs <- lapply(parsed$irfs, function(specification) {
        if (!is.null(specification$k_t) && is.null(specification$time)) {
            specification$time <- response_time
            specification$varying <- response_time
        }
        specification
    })
    parsed$normalized_formula <- .compose_cdr_formula(
        parsed$ordinary_formula,
        parsed$irfs
    )
    .warn_unattested_random_effect_combinations(
        parsed$ordinary_formula, responses
    )
    response_name <- all.vars(parsed$ordinary_formula[[2L]])
    if (length(response_name) != 1L || !(response_name %in% names(responses))) {
        stop('The formula response must name one column in responses')
    }
    scaling <- .cdr_prepare_scaling(
        parsed,
        impulses,
        responses,
        response_name,
        series,
        impulse_time,
        response_time,
        rescale_predictors
    )
    model_impulses <- .cdr_apply_scaling(impulses, scaling, 'impulses')
    model_responses <- .cdr_apply_scaling(responses, scaling, 'responses')
    terms <- vector('list', length(parsed$irfs))
    plans <- vector('list', length(parsed$irfs))
    simplifications <- list()
    centering <- list()
    record_simplification <- function(
            term,
            axis,
            action,
            requested,
            effective,
            reason
    ) {
        simplifications[[length(simplifications) + 1L]] <<- data.frame(
            term=term,
            axis=axis,
            action=action,
            requested=as.character(requested),
            effective=as.character(effective),
            reason=reason,
            stringsAsFactors=FALSE
        )
    }
    for (i in seq_along(parsed$irfs)) {
        spec <- parsed$irfs[[i]]
        predictors <- spec$predictors
        missing_predictors <- setdiff(predictors, names(impulses))
        if (length(missing_predictors)) {
            stop('IRF predictors not found in impulses: ',
                paste(missing_predictors, collapse=', '))
        }
        predictor_values <- lapply(predictors, function(predictor) {
            value <- model_impulses[[predictor]]
            if (!is.numeric(value) || any(!is.finite(value))) {
                stop('IRF predictors must be finite numeric columns')
            }
            value
        })
        names(predictor_values) <- predictors
        by_values <- NULL
        if (!is.null(spec$by)) {
            if (!(spec$by %in% names(responses))) {
                stop('By covariate not found in responses: ', spec$by)
            }
            by_values <- model_responses[[spec$by]]
            if (!is.numeric(by_values) || any(!is.finite(by_values))) {
                stop('By covariates must be finite numeric columns')
            }
        }
        links <- .build_history_links(
            impulses,
            responses,
            series,
            impulse_time,
            response_time,
            spec$window,
            spec$max_events
        )
        model_links <- links
        model_links$delay <- links$delay / scaling$time_divisor
        term_name <- if (isTRUE(spec$constant)) 'irf(1)' else
            paste(predictors, collapse=':')
        delay_count <- length(unique(model_links$delay))
        if (!is.null(spec$knots_l) && spec$k_l > delay_count) {
            stop(
                'knots_l defines ', spec$k_l, ' lag basis points for ',
                term_name, ', but its training history has only ', delay_count,
                ' distinct linked lags',
                call.=FALSE
            )
        }
        if (is.null(spec$knots_l) && delay_count >= 3L &&
                spec$k_l > delay_count) {
            requested_k <- spec$k_l
            spec$k_l <- as.integer(delay_count)
            record_simplification(
                term_name,
                'lag',
                'basis_reduced',
                requested_k,
                spec$k_l,
                paste(delay_count, 'distinct linked delays')
            )
        }
        for (predictor_index in seq_along(predictors)) {
            if (is.null(spec$k_p[[predictor_index]])) next
            linked <- predictor_values[[predictor_index]][
                model_links$impulse_index
            ]
            value_count <- length(unique(linked))
            if (value_count <= 2L && value_count > 0L) {
                requested_k <- spec$k_p[[predictor_index]]
                spec$k_p[predictor_index] <- list(NULL)
                record_simplification(
                    term_name,
                    if (length(predictors) == 1L) 'predictor' else
                        paste0('predictor:', predictors[[predictor_index]]),
                    'nonlinear_to_linear',
                    requested_k,
                    'linear',
                    sprintf(
                        '%d distinct linked predictor value%s',
                        value_count,
                        if (value_count == 1L) '' else 's'
                    )
                )
            } else if (value_count >= 3L &&
                    spec$k_p[[predictor_index]] > value_count) {
                requested_k <- spec$k_p[[predictor_index]]
                spec$k_p[[predictor_index]] <- as.integer(value_count)
                record_simplification(
                    term_name,
                    if (length(predictors) == 1L) 'predictor' else
                        paste0('predictor:', predictors[[predictor_index]]),
                    'basis_reduced',
                    requested_k,
                    spec$k_p[[predictor_index]],
                    paste(value_count,
                        'distinct linked predictor values')
                )
            } else if (value_count < 1L) {
                stop(
                    'A nonlinear IRF for ', term_name,
                    ' has no linked predictor values',
                    call.=FALSE
                )
            }
        }
        time_values <- NULL
        if (!is.null(spec$k_t)) {
            if (!(spec$time %in% names(responses))) {
                stop('IRF time axis not found in responses: ', spec$time)
            }
            time_values <- model_responses[[spec$time]]
            if (!is.numeric(time_values) || any(!is.finite(time_values))) {
                stop('IRF time axes must be finite numeric columns')
            }
            time_count <- length(unique(time_values[model_links$response_index]))
            if (time_count < 3L) {
                stop('A nonstationary IRF requires at least three time values')
            }
            if (spec$k_t > time_count) {
                requested_k <- spec$k_t
                spec$k_t <- as.integer(time_count)
                record_simplification(
                    term_name, 'time', 'basis_reduced', requested_k,
                    spec$k_t, paste(time_count, 'distinct linked time values')
                )
            }
        }
        smooth_predictors <- which(!vapply(spec$k_p, is.null, logical(1)))
        linear_predictors <- setdiff(seq_along(predictors), smooth_predictors)
        center_setting <- if (is.null(spec$center)) center_predictors else
            spec$center
        requested <- if (isTRUE(center_setting)) {
            predictors[linear_predictors]
        } else if (is.character(center_setting)) {
            intersect(center_setting, predictors[linear_predictors])
        } else character()
        explicit <- !is.null(spec$center)
        centered <- character()
        for (predictor in predictors[linear_predictors]) {
            linked <- predictor_values[[predictor]][model_links$impulse_index]
            reason <- if (!(predictor %in% requested)) {
                if (explicit) 'not requested by irf(center=)' else
                    'center_predictors = FALSE'
            } else if (length(unique(linked)) <= 1L) {
                'single linked value'
            } else {
                centered <- c(centered, predictor)
                'centered'
            }
            centering[[length(centering) + 1L]] <- data.frame(
                term=term_name, predictor=predictor,
                centered=predictor %in% centered,
                center=if (predictor %in% centered) mean(linked) *
                    .cdr_scaling_divisor(scaling, 'impulses', predictor) else NA_real_,
                reason=reason, stringsAsFactors=FALSE
            )
        }
        # Centers are means over the training history links, matching the
        # reference used by the smooth-axis deviation constraint. They are
        # computed in model units and stored in source units.
        model_centers <- stats::setNames(vapply(centered, function(predictor) {
            mean(predictor_values[[predictor]][model_links$impulse_index])
        }, numeric(1)), centered)
        link_weights <- rep.int(1, length(model_links$delay))
        for (predictor_index in linear_predictors) {
            predictor <- predictors[[predictor_index]]
            center <- if (predictor %in% centered) model_centers[[predictor]] else 0
            link_weights <- link_weights * (predictor_values[[predictor_index]][
                model_links$impulse_index
            ] - center)
        }
        model_knots_l <- if (is.null(spec$knots_l)) NULL else
            spec$knots_l / scaling$time_divisor
        if (!is.null(model_knots_l)) {
            linked_range <- range(model_links$delay)
            tolerance <- max(1, max(abs(c(linked_range, model_knots_l)))) *
                sqrt(.Machine$double.eps)
            if (model_knots_l[[1L]] > linked_range[[1L]] + tolerance ||
                    model_knots_l[[length(model_knots_l)]] <
                    linked_range[[2L]] - tolerance) {
                stop(
                    'knots_l for ', term_name,
                    ' must span all linked training lags',
                    call.=FALSE
                )
            }
        }
        axes <- list(list(
            role='lag', variable=NA_character_, label='lag',
            values=model_links$delay, k=spec$k_l, bs=spec$bs_l,
            knots=model_knots_l
        ))
        if (!is.null(spec$k_t)) {
            axes[[length(axes) + 1L]] <- list(
                role='time', variable=spec$time, label=spec$time,
                values=time_values[model_links$response_index],
                k=spec$k_t, bs=spec$bs_t
            )
        }
        for (predictor_index in smooth_predictors) {
            axes[[length(axes) + 1L]] <- list(
                role='predictor', variable=predictors[[predictor_index]],
                label=predictors[[predictor_index]],
                values=predictor_values[[predictor_index]][
                    model_links$impulse_index
                ],
                k=spec$k_p[[predictor_index]],
                bs=spec$bs_p[[predictor_index]]
            )
        }
        spec$nonlinear <- length(smooth_predictors) > 0L
        spec$varying <- if (is.null(spec$k_t)) NULL else spec$time
        spec$k <- c(spec$k_l, if (!is.null(spec$k_t)) spec$k_t,
            unlist(spec$k_p[smooth_predictors]))
        spec$bs <- c(spec$bs_l, if (!is.null(spec$k_t)) spec$bs_t,
            unlist(spec$bs_p[smooth_predictors]))
        parsed$irfs[[i]] <- spec
        plan <- .choose_history_layout(links$counts, history)
        plans[[i]] <- c(list(term=term_name, window=spec$window), plan)
        if (length(axes) > 1L) {
            terms[[i]] <- .compress_cdr_multi_tensor_links(
                model_links,
                axes=axes,
                linear_weights=link_weights,
                n=nrow(responses),
                chunk_size=chunk_size,
                name=term_name,
                response_multiplier=by_values
            )
            if (identical(spec$api, 'legacy')) {
                terms[[i]]$type <- if (!is.null(spec$k_t)) 'varying' else
                    'nonlinear'
                if (length(axes) == 2L) {
                    terms[[i]]$constraints <- unique(c(
                        'predictor-deviation-centering',
                        terms[[i]]$constraints
                    ))
                }
            }
            if (!is.null(spec$k_t)) {
                terms[[i]]$varying <- spec$time
                terms[[i]]$name <- paste0(term_name, '~', spec$time)
            }
        } else if (identical(plan$selected, 'dense')) {
            width <- plan$maximum_history
            if (!width) {
                stop('No impulses fall within the requested IRF window')
            }
            knots <- if (is.null(model_knots_l)) {
                as.numeric(stats::quantile(
                    unique(model_links$delay),
                    seq(0, 1, length.out=spec$k_l),
                    names=FALSE
                ))
            } else model_knots_l
            delay_matrix <- matrix(knots[[1L]], nrow=nrow(responses), ncol=width)
            weight_matrix <- matrix(0, nrow=nrow(responses), ncol=width)
            positions <- sequence(model_links$counts)
            index <- cbind(model_links$response_index, positions)
            delay_matrix[index] <- model_links$delay
            weight_matrix[index] <- link_weights
            terms[[i]] <- compress_cdr_smooth(
                delay_matrix,
                weight_matrix,
                k=spec$k_l,
                bs=spec$bs_l,
                knots=knots,
                chunk_size=chunk_size,
                name=term_name,
                response_multiplier=by_values,
                constraint_delays=model_links$delay
            )
        } else {
            terms[[i]] <- .compress_cdr_links(
                model_links,
                link_weights,
                n=nrow(responses),
                k=spec$k_l,
                bs=spec$bs_l,
                knots=model_knots_l,
                chunk_size=chunk_size,
                name=term_name,
                response_multiplier=by_values
            )
        }
        terms[[i]]$linear_predictors <- predictors[linear_predictors]
        terms[[i]]$linear_predictor_centers <- stats::setNames(vapply(
            centered,
            function(predictor) model_centers[[predictor]] *
                .cdr_scaling_divisor(scaling, 'impulses', predictor),
            numeric(1)
        ), centered)
        if (!is.null(spec$by)) {
            terms[[i]]$X <- terms[[i]]$X * by_values
            terms[[i]]$by <- spec$by
            terms[[i]]$name <- paste0(terms[[i]]$name, ':', spec$by)
        }
        if (!is.null(spec$group)) {
            if (!(spec$group %in% names(responses))) {
                stop('Grouped-IRF factor not found in responses: ', spec$group)
            }
            terms[[i]] <- .group_cdr_term(
                terms[[i]],
                responses[[spec$group]],
                spec$group,
                group_penalty=spec$group_penalty,
                specification=spec
            )
        }
        term_scales <- .cdr_irf_scales(spec, scaling)
        terms[[i]]$lag_scale <- term_scales$lag
        terms[[i]]$predictor_scale <- term_scales$predictor
        terms[[i]]$amplitude_scale <- term_scales$amplitude
        if (length(linear_predictors)) {
            summaries <- lapply(linear_predictors, function(predictor_index) {
                values <- predictor_values[[predictor_index]][model_links$impulse_index]
                scale <- unname(term_scales$axes[[predictors[[predictor_index]]]])
                values <- values * scale
                probabilities <- c(0, 0.1, 0.25, 0.5, 0.75, 0.9, 1)
                list(
                    mean=mean(values), sd=stats::sd(values),
                    quantiles=stats::setNames(
                        as.numeric(stats::quantile(
                            values, probabilities, names=FALSE
                        )),
                        format(probabilities, trim=TRUE, scientific=FALSE)
                    )
                )
            })
            names(summaries) <- predictors[linear_predictors]
            terms[[i]]$linear_predictor_summaries <- summaries
        }
        if (!is.null(terms[[i]]$axis)) {
            terms[[i]]$axis <- lapply(terms[[i]]$axis, function(axis) {
                axis$scale <- switch(
                    axis$role,
                    lag=term_scales$lag,
                    time=term_scales$time,
                    predictor=unname(term_scales$axes[[axis$variable]])
                )
                axis$summary$mean <- axis$summary$mean * axis$scale
                axis$summary$sd <- axis$summary$sd * abs(axis$scale)
                axis$summary$quantiles <- axis$summary$quantiles * axis$scale
                axis
            })
            terms[[i]]$predictor_scale <- terms[[i]]$axis[[2L]]$scale
        }
    }
    identifiability <- list(
        constraints=lapply(terms, function(term) term$constraints),
        rate=list(requested=if (any(vapply(
            parsed$irfs,
            function(spec) {
                isTRUE(spec$constant) && !isTRUE(spec$implicit) &&
                    is.null(spec$k_t) && is.null(spec$by) &&
                    is.null(spec$group)
            },
            logical(1)
        ))) 'explicit' else if (parsed$rate_suppressed) 'suppressed' else 'implicit',
        status=if (parsed$rate_suppressed) 'suppressed' else 'retained',
        reason=NULL)
    )
    rate_index <- which(vapply(
        parsed$irfs,
        function(spec) {
            isTRUE(spec$constant) && is.null(spec$k_t) &&
                is.null(spec$by) && is.null(spec$group)
        },
        logical(1)
    ))
    if (length(rate_index)) {
        rate_term <- terms[[rate_index]]
        scale <- max(1, max(abs(rate_term$X)))
        degenerate <- !ncol(rate_term$X) ||
            max(abs(rate_term$X)) <= scale * .Machine$double.eps * 1000
        duplicate <- integer()
        if (isTRUE(parsed$irfs[[rate_index]]$implicit) && !degenerate) {
            candidates <- setdiff(seq_along(terms), rate_index)
            duplicate <- candidates[vapply(candidates, function(index) {
                candidate <- terms[[index]]
                if (!identical(dim(candidate$X), dim(rate_term$X))) {
                    return(FALSE)
                }
                candidate_scale <- max(abs(candidate$X))
                if (candidate_scale <= .Machine$double.eps * 1000) {
                    return(FALSE)
                }
                denominator <- sum(rate_term$X^2)
                if (!is.finite(denominator) || denominator <= 0) {
                    return(FALSE)
                }
                multiplier <- sum(candidate$X * rate_term$X) / denominator
                residual <- candidate$X - multiplier * rate_term$X
                max(abs(residual)) <= max(1, candidate_scale) *
                    sqrt(.Machine$double.eps)
            }, logical(1))]
        }
        if (degenerate) {
            if (!isTRUE(parsed$irfs[[rate_index]]$implicit)) {
                stop(
                    'Explicit irf(1) is unidentifiable: after the required ',
                    'centering constraint its design has no estimable ',
                    'variation. Remove irf(1) or revise the impulse history.',
                    call.=FALSE
                )
            }
        }
        if (degenerate || length(duplicate)) {
            reason <- if (degenerate) {
                'zero design after centering'
            } else {
                paste0('duplicates explicit term ', terms[[duplicate[[1L]]]]$name)
            }
            warning(
                'Removed the implicit irf(1): ', reason, '.',
                call.=FALSE
            )
            keep <- setdiff(seq_along(terms), rate_index)
            terms <- terms[keep]
            plans <- plans[keep]
            parsed$irfs <- parsed$irfs[keep]
            identifiability$constraints <- identifiability$constraints[keep]
            identifiability$rate$status <- 'removed'
            identifiability$rate$reason <- reason
            record_simplification(
                'irf(1)',
                'term',
                'term_removed',
                'retained',
                'removed',
                reason
            )
        }
    }
    if (!length(terms)) {
        stop('No identifiable IRF terms remain in the model')
    }
    names(terms) <- vapply(terms, `[[`, character(1), 'name')
    simplifications <- if (length(simplifications)) {
        do.call(rbind, simplifications)
    } else {
        data.frame(
            term=character(),
            axis=character(),
            action=character(),
            requested=character(),
            effective=character(),
            reason=character(),
            stringsAsFactors=FALSE
        )
    }
    centering <- if (length(centering)) do.call(rbind, centering) else data.frame(
        term=character(), predictor=character(), centered=logical(),
        center=numeric(), reason=character(), stringsAsFactors=FALSE
    )
    out <- list(
        formula=formula,
        normalized_formula=parsed$normalized_formula,
        effective_formula=.compose_cdr_formula(parsed$ordinary_formula, parsed$irfs),
        ordinary_formula=parsed$ordinary_formula,
        response_name=response_name,
        responses=model_responses,
        terms=terms,
        specification=parsed$irfs,
        simplifications=simplifications,
        centering=centering,
        scaling=scaling,
        identifiability=identifiability,
        plan=plans,
        configuration=list(
            window=window,
            series=series,
            impulse_time=impulse_time,
            response_time=response_time,
            history=history,
            chunk_size=chunk_size,
            rescale_predictors=rescale_predictors,
            center_predictors=center_predictors,
            drop.unused.levels=drop.unused.levels
        ),
        stream=list(
            series=series,
            impulse_time=impulse_time,
            response_time=response_time
        )
    )
    out$configuration[names(irf_defaults)] <- irf_defaults
    class(out) <- 'cdrgam_design'
    if (!quiet) {
        if (isTRUE(scaling$enabled)) {
            message(sprintf(
                'Rescaling enabled: time and lag divisor %s; %d continuous predictor%s rescaled',
                format(scaling$time_divisor, digits=6),
                sum(scaling$variables$applied),
                if (sum(scaling$variables$applied) == 1L) '' else 's'
            ))
        }
        if (nrow(simplifications)) {
            for (i in seq_len(nrow(simplifications))) {
                change <- simplifications[i, ]
                message(sprintf(
                    'IRF %s: %s %s -> %s (%s)',
                    change$term,
                    change$axis,
                    change$requested,
                    change$effective,
                    change$reason
                ))
            }
        }
        for (plan in plans) {
            message(sprintf(
                'IRF %s: %s layout, %s responses, %s links, max history %s, %.1f%% dense padding',
                plan$term,
                plan$selected,
                format(plan$responses, big.mark=','),
                format(plan$links, big.mark=','),
                plan$maximum_history,
                100 * plan$dense_padding
            ))
        }
    }
    out
}

#' Replace an anonymous call head and inline data arguments with names
#' so the stored call prints compactly.
#' @noRd
.cdrgam_compact_call <- function(call, function_name, data_arguments) {
    head <- call[[1L]]
    if (is.function(head) ||
            (is.call(head) && identical(head[[1L]], quote(`function`)))) {
        call[[1L]] <- as.name(function_name)
    }
    for (argument in intersect(data_arguments, names(call))) {
        value <- call[[argument]]
        if (!is.name(value) && !is.call(value)) {
            call[[argument]] <- as.name(argument)
        }
    }
    call
}

#' Fit a continuous-time deconvolutional GAM
#'
#' `cdrgam()` compiles untiled impulse and response streams and fits the
#' resulting model. Use [prepare_cdrgam()] followed by [cdrgam.fit()] when a
#' compiled design will be reused across fits.
#'
#' @inheritParams prepare_cdrgam
#' @param family A standard family object or a family name accepted by
#'   [cdrgam_family()]. `gaulss` rejects non-unit prior weights because mgcv's
#'   family accepts but does not use them.
#' @param method Smoothing-parameter estimation method. The sparse Gaussian
#'   backend accepts REML (the default, also spelled `"fREML"`) and
#'   `"GCV.Cp"`. Sparse GCV uses the exact effective degrees of freedom in the
#'   GCV score and accepts mgcv's positive `gamma` multiplier through `...`.
#'   Its initial implementation uses L-BFGS-B with a memory-gated exact
#'   gradient and a parallel finite-difference fallback. It omits
#'   smoothing-parameter uncertainty and does not support automatic boundary
#'   reduction or rank regularization. The single-predictor generalized sparse
#'   solver also accepts `"GCV.Cp"`: it minimizes UBRE for binomial and
#'   Poisson fits and GCV for Gamma fits using streamed PIRLS and parallel
#'   finite differences. The sparse `gaulss` solver accepts REML (the default)
#'   and `"QNCV"`. QNCV uses a streamed quadratic leave-one-response-out
#'   approximation and an exact analytic smoothing-parameter gradient. It
#'   accepts mgcv's positive `gamma` multiplier through `...`; custom
#'   neighborhoods are not yet supported.
#' @param engine Either `"bam"` or `"gam"` for the native backend.
#' @param backend Fitting backend. `"mgcv"` uses native fitting, `"block"`
#'   selects the dense reference solver (Gaussian REML, generalized LAML, or
#'   joint Gaussian location--scale LAML), and `"sparse"` uses streamed sparse
#'   Gaussian, supported generalized, or joint Gaussian location--scale
#'   optimization. Under REML, the distributional sparse solver ends with exact
#'   outer scores. Large systems first update the smoothing parameters with
#'   an extended Fellner-Schall warm-up by default; safeguarded trust-region
#'   BFGS then refines them with exact scores. Distributional QNCV uses exact gradients throughout.
#'   Select the Gaussian trust-region optimizer with
#'   `sparse_control=list(gradient="exact", outer_optimizer="bfgs_trust")`.
#' @param checkpoint Optional checkpoint path for a custom backend. Checkpoints
#'   are written atomically after periodic smoothing-criterion evaluations and
#'   contain
#'   validated optimization/restart state. The trust optimizer checkpoints its
#'   dense curvature approximation, trust radius, counters, parameters, score,
#'   and criterion so interruption resumes the same optimization trajectory;
#'   older checkpoints without that state remain parameter-only warm starts.
#'   Reusing the path resumes an interrupted fit or skips an already completed
#'   outer optimization. Sparse distributional fits checkpoint accepted outer
#'   states and resume from the best retained smoothing parameters; the joint
#'   factorization is reconstructed once on resume. A checkpoint written for
#'   a different model raises an error of class `cdrgam_checkpoint_mismatch`,
#'   with the differing signature fields in `fields`. The number of parallel
#'   gradient workers is not part of the signature.
#' @param solver_trace Custom-backend progress reporting. `FALSE` or `0` is
#'   silent; `TRUE` or `1` reports phases, improving solutions, and
#'   trust-optimizer diagnostics; `2` reports every objective evaluation; and
#'   `3` adds low-level chunk/factorization events. Trust diagnostics include
#'   projected-gradient and tolerance ratios, step norms, trust radius,
#'   predicted and actual improvement, acceptance statistics, and expected
#'   post-fit Hessian work. At the numerical trust-radius floor, the sparse
#'   trust optimizer uses the resolved Hessian strategy to either certify
#'   practical convergence or perform a bounded positive-curvature reset.
#'   Automatic selection uses the same process memory budget as the post-fit
#'   Hessian calculation.
#'   A function receives the same progress events as named lists.
#' @param sparse_control Named control list for the sparse backend. The
#'   single-predictor generalized sparse solver accepts
#'   `crossprod_chunk_size`, `supernodal`, `optimizer_maxit`,
#'   `optimizer_gradient_tolerance`, `optimizer_trust_radius`, `cores`,
#'   `gradient`, `score_workers`, `score_batch_size`,
#'   `finite_difference_step`, `hessian`, `hessian_step`, and the boundary
#'   classification options `boundary_curvature_tolerance`,
#'   `boundary_hessian_log_sp`, `boundary_profile`, and
#'   `boundary_profile_level`.
#'   Generalized REML uses an exact gradient and safeguarded trust-region
#'   optimization. After optimization, `hessian = "gradient"` (the default)
#'   central-differences the exact score with step `hessian_step` (default
#'   `1e-2`), two score evaluations per outer parameter, to obtain the outer
#'   Hessian used for boundary classification, profile bounds, optimizer
#'   diagnostics, and unconditional inference; `hessian = "none"` skips it. Generalized `"GCV.Cp"` uses L-BFGS-B and accepts
#'   `gradient="auto"` (the default), `"exact"`, or `"finite"`. Automatic
#'   selection compares the memory and structural cost of a selected-inverse
#'   analytic gradient with two conditional PIRLS fits per smoothing
#'   parameter. The exact calculation differentiates the deviance, working
#'   weights, and effective degrees of freedom through the converged PIRLS
#'   equations. The
#'   remaining controls below apply to Gaussian sparse fits. The distributional
#'   sparse solver accepts `crossprod_chunk_size`, `supernodal`,
#'   `optimizer_maxit`, `optimizer_relative_tolerance`,
#'   `optimizer_gradient_tolerance`, `optimizer_trust_radius`,
#'   `inner_tolerance`,
#'   `inner_relative_tolerance`, `inner_maxit`, `inner_algorithm`,
#'   `inner_schur_rank`, `cores`,
#'   `gradient`, `gradient_probes`,
#'   `gradient_workers`, `score_batch_size`, `qncv_batch_size`, and
#'   `laplace_hessian`. `laplace_hessian` selects the coefficient Hessian in
#'   the Laplace term log|H| of the gaulss REML criterion. `"expected"` (the
#'   default) uses the expected information, which is positive definite
#'   wherever the location and scale are defined; `"observed"` uses the
#'   observed information, as mgcv does. With the observed information,
#'   smoothing parameters whose terms are held up only by their penalty can
#'   leave the Hessian nearly singular, and the outer optimizer then stalls
#'   with a large score. In both forms the coefficients solve the same
#'   penalized likelihood, and their derivatives with respect to the
#'   smoothing parameters use the observed Hessian. Effective degrees of
#'   freedom always use the observed Hessian. Checkpoints written with one
#'   form do not resume under the other. QNCV has no Laplace term and rejects
#'   `"expected"`. `direction_endpoints` (default `TRUE`, also accepted by the
#'   Gaussian and generalized sparse solvers) measures the improvement bound
#'   of each single negative-curvature direction of the outer Hessian; see
#'   [fit_diagnostics()]. Its outer
#'   optimizer applies the convergence test of mgcv's outer Newton method:
#'   the largest projected score is at most 5 *
#'   `optimizer_relative_tolerance` * |criterion| and the last accepted step
#'   changed the criterion by at most `optimizer_relative_tolerance` *
#'   |criterion|. `optimizer_relative_tolerance` defaults to mgcv's
#'   `conv.tol`, `1e-6`. Supplying `optimizer_gradient_tolerance` replaces
#'   this test with an absolute bound on the largest projected score. Its
#'   `gradient` may be
#'   `"auto"` (the default), `"exact"`, or `"hybrid"`. Automatic selection
#'   uses exact scores for small joint systems and a deterministic matrix-free
#'   stochastic warm-up followed by exact-score refinement for large systems.
#'   QNCV resolves `"auto"` to `"exact"` and rejects `"hybrid"` because its
#'   analytic score is evaluated in streamed response batches.
#'   `inner_relative_tolerance` defaults to `1e-8` and accepts a conditional
#'   solve when both the actual and locally predicted objective reductions,
#'   divided by one plus the objective magnitude, fall below that threshold.
#'   This complements the absolute penalized-score `inner_tolerance` for large
#'   coefficient systems.
#'   `inner_algorithm="schur"` enables the experimental matrix-free Schur
#'   solver. It eliminates the larger location or scale coefficient block,
#'   preconditions the reduced system with the remaining sparse block factor,
#'   and certifies the reconstructed step against the full joint system.
#'   It augments that factor with a deterministic low-rank approximation to
#'   the Schur correction. `inner_schur_rank` controls the approximation rank
#'   and defaults to `6`.
#'   Hybrid warm-up stops early when rejected conditional fits exhaust a budget
#'   based on recent fit times, then refines from the best valid point.
#'   Exact refinement requests a score only after accepting an objective
#'   improvement. At exhausted trust-region recovery it compares the exact
#'   score with a directional finite difference to diagnose numerical
#'   stagnation.
#'   `gradient_probes` defaults to 64. Both generalized solvers warm-start each inner fit
#'   from the preceding valid outer evaluation and retry cold if it fails.
#'   They compute the exact score only when the outer optimizer requests a
#'   gradient, so objective-only line-search probes do not perform trace solves.
#'   `cores` is the total process and BLAS core budget. By default it is
#'   inferred from scheduler, container, affinity, and operating-system limits.
#'   Serial factorization phases use that budget for BLAS threads. Independent
#'   score or finite-difference tasks divide it between processes and BLAS
#'   threads without nested oversubscription. `score_workers` for the
#'   single-predictor generalized solver and `gradient_workers` for the
#'   distributional solver optionally override the number of exact-score
#'   processes or finite-difference prediction-error directions; exact
#'   generalized GCV gradients instead use one process and the full BLAS
#'   thread budget. The resolved worker value is capped by the core budget and
#'   available task count. By default,
#'   single-predictor score phases use the integer square root of the core
#'   budget as workers. Distributional exact scores use
#'   the full core budget when a memory estimate permits a shared full-design
#'   cache; workers divide likelihood-curvature directions and inverse columns
#'   while sharing read-only inputs through copy-on-write memory. Otherwise the
#'   likelihood derivatives retain the streamed serial path. Each process
#'   receives the remaining BLAS thread budget without nested oversubscription.
#'   Process parallelism falls back to one worker on Windows. Exact score
#'   directions are evaluated together so they share multi-right-hand-side
#'   solves.
#'   `score_batch_size` optionally caps that group size; by default the process
#'   uses its available-memory estimate to retain the largest safe shared batch.
#'   The inverse-column chunk width also grows with available memory, up to a
#'   fixed cap, to improve sparse-solve throughput.
#'   `qncv_batch_size` optionally caps the number of responses evaluated at once
#'   by distributional QNCV. Its default is calibrated from available process
#'   memory and the joint coefficient dimension.
#'   `gradient` entry may be `"auto"` (the default), `"finite"`, `"exact"`,
#'   `"stochastic"`, or `"hybrid"`; `gradient_probes` controls the fixed
#'   Rademacher trace probes used by the latter two methods; `"hybrid"` uses
#'   a warm start and then refines with exact scores. For Gaussian
#'   location-scale REML, `warmup` selects that warm start: `"efs"` runs up
#'   to `efs_maxit` (default `30`) extended Fellner-Schall updates
#'   (Wood and Fasiolo, 2017), each needing one inner fit and penalty traces
#'   but no outer score or line search, and sets smoothing parameters still
#'   moving toward a limit to the search bound before the exact phase;
#'   `"stochastic"` uses stochastic scores as before; `"none"` skips the warm
#'   start; and `"auto"` (the default) uses `"efs"` whenever `"hybrid"`
#'   would be selected and no warm start otherwise. The exact phase solves
#'   each inner fit to `exact_inner_relative_tolerance` (default the tighter
#'   of `1e-11` and `inner_relative_tolerance`), so that criterion noise from
#'   the inner fit stays below the trust-region improvements; after the
#'   optimizer stops, `outer_hessian` controls the exact outer Hessian of
#'   the criterion, which fills the curvature fields of [fit_diagnostics()]:
#'   `"auto"` (the default) computes it when its least memory need fits in
#'   three quarters of the available memory: two dense inverses, the
#'   likelihood-direction matrices for every smoothing parameter, and the
#'   working blocks of one blocked-trace worker, about 34 GB at 5,042
#'   coefficients and 192 smoothing parameters. It uses the faster dense
#'   traces, and more workers for the likelihood directions and blocked
#'   traces, only when memory allows them.
#'   `"always"` computes it
#'   regardless, and `"never"` skips it. At 24,542 coefficients and 54
#'   smoothing parameters it takes several hours on the CPU. When its traces
#'   do not fit in memory as dense matrices, the Hessian uses a CUDA GPU if
#'   the suggested torch package sees one, unless
#'   `options(cdrgam.device="cpu")` is set; `"cuda"` requires the GPU and
#'   `"auto"` is the default. One Newton step with this Hessian follows,
#'   kept only when it lowers the criterion;
#'   `"auto"` compares predicted exact-score time and memory with the cost of
#'   finite differences after the first objective factorization;
#'   `gradient_workers` optionally overrides the automatically selected number
#'   of central finite-difference worker processes. The resolved value is
#'   capped by `cores` and the number of directions and falls back to one on
#'   Windows;
#'   `finite_difference_step` defaults to `1e-3`;
#'   sparse `"GCV.Cp"` uses the same cost-aware choice between exact and finite
#'   gradients. For Gaussian GCV, `"auto"` uses safeguarded Newton when the
#'   exact gradient fits the memory budget and there are at most six smoothing
#'   parameters, and L-BFGS-B otherwise. The
#'   `cdrgam.gcv_newton_max_parameters` option changes that threshold;
#'   `outer_optimizer` may be `"auto"` (the default), `"lbfgsb"`,
#'   `"bfgs_trust"`, or `"newton"`; `"bfgs_trust"` applies to REML and
#'   `"newton"` applies to Gaussian GCV. Explicitly requesting either
#'   curvature optimizer with `gradient="auto"` forces an exact gradient;
#'   `optimizer_maxit` defaults to an initial budget of `200`; when that
#'   default is exhausted, analytic curvature recovery may add up to two more
#'   200-iteration blocks, while an explicitly supplied value is a hard limit;
#'   `hessian` selects the post-fit outer-Hessian calculation: `"auto"`
#'   (the default) uses the analytic Hessian when its estimated peak memory fits
#'   a conservative fraction of the process's available memory and otherwise
#'   uses `"gradient"`; `"gradient"` differences the exact REML score;
#'   `"analytic"` differentiates the Gaussian REML criterion using the fitted
#'   factor and a selected inverse,
#'   `"profiled"` retains the slower reference calculation that differences the
#'   profiled scalar criterion, `"optimhess"` directly differences the criterion,
#'   `"defer"` retains the sparse workspace and computes the gradient-based
#'   Hessian on the first unconditional-inference request, and `"none"` skips
#'   smoothing-parameter uncertainty; the automatic memory check honors the
#'   effective Linux cgroup or SLURM allocation when available. On other
#'   systems, automatic selection uses the gradient Hessian when available
#'   memory cannot be determined; `cdrgam.memory_limit_bytes` can provide an
#'   explicit process limit;
#'   sparse Gaussian `"GCV.Cp"` uses a post-fit Hessian as a local stability
#'   diagnostic. It differentiates the exact sparse gradient when that
#'   gradient fits memory, otherwise it differences the scalar criterion.
#'   GCV curvature is not reported as smoothing-parameter covariance;
#'   `hessian_step` controls the
#'   finite-difference step and defaults to `1e-2`;
#'   `supernodal` optionally overrides the automatically selected CHOLMOD
#'   factorization form; `trace_method` may be `"auto"` (the default),
#'   `"solve"`, or `"schur_inverse"`; the latter contracts penalties with
#'   block-local inverse entries and requires `schur="always"`;
#'   `trace_chunk_size` bounds exact-score solves; and
#'   `boundary_action` controls empirically inactive penalty subspaces:
#'   `"reduce"` (the default) removes certified zero-variance IRF terms,
#'   projects other certified IRF boundaries to their joint null space, and
#'   reoptimizes until no newly certified boundary remains; `"report"` records
#'   the same diagnostics without changing the fitted design; and
#'   `"error"` turns optimizer nonconvergence into an error.
#'   `boundary_log_sp` is the minimum log smoothing parameter considered for
#'   reduction and defaults to `12`. `boundary_edf_tolerance` is the maximum
#'   effective degrees of freedom that the penalized subspace may retain before
#'   reduction and defaults to `0.01`. This scale-invariant check prevents a
#'   numerically large smoothing parameter from removing active curvature.
#'   After the outer Hessian is computed, a Gaussian REML fit classifies a
#'   smoothing parameter as on the boundary when its absolute log value is at
#'   least `boundary_hessian_log_sp` (default `8`) and every entry of its
#'   outer-Hessian row, which is on the negative log restricted-likelihood
#'   scale, is at most `boundary_curvature_tolerance` (default `0.05`) in
#'   absolute value. The criterion is then flat along that parameter alone. A
#'   flat direction that mixes several smoothing parameters is not
#'   classified this way and still makes the Hessian indefinite. Boundary
#'   parameters are listed in `fit$sparse$convergence$hessian_boundary`, are
#'   excluded from the positive-definiteness check and from unconditional
#'   covariance, and do not by themselves trigger a warning. For a parameter
#'   at its upper boundary, a variance component estimated as zero,
#'   `boundary_profile = TRUE` (the default) records a profile bound: the
#'   smallest log smoothing parameter whose -2 REML criterion stays within
#'   `qchisq(2 * boundary_profile_level - 1, 1)` of the optimum, with
#'   `boundary_profile_level` defaulting to `0.95`. This one-sided level
#'   follows the 50:50 chi-squared mixture for a variance component on its
#'   boundary. The other smoothing parameters stay at their estimates during
#'   the search, so the bound can understate the largest supported variance
#'   when parameters trade off. `boundary_sensitivity = TRUE` also stores the
#'   fit at the bounds, which roughly doubles the stored factorization, so
#'   that [estimate_effect()] and [test_effect()] accept `boundary = "bound"`.
#'   For Gaussian fits, `final_newton = TRUE` (the default) refines the
#'   optimum after the outer optimizer stops. For REML each step uses the
#'   exact gradient and analytic outer Hessian and holds boundary smoothing
#'   parameters fixed. For GCV.Cp it differences the exact gradient, holds no
#'   parameter fixed, and scales `newton_tolerance` by the criterion divided
#'   by the number of observations. Either way the step replaces
#'   negative eigenvalues by their absolute values so the step still descends,
#'   follows the most negative eigenvector when the gradient is negligible
#'   but curvature is negative, and is accepted only if the criterion
#'   decreases. It stops when the predicted decrease falls below
#'   `newton_tolerance` (default `1e-3` on the -2 REML scale) with a
#'   positive-definite Hessian, or after `newton_max_steps` steps (default
#'   `5`). Each step costs about one analytic Hessian, so the phase is
#'   skipped with a warning when that Hessian exceeds the automatic memory
#'   budget unless `hessian = "analytic"`; the warning appears only when
#'   `final_newton` is set explicitly. The outcome is recorded in
#'   `fit$sparse$convergence$newton_refinement`.
#'   Reduced-model inference is conditional on the recorded data-selected
#'   boundary reduction. Every applied reduction records its source penalty,
#'   effective dimension, fit stage, and reduced-model objective check.
#'   `schur = "always"` enables the experimental response-group Schur solver
#'   instead of the default `"never"`. It batches block elimination, exact
#'   traces, and solves through BLAS; a threaded BLAS implementation improves
#'   large-core runtime. `crossprod_chunk_size` bounds the
#'   number of response rows used while accumulating sparse normal equations;
#'   `restarts` requests additional deterministic smoothing-parameter starts.
#'   Generalized sparse fits currently accept `crossprod_chunk_size`,
#'   `supernodal`, `optimizer_maxit`, `optimizer_gradient_tolerance`,
#'   `optimizer_trust_radius`, `hessian`, `hessian_step`, and the
#'   `boundary_curvature_tolerance`, `boundary_hessian_log_sp`,
#'   `boundary_profile`, and `boundary_profile_level` options described
#'   above; their exact score and safeguarded trust optimizer are mandatory.
#'   For generalized REML, `hessian = "gradient"` (the default) central-
#'   differences the exact score with step `hessian_step` (default `1e-2`)
#'   after optimization, which costs two score evaluations per smoothing
#'   parameter. The result supports boundary classification and profile
#'   bounds, the optimizer diagnostics in [fit_diagnostics()], and
#'   unconditional inference; `hessian = "none"` skips it. Generalized fits do
#'   not support `boundary = "bound"`.
#' @param rank_action Policy for scientifically meaningful nonidentifiability
#'   in a custom backend: `"error"` (the default), `"minimum_norm"`, `"drop"`,
#'   or `"penalize"`. Exact aliases among ordinary unpenalized parametric
#'   columns are always removed and reported. `"drop"` does not arbitrarily
#'   delete directions spanning smooth or IRF terms.
#' @param rank_tol Relative numerical rank tolerance. The default is
#'   `sqrt(.Machine$double.eps)`.
#' @param rank_penalty Relative fixed ridge used by
#'   `rank_action="penalize"`. The default is `1e-6`.
#' @param ... Additional arguments passed to `mgcv::bam()` or `mgcv::gam()`.
#' @return A fitted `cdrgam` object.
#' @export
cdrgam <- function(
        formula,
        impulses,
        responses,
        window=NULL,
        max_events=NULL,
        knots_l=NULL,
        k_l=NULL,
        k_t=NULL,
        k_p=NULL,
        bs_l=NULL,
        bs_t=NULL,
        bs_p=NULL,
        series=character(),
        impulse_time='time',
        response_time='time',
        history=c('auto', 'dense', 'ragged'),
        chunk_size=10000,
        rescale_predictors=TRUE,
        center_predictors=TRUE,
        family=stats::gaussian(),
        method=NULL,
        engine=c('bam', 'gam'),
        backend=c('mgcv', 'block', 'sparse'),
        checkpoint=NULL,
        solver_trace=FALSE,
        sparse_control=list(),
        rank_action=c('error', 'minimum_norm', 'drop', 'penalize'),
        rank_tol=NULL,
        rank_penalty=NULL,
        drop.unused.levels=TRUE,
        ...
) {
    call <- .cdrgam_compact_call(
        match.call(),
        'cdrgam',
        c('impulses', 'responses')
    )
    formula_collection <- is.list(formula) && !inherits(formula, 'formula')
    if (!inherits(formula, 'formula') && !formula_collection) {
        stop('formula must be a formula or named distributional formula list')
    }
    if (formula_collection && missing(engine)) engine <- 'gam'
    preparation <- list(
        formula=formula,
        impulses=impulses,
        responses=responses,
        window=window,
        series=series,
        impulse_time=impulse_time,
        response_time=response_time,
        history=history,
        chunk_size=chunk_size,
        rescale_predictors=rescale_predictors,
        center_predictors=center_predictors,
        drop.unused.levels=drop.unused.levels
    )
    if (!missing(k_l)) preparation['k_l'] <- list(k_l)
    if (!missing(max_events)) preparation['max_events'] <- list(max_events)
    if (!missing(knots_l)) preparation['knots_l'] <- list(knots_l)
    if (!missing(k_t)) preparation['k_t'] <- list(k_t)
    if (!missing(k_p)) preparation['k_p'] <- list(k_p)
    if (!missing(bs_l)) preparation['bs_l'] <- list(bs_l)
    if (!missing(bs_t)) preparation['bs_t'] <- list(bs_t)
    if (!missing(bs_p)) preparation['bs_p'] <- list(bs_p)
    design <- do.call(prepare_cdrgam, preparation)
    fit <- cdrgam.fit(
        design=design,
        family=family,
        method=method,
        engine=engine,
        backend=backend,
        checkpoint=checkpoint,
        solver_trace=solver_trace,
        sparse_control=sparse_control,
        rank_action=rank_action,
        rank_tol=rank_tol,
        rank_penalty=rank_penalty,
        ...
    )
    fit$call <- call
    fit$cdrgam$call <- call
    fit
}

#' Extract a CDR-GAM formula
#'
#' Returns the raw user formula, the normalized CDR formula with structural
#' defaults, the effective formula after automatic simplification, or the
#' native \pkg{mgcv} export formula.
#'
#' @param x A fitted `cdrgam` object or prepared `cdrgam_design`.
#' @param type Formula representation: the raw formula supplied by the user, the
#'   normalized CDR formula including structural defaults, or the effective
#'   CDR formula after automatic simplification, or `"mgcv"`, the native
#'   formula exported by [as_mgcv_spec()]. Its named matrix terms receive their
#'   penalties through the rest of that specification.
#' @param ... Unused.
#' @return A formula, or a parameter-named formula list for a distributional
#'   model.
#' @rdname formula.cdrgam
#' @export
formula.cdrgam_design <- function(
        x,
        type=c('raw', 'normalized', 'effective', 'mgcv'),
        ...
) {
    type <- match.arg(type)
    switch(
        type,
        raw=x$formula,
        normalized=x$normalized_formula,
        effective=x$effective_formula,
        mgcv=.cdrgam_mgcv_formula(x)
    )
}

#' @rdname formula.cdrgam
#' @export
formula.cdrgam <- function(
        x,
        type=c('raw', 'normalized', 'effective', 'mgcv'),
        ...
) {
    type <- match.arg(type)
    value <- if (identical(type, 'mgcv')) {
        .cdrgam_mgcv_formula_from_fit(x)
    } else if (identical(type, 'raw')) {
        x$cdrgam$formula$user
    } else {
        x$cdrgam$formula[[type]]
    }
    if (is.null(value)) x$cdrgam$formula$user else value
}

# Smooth non-lag marginals are centered, so a tensor IRF holds only the
# interaction beyond its lower-order terms: centering over response time
# removes its stationary part, and centering over a smooth predictor removes
# the part constant in that predictor. Each such margin therefore needs a
# term without it, with the same remaining axes, group, and by variable.
# Warns for every margin whose lower-order term is absent.
.cdr_warn_irf_hierarchy <- function(specs) {
    signature <- function(predictors, smooth, time, group, by) {
        order <- order(predictors)
        paste(
            paste0(predictors[order], ifelse(smooth[order], '~s', ''),
                collapse=','),
            if (time) 'time' else '',
            if (is.null(group)) '' else group,
            if (is.null(by)) '' else by,
            sep='|'
        )
    }
    smooth_flags <- function(spec) {
        if (isTRUE(spec$constant) || !length(spec$predictors)) return(logical())
        flags <- !vapply(spec$k_p, is.null, logical(1))
        if (length(flags) != length(spec$predictors)) {
            flags <- rep_len(flags, length(spec$predictors))
        }
        flags
    }
    predictors_of <- function(spec) {
        if (isTRUE(spec$constant)) character() else as.character(spec$predictors)
    }
    present <- vapply(specs, function(spec) signature(
        predictors_of(spec), smooth_flags(spec), !is.null(spec$k_t),
        spec$group, spec$by
    ), character(1))
    label <- function(spec) {
        text <- if (isTRUE(spec$constant)) '1' else
            paste(spec$predictor, collapse=':')
        extras <- c(
            if (!is.null(spec$k_t)) 'time',
            if (!is.null(spec$group)) paste0('group=', spec$group),
            if (!is.null(spec$by)) paste0('by=', spec$by)
        )
        paste0('irf(', text, if (length(extras)) paste0('; ',
            paste(extras, collapse=', ')), ')')
    }
    messages <- character()
    for (spec in specs) {
        predictors <- predictors_of(spec)
        smooth <- smooth_flags(spec)
        time <- !is.null(spec$k_t)
        if (time && !(signature(predictors, smooth, FALSE, spec$group,
                spec$by) %in% present)) {
            messages <- c(messages, paste0(
                label(spec), ' is centered over response time, but the ',
                'formula has no stationary version of it, so its stationary ',
                'response is constrained to zero; add the term with k_t=NULL'
            ))
        }
        for (index in which(smooth)) {
            if (!(signature(predictors[-index], smooth[-index], time,
                    spec$group, spec$by) %in% present)) {
                lower <- if (length(predictors) > 1L) paste0(
                    'the term without ', predictors[[index]]
                ) else 'the matching irf(1)'
                messages <- c(messages, paste0(
                    label(spec), ' is centered over ', predictors[[index]],
                    ', but the formula lacks ', lower, ', so the part of its ',
                    'response that is constant in ', predictors[[index]],
                    ' is constrained to zero'
                ))
            }
        }
    }
    for (message in unique(messages)) warning(message, call.=FALSE)
    invisible(messages)
}
