library(cdrgam)

directions <- cdrgam:::.sparse_negative_curvature_directions
names <- c('a', 'b', 'c', 'log_scale')

# Negative curvature along one parameter is "single"; along a combination of
# parameters it is "mixed".
single <- directions(diag(c(2, -0.15, 3, 1)), 1:4, names, c(1, -4, 2))
rotation <- matrix(c(1, 1, -1, 1), 2) / sqrt(2)
ridge <- diag(4)
ridge[1:2, 1:2] <- rotation %*% diag(c(2, -0.5)) %*% t(rotation)
mixed <- directions(ridge, 1:4, names, c(1, 2, 3))
stopifnot(
    nrow(single) == 1L,
    identical(single$kind, 'single'),
    identical(single$parameter, 'b'),
    single$log_sp == -4,
    nrow(mixed) == 1L,
    identical(mixed$kind, 'mixed'),
    nrow(directions(diag(4), 1:4, names, c(1, 2, 3))) == 0L,
    grepl('stopped before the optimum',
        cdrgam:::.sparse_indefinite_message(single, 'REML'), fixed=TRUE),
    grepl('not positive definite',
        cdrgam:::.sparse_indefinite_message(mixed, 'REML'), fixed=TRUE)
)

# fit_diagnostics() reports stopped-short directions and large predicted
# decreases as optimizer_stopped_short, and keeps indefinite_outer_hessian
# for mixed directions.
fake_fit <- function(...) structure(list(
    sparse=list(
        convergence=c(list(converged=TRUE, code=0L, message='converged'),
            list(...)),
        condition_indicator=1
    ),
    cdrgam=list()
), class=c('cdrgam_sparse', 'cdrgam'))
codes <- function(fit) vapply(fit_diagnostics(fit)$reasons, `[[`, '', 'code')
stopifnot(
    identical(
        codes(fake_fit(hessian_positive_definite=FALSE,
            hessian_negative_directions=single)),
        'optimizer_stopped_short'
    ),
    identical(
        codes(fake_fit(hessian_positive_definite=FALSE,
            hessian_negative_directions=mixed)),
        'indefinite_outer_hessian'
    ),
    identical(
        codes(fake_fit(hessian_positive_definite=FALSE,
            hessian_negative_directions=rbind(single, mixed))),
        c('optimizer_stopped_short', 'indefinite_outer_hessian')
    ),
    identical(
        codes(fake_fit(hessian_positive_definite=TRUE,
            predicted_decrease=3.7)),
        'optimizer_stopped_short'
    ),
    identical(
        codes(fake_fit(hessian_positive_definite=FALSE,
            hessian_negative_directions=single, predicted_decrease=3.7)),
        'optimizer_stopped_short'
    ),
    length(codes(fake_fit(hessian_positive_definite=TRUE,
        predicted_decrease=0.01))) == 0L
)

# When every nearby point is 0.002 worse than the start, as with criterion
# noise from inexact inner solves, the trust region stops at the precision
# floor instead of shrinking its radius until it fails.
start <- c(1 + 1e-6, -2 + 1e-6)
noisy <- function(x) sum((x - c(1, -2))^2) + if (identical(x, start)) 0 else 0.002
noisy_gradient <- function(x) 2 * (x - c(1, -2))
stopped <- cdrgam:::.safeguarded_outer_bfgs(
    start, noisy, noisy_gradient, lower=c(-25, -25), upper=c(25, 25),
    gradient_tolerance=1e-12
)
stopifnot(
    identical(stopped$convergence, 0L),
    grepl('converged to criterion precision', stopped$message, fixed=TRUE)
)

# A negative-curvature direction records the gradient along it and a bound
# on the criterion decrease across the log smoothing-parameter range. One
# with a bound within the stopped-short threshold is flat: it is reported in
# a note, not as a stop before the optimum.
flat <- directions(diag(c(2, -5e-10, 3, 1)), 1:4, names, c(1, -4, 2),
    gradient=c(0.1, 1e-5, 0.1))
steep <- directions(diag(c(2, -5e-10, 3, 1)), 1:4, names, c(1, -4, 2),
    gradient=c(0.1, 0.01, 0.1))
stopifnot(
    abs(flat$gradient - 1e-5) < 1e-12,
    abs(flat$improvement_bound - (1e-5 * 50 + 5e-10 * 50^2 / 2)) < 1e-12,
    abs(steep$improvement_bound - (0.01 * 50 + 5e-10 * 50^2 / 2)) < 1e-12,
    is.na(single$improvement_bound)
)
flat_diagnostics <- fit_diagnostics(fake_fit(hessian_positive_definite=FALSE,
    hessian_negative_directions=flat))
stopifnot(
    length(flat_diagnostics$reasons) == 0L,
    identical(vapply(flat_diagnostics$notes, `[[`, '', 'code'),
        'flat_outer_directions'),
    grepl('flat along b', flat_diagnostics$notes[[1L]]$message, fixed=TRUE),
    identical(codes(fake_fit(hessian_positive_definite=FALSE,
        hessian_negative_directions=steep)), 'optimizer_stopped_short'),
    identical(codes(fake_fit(hessian_positive_definite=FALSE,
        hessian_negative_directions=rbind(flat, mixed))),
        'indefinite_outer_hessian')
)

# The improvement left after a curvature assessment adds the Newton model's
# prediction to the unresolved gradient times the widest parameter range.
practical <- cdrgam:::.outer_practical_improvement
assessment <- function(predicted, unresolved) list(diagnostics=list(
    predicted_improvement=predicted, unresolved_gradient=unresolved,
    bounded_quadratic_converged=TRUE))
small <- practical(assessment(1e-4, 1e-4), c(-25, -25), c(25, 25), -2e5)
large <- practical(assessment(1e-4, 0.01), c(-25, -25), c(25, 25), -2e5)
scaled <- practical(assessment(1e-4, 0.01), c(-25, -25), c(25, 25), -2e5,
    relative_tolerance=1e-5)
stopifnot(
    isTRUE(small$converged),
    abs(small$improvement - (1e-4 + 1e-4 * 50)) < 1e-12,
    small$threshold == 0.1,
    !isTRUE(large$converged),
    isTRUE(scaled$converged), scaled$threshold == 2,
    is.null(practical(assessment(NA, 1e-4), c(-25, -25), c(25, 25), -2e5)),
    is.null(practical(assessment(1e-4, 1e-4), c(-Inf, -25), c(25, 25), -2e5))
)

# At the criterion precision floor, an assessment that finds only an
# immaterial improvement certifies convergence; a material one does not.
assess_with <- function(unresolved) function(par, value, gradient, ...) list(
    converged=FALSE, message='analytic Hessian found unresolved local improvement',
    diagnostics=list(predicted_improvement=1e-4, unresolved_gradient=unresolved,
        bounded_quadratic_converged=TRUE))
certified <- cdrgam:::.safeguarded_outer_bfgs(
    start, noisy, noisy_gradient, lower=c(-25, -25), upper=c(25, 25),
    gradient_tolerance=1e-12, convergence_assessment=assess_with(1e-5)
)
uncertified <- cdrgam:::.safeguarded_outer_bfgs(
    start, noisy, noisy_gradient, lower=c(-25, -25), upper=c(25, 25),
    gradient_tolerance=1e-12, convergence_assessment=assess_with(0.1)
)
stopifnot(
    identical(certified$convergence, 0L),
    grepl('below the practical threshold', certified$message, fixed=TRUE),
    !identical(uncertified$convergence, 0L)
)

# Endpoint bounds measure how far the criterion falls when the dominant
# parameter of a single negative-curvature direction moves to either end of
# its range. A criterion that levels off gets a small bound even where the
# quadratic extrapolation is large; mixed directions, parameters without
# bounds, and failed evaluations keep the quadratic bound.
local({
    names <- c('a', 'b', 'log_scale')
    base <- c(a=-11, b=2, log_scale=0)
    objective <- function(x) {
        if (x[[2]] > 20) stop('failed solve')
        if (x[[1]] < -20 && x[[2]] > 3) return(1e50)
        0.3 * stats::plogis(x[[1]] + 9) - 0.5 * stats::plogis(x[[2]] - 4)
    }
    base_value <- objective(base)
    directions <- data.frame(
        eigenvalue=c(-0.01, -0.02, -0.03, -0.04),
        kind=c('single', 'single', 'mixed', 'single'),
        parameter=c('a', 'b', 'a', 'log_scale'),
        loading=c(0.99, 0.95, 0.6, 0.97), log_sp=c(-11, 2, -11, NA),
        gradient=c(0.1, 0.2, 0.3, 0.4),
        improvement_bound=c(17.5, 35, 52.5, 70),
        stringsAsFactors=FALSE
    )
    bounded <- cdrgam:::.sparse_direction_endpoint_bounds(
        directions, base, names, c(-25, -25), c(25, 25), objective,
        base_value
    )
    expected_a <- base_value - min(objective(c(-25, 2, 0)),
        objective(c(25, 2, 0)))
    invalid <- cdrgam:::.sparse_direction_endpoint_bounds(
        directions[1, ], c(a=-11, b=4, log_scale=0), names, c(-25, -25),
        c(25, 25), objective, objective(c(-11, 4, 0))
    )
    stopifnot(identical(invalid$bound_method, 'quadratic'))
    stopifnot(
        identical(bounded$bound_method,
            c('endpoints', 'quadratic', 'quadratic', 'quadratic')),
        abs(bounded$improvement_bound[[1]] - max(0, expected_a)) < 1e-12,
        bounded$improvement_bound[[1]] < 0.05,
        identical(bounded$improvement_bound[2:4], c(35, 52.5, 70)),
        identical(bounded$quadratic_bound, directions$improvement_bound)
    )
})
