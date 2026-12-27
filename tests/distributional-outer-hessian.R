library(cdrgam)

# The per-row derivatives of the gaulss negative log-likelihood match
# symbolic differentiation up to fourth order.
row_derivative <- cdrgam:::.cdrgam_gaulss_row_derivative
b <- 0.01
y <- c(0.3, -1.2, 2.1)
mu <- c(0.1, 0.4, -0.5)
eta <- c(-0.7, 0.2, 1.1)
w <- c(1, 2, 0.5)
negative_ll <- quote(w * (log(b + exp(eta)) + (y - mu)^2 /
    (2 * (b + exp(eta))^2)))
for (m in 0:4) for (n in 0:(4 - m)) {
    expression <- negative_ll
    for (i in seq_len(m)) expression <- stats::D(expression, 'mu')
    for (i in seq_len(n)) expression <- stats::D(expression, 'eta')
    symbolic <- eval(expression, list(w=w, b=b, eta=eta, y=y, mu=mu))
    computed <- row_derivative(m, n, y - mu, exp(eta), b, w)
    if (length(symbolic) == 1L) symbolic <- rep(symbolic, length(y))
    stopifnot(max(abs(computed - symbolic)) <= 1e-10 * max(1, abs(symbolic)))
}

set.seed(5291)
impulses <- data.frame(
    time=sort(stats::runif(100, 0, 30)),
    location_signal=stats::rnorm(100),
    scale_signal=stats::rnorm(100)
)
responses <- data.frame(
    time=sort(stats::runif(140, 0.5, 30)),
    response=stats::rnorm(140)
)
impulses$subject <- factor(ifelse(impulses$time < 15, 's1', 's2'))
responses$subject <- factor(ifelse(responses$time < 15, 's1', 's2'))
design <- prepare_cdrgam(
    list(
        location=response ~ s(subject, bs='re') +
            irf(location_signal, window=c(0, 1.5), k_l=5) - irf(1),
        scale=~ s(subject, bs='re') +
            irf(scale_signal, window=c(0, 1.5), k_l=5) - irf(1)
    ),
    impulses, responses, series='subject', history='ragged', quiet=TRUE
)
assemblies <- lapply(design$parameters, function(parameter_design) {
    cdrgam:::.cdrgam_distributional_sparse_setup(parameter_design, list())
})
family <- cdrgam_family('gaulss')
solve_at <- function(log_sp) cdrgam:::.cdrgam_gaulss_sparse_fixed(
    assemblies, exp(log_sp), cdrgam:::.cdrgam_gaulss_b(family),
    tolerance=1e-10, relative_tolerance=1e-14, maxit=500L, algorithm='joint'
)
score_at <- function(log_sp) cdrgam:::.cdrgam_gaulss_sparse_score(
    assemblies, solve_at(log_sp), exp(log_sp), family
)
log_sp <- log(unlist(lapply(
    assemblies, cdrgam:::.cdrgam_sparse_initial_sp
), use.names=FALSE))

# The reference Hessian is symmetric and matches central differences of the
# exact score at several smoothing parameters.
step <- 1e-4
for (point in list(log_sp, log_sp + c(-3, 2, -1, 1), log_sp + c(2, -3, 1, -1))) {
    solution <- solve_at(point)
    hessian <- cdrgam:::.cdrgam_gaulss_outer_hessian_reference(
        assemblies, solution, exp(point), family
    )
    finite <- sapply(seq_along(point), function(i) {
        plus <- minus <- point
        plus[[i]] <- plus[[i]] + step
        minus[[i]] <- minus[[i]] - step
        (score_at(plus) - score_at(minus)) / (2 * step)
    })
    finite <- (finite + t(finite)) / 2
    error <- max(abs(hessian - finite)) / max(1, max(abs(finite)))
    cat(sprintf('outer Hessian relative error: %.3g\n', error))
    stopifnot(
        max(abs(hessian - t(hessian))) <= 1e-8 * max(1, max(abs(hessian))),
        error < 1e-5
    )
}

# With expected information in the Laplace approximation, the criterion is
# 2 objective + log|H_F| - log|S|_+. Its exact score matches central
# differences of that criterion, and the exact outer Hessian matches central
# differences of the score, although the mode's sensitivities still use the
# observed Hessian.
b <- cdrgam:::.cdrgam_gaulss_b(family)
expected_at <- function(log_sp) cdrgam:::.cdrgam_gaulss_laplace_expected(
    assemblies, solve_at(log_sp), b
)
penalty_logdet <- function(sp) {
    counts <- vapply(assemblies, function(assembly) {
        length(assembly$penalty_components)
    }, integer(1))
    offset <- 0L
    value <- 0
    for (parameter in names(assemblies)) {
        indices <- offset + seq_len(counts[[parameter]])
        value <- value + cdrgam:::.sparse_penalty_logdet(
            assemblies[[parameter]]$blocks, sp[indices]
        )$value
        offset <- offset + counts[[parameter]]
    }
    value
}
expected_criterion <- function(log_sp) {
    solution <- expected_at(log_sp)
    2 * solution$objective + cdrgam:::.cdr_factor_logdet(
        cdrgam:::.cdrgam_gaulss_laplace_factor(solution)
    ) - penalty_logdet(exp(log_sp))
}
expected_score <- function(log_sp) cdrgam:::.cdrgam_gaulss_sparse_score(
    assemblies, expected_at(log_sp), exp(log_sp), family
)
central <- function(f, point) sapply(seq_along(point), function(i) {
    plus <- minus <- point
    plus[[i]] <- plus[[i]] + step
    minus[[i]] <- minus[[i]] - step
    (f(plus) - f(minus)) / (2 * step)
})
for (point in list(log_sp, log_sp + c(-3, 2, -1, 1))) {
    solution <- expected_at(point)
    stopifnot(
        identical(cdrgam:::.cdrgam_gaulss_laplace_form(solution), 'expected'),
        max(abs(expected_score(point) -
            central(expected_criterion, point))) < 1e-6
    )
    hessian <- cdrgam:::.cdrgam_gaulss_outer_hessian(
        assemblies, solution, exp(point), family
    )
    finite <- central(expected_score, point)
    finite <- (finite + t(finite)) / 2
    error <- max(abs(hessian - finite)) / max(1, max(abs(finite)))
    cat(sprintf('expected-information outer Hessian relative error: %.3g\n',
        error))
    stopifnot(error < 1e-5)
}
# The expected Laplace Hessian has no location-by-scale block, and the
# matrix-free observed products match the explicit direction matrices.
solution <- expected_at(log_sp)
location_dimension <- assemblies$location$dimension
stopifnot(max(abs(solution$laplace_likelihood_hessian[
    seq_len(location_dimension), -seq_len(location_dimension)
])) == 0)
plain <- solve_at(log_sp)
directions <- matrix(stats::rnorm(length(plain$coefficients) * 3), ncol=3)
vector <- stats::rnorm(length(plain$coefficients))
explicit <- sapply(
    cdrgam:::.cdrgam_gaulss_sparse_hessian_directions(
        assemblies, plain, directions, b
    ),
    function(matrix) as.numeric(matrix %*% vector)
)
products <- cdrgam:::.cdrgam_gaulss_observed_direction_products(
    assemblies, plain, directions, vector, b
)
stopifnot(max(abs(explicit - products)) <= 1e-10 * max(1, max(abs(explicit))))

# At mgcv's REML optimum for the same gaulss model, the reference Hessian is
# twice mgcv's outer Hessian, whose criterion is half of -2 LAML. The response
# depends on both signals so that the smoothing parameters are interior and
# the Hessian has location-by-scale entries.
set.seed(9341)
impulses <- data.frame(time=sort(stats::runif(180, 0, 45)),
    location_signal=stats::rnorm(180), scale_signal=stats::rnorm(180))
responses <- data.frame(time=sort(stats::runif(260, 0.5, 45)))
convolve <- function(signal) vapply(responses$time, function(time) {
    lag <- time - impulses$time
    keep <- lag >= 0 & lag <= 1.5
    sum(exp(-2 * lag[keep]) * signal[keep])
}, numeric(1))
responses$response <- 0.8 * convolve(impulses$location_signal) +
    exp(0.5 * convolve(impulses$scale_signal)) * stats::rnorm(260)
impulses$subject <- factor(ifelse(impulses$time < 22, 's1', 's2'))
responses$subject <- factor(ifelse(responses$time < 22, 's1', 's2'))
design <- prepare_cdrgam(
    list(
        location=response ~ s(subject, bs='re') +
            irf(location_signal, window=c(0, 1.5), k_l=6) - irf(1),
        scale=~ s(subject, bs='re') +
            irf(scale_signal, window=c(0, 1.5), k_l=6) - irf(1)
    ),
    impulses, responses, series='subject', history='ragged',
    rescale_predictors=FALSE, center_predictors=FALSE, quiet=TRUE
)
reference <- cdrgam.fit(design, family='gaulss', backend='mgcv', method='REML')
assemblies <- lapply(design$parameters, function(parameter_design) {
    cdrgam:::.cdrgam_distributional_sparse_setup(parameter_design, list())
})
sp <- unname(reference$sp)
solution <- cdrgam:::.cdrgam_gaulss_sparse_fixed(
    assemblies, sp, cdrgam:::.cdrgam_gaulss_b(family),
    tolerance=1e-10, relative_tolerance=1e-14, maxit=500L, algorithm='joint'
)
hessian <- cdrgam:::.cdrgam_gaulss_outer_hessian_reference(
    assemblies, solution, sp, family
)
mgcv_hessian <- 2 * reference$outer.info$hess
error <- max(abs(hessian - mgcv_hessian)) / max(abs(mgcv_hessian))
cat(sprintf('mgcv outer Hessian relative error: %.3g\n', error))
stopifnot(
    identical(reference$outer.info$conv, 'full convergence'),
    max(abs(solution$coefficients - unname(stats::coef(reference)))) < 1e-7,
    max(abs(mgcv_hessian[2:4, 2:4])) > 0.01,
    error < 1e-6
)
cat('gaulss outer Hessian checks passed\n')

# The scalable Hessian, with row blocks and forked workers, matches the dense
# reference.
for (method in c('dense', 'blocked')) {
    scalable <- cdrgam:::.cdrgam_gaulss_outer_hessian(
        assemblies, solution, sp, family, workers=2L, block_rows=7L,
        row_chunk=50L, trace_method=method
    )
    stopifnot(max(abs(scalable - hessian)) <= 1e-9 * max(1, max(abs(hessian))))
}
cat('scalable gaulss outer Hessian checks passed\n')

# summary() forms the dense covariance when about four p x p matrices fit in
# half of the available memory, unless cdrgam.max_vcov_elements is set.
allowed <- cdrgam:::.cdrgam_summary_vcov_allowed
previous <- options(cdrgam.max_vcov_elements=100, cdrgam.memory_limit_bytes=NULL)
stopifnot(allowed(10), !allowed(11))
options(cdrgam.max_vcov_elements=NULL)
process_rss <- max(c(
    cdrgam:::.cdrgam_proc_memory('VmRSS'), cdrgam:::.cdrgam_r_memory()
), na.rm=TRUE)
options(cdrgam.memory_limit_bytes=process_rss + 64e6)
stopifnot(allowed(900), !allowed(1100))
options(previous)
cat('summary covariance memory checks passed\n')

# A sparse gaulss fit records the exact outer Hessian at its optimum, and the
# fit diagnostics report its curvature.
fit <- cdrgam(
    list(
        location=response ~ s(subject, bs='re') +
            irf(location_signal, window=c(0, 1.5), k_l=5) - irf(1),
        scale=~ s(subject, bs='re') +
            irf(scale_signal, window=c(0, 1.5), k_l=5) - irf(1)
    ),
    impulses, responses, family='gaulss', series='subject',
    history='ragged', backend='sparse'
)
curvature <- fit$distributional$outer_curvature
stopifnot(identical(curvature$status, 'computed'))
stopifnot(isSymmetric(unname(curvature$hessian)))
stopifnot(identical(nrow(curvature$hessian), length(fit$sp)))
stopifnot(is.logical(curvature$positive_definite))
stopifnot(identical(names(curvature$timings), c("inverse", "row_terms",
    "likelihood_directions", "pair_traces", "assembly")),
    all(curvature$timings >= 0))
diagnostics <- fit_diagnostics(fit)
stopifnot(identical(diagnostics$hessian_positive_definite,
    curvature$positive_definite))
# The fit records the Newton refinement, and an improving refinement
# lowered the criterion that the fit reports.
polish <- curvature$newton_polish
stopifnot(is.list(polish), is.character(polish$status))
if (isTRUE(polish$improved)) {
    stopifnot(polish$criterion_after < polish$criterion_before,
        isTRUE(all.equal(fit$optimizer$value, polish$criterion_after)))
}

# The refinement recomputes the exact curvature at each accepted point. On a
# quadratic criterion it reaches the minimum and stops; a criterion that
# never decreases leaves the fit unchanged.
curvature_function <- function(evaluate, hessian_at) function(x) {
    evaluation <- evaluate(x, need_score=TRUE)
    hessian <- hessian_at(x)
    eigenvalues <- eigen(hessian, symmetric=TRUE, only.values=TRUE)$values
    list(gradient=evaluation$score, hessian=hessian, evaluation=evaluation,
        curvature=list(status='computed', hessian=hessian,
            positive_definite=min(eigenvalues) > 0,
            predicted_decrease=0.5 * sum(evaluation$score *
                solve(hessian, evaluation$score))))
}
target <- c(1.5, -0.5)
curve <- matrix(c(4, 1, 1, 3), 2)
quadratic <- function(x) 100 + 0.5 * sum((x - target) * (curve %*% (x - target)))
start <- c(0, 0)
evaluate <- function(x, need_score=FALSE) list(
    criterion=quadratic(x), solution=list(x=x),
    score=drop(curve %*% (x - target))
)
optimization <- list(par=start, value=quadratic(start),
    gradient=drop(curve %*% (start - target)), convergence=1L,
    gradient_tolerance=1e-6, message='stopped')
polished <- cdrgam:::.cdrgam_gaulss_newton_polish(
    evaluate, list(hessian=curve, positive_definite=TRUE), optimization,
    list(lower=-25, upper=25), list(optimizer_relative_tolerance=1e-6),
    curvature_function(evaluate, function(x) curve)
)
stopifnot(isTRUE(polished$accepted),
    max(abs(polished$optimization$par - target)) < 1e-10,
    identical(polished$optimization$convergence, 0L),
    identical(polished$record$status, 'converged'),
    polished$curvature$predicted_decrease < 1e-12)
never <- function(x, need_score=FALSE) list(criterion=1e6, solution=list())
flat <- cdrgam:::.cdrgam_gaulss_newton_polish(
    never, list(hessian=curve, positive_definite=TRUE), optimization,
    list(lower=-25, upper=25), list(optimizer_relative_tolerance=1e-6),
    curvature_function(never, function(x) curve)
)
stopifnot(!isTRUE(flat$accepted), identical(flat$record$status,
    'no_improvement'))

# Near a saddle the endpoint Hessian is indefinite. The refinement follows
# the negative curvature downhill instead of skipping the refinement.
saddle <- function(x) 10 + 0.5 * x[1]^2 - 0.5 * x[2]^2 + 0.25 * x[2]^4
saddle_evaluate <- function(x, need_score=FALSE) list(
    criterion=saddle(x), solution=list(x=x),
    score=c(x[1], -x[2] + x[2]^3)
)
saddle_hessian <- function(x) diag(c(1, -1 + 3 * x[2]^2))
saddle_start <- c(0.3, 0.05)
saddle_optimization <- list(par=saddle_start, value=saddle(saddle_start),
    gradient=saddle_evaluate(saddle_start)$score, convergence=0L,
    gradient_tolerance=1, message='relative gradient')
escaped <- cdrgam:::.cdrgam_gaulss_newton_polish(
    saddle_evaluate,
    list(hessian=saddle_hessian(saddle_start), positive_definite=FALSE),
    saddle_optimization, list(lower=-25, upper=25),
    list(optimizer_relative_tolerance=1e-6),
    curvature_function(saddle_evaluate, saddle_hessian)
)
# It stops within the 0.1 threshold of the minimum, 9.75, at a point where
# the recomputed Hessian is positive definite.
stopifnot(isTRUE(escaped$accepted),
    escaped$optimization$value - 9.75 < 0.1,
    abs(escaped$optimization$par[2]) > 0.5,
    isTRUE(escaped$curvature$positive_definite),
    escaped$record$steps > 1L)

# The stopped-short threshold is 0.1, or the relative stop tolerance times
# the criterion when larger.
threshold <- cdrgam:::.cdrgam_stopped_short_threshold
stopifnot(
    threshold(list(optimizer=list(value=734873),
        sparse=list(control=list(optimizer_relative_tolerance=1e-6)))) ==
        734873e-6,
    threshold(list(optimizer=list(value=1000),
        sparse=list(control=list(optimizer_relative_tolerance=1e-6)))) == 0.1,
    threshold(list(optimizer=list(value=1e7))) == 0.1
)
skipped <- cdrgam(
    list(
        location=response ~ s(subject, bs='re') +
            irf(location_signal, window=c(0, 1.5), k_l=5) - irf(1),
        scale=~ s(subject, bs='re') +
            irf(scale_signal, window=c(0, 1.5), k_l=5) - irf(1)
    ),
    impulses, responses, family='gaulss', series='subject',
    history='ragged', backend='sparse',
    sparse_control=list(outer_hessian='never')
)
stopifnot(identical(skipped$distributional$outer_curvature$status,
    'not_requested'))

# The curvature summary keeps the outer gradient, and every negative-curvature
# direction it reports has a finite improvement bound, so diagnostics can
# separate flat directions from missed optima.
for (point in list(log_sp, log_sp + c(-3, 2, -1, 1))) {
    solution <- solve_at(point)
    solution$sp <- exp(point)
    gradient <- cdrgam:::.cdrgam_gaulss_sparse_score(
        assemblies, solution, exp(point), family
    )
    curvature <- cdrgam:::.cdrgam_gaulss_outer_curvature(
        assemblies, solution, family,
        list(gradient=gradient, value=0),
        list(outer_hessian='always', cores=1L)
    )
    stopifnot(
        identical(curvature$status, 'computed'),
        max(abs(unname(curvature$gradient) - gradient)) == 0,
        is.null(curvature$negative_directions) ||
            all(is.finite(curvature$negative_directions$improvement_bound))
    )
}
