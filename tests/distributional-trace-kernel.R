library(cdrgam)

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
    impulses,
    responses,
    series='subject',
    history='ragged',
    chunk_size=31,
    quiet=TRUE
)
assemblies <- lapply(design$parameters, function(parameter_design) {
    cdrgam:::.cdrgam_distributional_sparse_setup(
        parameter_design,
        list(crossprod_chunk_size=31)
    )
})
family <- cdrgam_family('gaulss')

# The row-form trace kernel must give the same exact score as forming each
# likelihood Hessian direction and tracing it against the inverse.
b <- cdrgam:::.cdrgam_gaulss_b(family)
log_sp <- log(unlist(lapply(
    assemblies, cdrgam:::.cdrgam_sparse_initial_sp
), use.names=FALSE))
score_at <- function(log_sp, kernel) {
    previous <- options(cdrgam.gaulss_trace_kernel=kernel)
    on.exit(options(previous))
    solution <- cdrgam:::.cdrgam_gaulss_sparse_fixed(assemblies, exp(log_sp), b)
    as.numeric(cdrgam:::.cdrgam_gaulss_sparse_score(
        assemblies, solution, exp(log_sp), family
    ))
}
for (point in list(log_sp, log_sp + c(-3, 2, -1, 1), log_sp + c(2, -3, 1, -1))) {
    kernel <- score_at(point, TRUE)
    matrices <- score_at(point, FALSE)
    stopifnot(isTRUE(all.equal(kernel, matrices, tolerance=1e-9)))
}

# Chunks of 31 rows split the subjects, so the kernel keeps shared columns and
# solves chunk-specific ones; it declines when the kept columns exceed the
# cache limit, and the score then uses the direction matrices.
solution <- cdrgam:::.cdrgam_gaulss_sparse_fixed(assemblies, exp(log_sp), b)
directions <- matrix(stats::rnorm(
    nrow(solution$hessian) * 3L), nrow(solution$hessian), 3L)
traces <- cdrgam:::.cdrgam_gaulss_likelihood_traces(
    assemblies, solution, solution$factor, directions, b
)
inverse <- as.matrix(Matrix::solve(solution$hessian))
matrices <- cdrgam:::.cdrgam_gaulss_sparse_hessian_directions(
    assemblies, solution, directions, b
)
direct <- vapply(matrices, function(m) sum(inverse * as.matrix(m)), numeric(1))
stopifnot(
    isTRUE(all.equal(as.numeric(traces), direct, tolerance=1e-9)),
    attr(traces, 'kept_columns') > 0L,
    is.null(cdrgam:::.cdrgam_gaulss_likelihood_traces(
        assemblies, solution, solution$factor, directions, b,
        cache_limit_bytes=0
    ))
)
# The Fellner-Schall ratios take all penalty traces in one selected-inverse
# pass; they must match tracing each penalty on its own, serially or across
# workers.
sp <- exp(log_sp)
dimensions <- vapply(assemblies, `[[`, integer(1), 'dimension')
ranges <- split(seq_len(sum(dimensions)), rep(names(dimensions), dimensions))
reference <- numeric()
offset <- 0L
for (parameter in names(assemblies)) {
    count <- length(assemblies[[parameter]]$penalty_components)
    penalty_scores <- cdrgam:::.sparse_penalty_logdet_score(
        assemblies[[parameter]]$blocks, sp[offset + seq_len(count)], count
    )
    for (local_index in seq_len(count)) {
        derivative <- cdrgam:::.cdrgam_distributional_global_penalty(
            assemblies, ranges, parameter, local_index,
            sp[[offset + local_index]]
        )
        numerator <- penalty_scores[[local_index]] -
            cdrgam:::.sparse_logdet_score(solution$factor, derivative)
        quadratic <- as.numeric(Matrix::crossprod(
            solution$coefficients, derivative %*% solution$coefficients
        ))
        reference <- c(reference, numerator / quadratic)
    }
    offset <- offset + count
}
serial <- cdrgam:::.cdrgam_gaulss_efs_ratios(assemblies, solution, sp)
stopifnot(isTRUE(all.equal(serial, reference, tolerance=1e-10)))
if (.Platform$OS.type != 'windows') {
    parallel_ratios <- cdrgam:::.cdrgam_gaulss_efs_ratios(
        assemblies, solution, sp, workers=2L
    )
    stopifnot(isTRUE(all.equal(parallel_ratios, reference, tolerance=1e-10)))
}
cat('gaulss trace kernel checks passed\n')
