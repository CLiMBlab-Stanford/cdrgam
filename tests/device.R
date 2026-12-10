library(cdrgam)

# Device policy: an invalid option stops, "cpu" is always honored, and
# "auto" uses the CPU when torch sees no CUDA device or the operation is
# small.
select <- cdrgam:::.cdr_device_select
stopifnot(inherits(tryCatch(select(1, 1, device='gpu'), error=identity),
    'error'))
stopifnot(identical(select(1e15, 1, device='cpu'), 'cpu'))
cuda <- cdrgam:::.cdr_cuda_available()
if (!cuda) {
    stopifnot(identical(select(1e15, 1, device='auto'), 'cpu'))
    stopifnot(inherits(tryCatch(select(1e15, 1, device='cuda'),
        error=identity), 'error'))
} else {
    stopifnot(identical(select(1, 1, device='auto'), 'cpu'))
}
invisible(select(1, 1, device='cpu', stage='probe'))
stopifnot(identical(cdrgam:::.cdr_device_record_take()[['probe']], 'cpu'))

if (cuda) {
    # The CUDA trace kernel matches the CPU outer Hessian.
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
    sp <- unlist(lapply(assemblies, cdrgam:::.cdrgam_sparse_initial_sp),
        use.names=FALSE)
    solution <- cdrgam:::.cdrgam_gaulss_sparse_fixed(
        assemblies, sp, cdrgam:::.cdrgam_gaulss_b(family),
        tolerance=1e-10, relative_tolerance=1e-14, maxit=500L,
        algorithm='joint'
    )
    hessian <- function(device) cdrgam:::.cdrgam_gaulss_outer_hessian(
        assemblies, solution, sp, family, trace_method='blocked',
        device=device
    )
    cpu <- hessian('cpu')
    gpu <- hessian('cuda')
    stopifnot(identical(attr(gpu, 'trace_method'), 'cuda'))
    difference <- max(abs(gpu - cpu)) / max(abs(cpu))
    cat('CUDA outer Hessian relative difference:', format(difference), '\n')
    stopifnot(difference < 1e-10)
    # Under "auto", dense CPU traces that fit in memory are kept, and the
    # GPU replaces only the blocked path.
    auto <- function(trace_method, memory_bytes) {
        attr(cdrgam:::.cdrgam_gaulss_outer_hessian(
            assemblies, solution, sp, family, trace_method=trace_method,
            device='auto', memory_bytes=memory_bytes
        ), 'trace_method')
    }
    stopifnot(identical(auto('auto', 1e12), 'dense'))
    stopifnot(identical(auto('blocked', 1e12), 'blocked') ||
        identical(auto('blocked', 1e12), 'cuda'))
}

cat('device checks passed\n')
