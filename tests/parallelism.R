library(cdrgam)

positive_integer <- cdrgam:::.cdrgam_positive_integer
available_cores <- cdrgam:::.cdrgam_available_cores
parallel_plan <- cdrgam:::.cdrgam_parallel_plan
score_parallel_plan <- cdrgam:::.cdrgam_score_parallel_plan
memory_parallel_plan <- cdrgam:::.cdrgam_memory_parallel_plan
batch_plan <- cdrgam:::.cdrgam_sparse_score_batch_plan
trace_chunk_size <- cdrgam:::.cdrgam_sparse_trace_chunk_size
with_blas_threads <- cdrgam:::.cdrgam_with_blas_threads
blas_threads <- cdrgam:::.cdrgam_blas_threads

stopifnot(
    identical(positive_integer(3, 'test value'), 3L),
    identical(available_cores(5), 5L),
    available_cores() >= 1L
)

batched <- batch_plan(10L, 4L, derivative_bytes=1024, batch_size=3L)
single_batch <- batch_plan(10L, 4L, derivative_bytes=1024, batch_size=10L)
bounded_trace_chunk <- trace_chunk_size(
    1000L, 2L,
    memory=list(available_bytes=64 * 1024^2)
)
automatic_score <- score_parallel_plan(8L, 40L)
memory_limited <- memory_parallel_plan(
    8L, 8L,
    per_worker_bytes=2 * 1024^3,
    memory_fraction=1,
    reserve_bytes=0,
    memory=list(source='synthetic', available_bytes=5 * 1024^3),
    parent_bytes=0
)
# A large parent process is charged to each forked worker: a 6 GiB parent
# adds 6 GiB per worker, so only one worker fits in 5 GiB.
large_parent <- memory_parallel_plan(
    8L, 8L,
    per_worker_bytes=2 * 1024^3,
    memory_fraction=1,
    reserve_bytes=0,
    memory=list(source='synthetic', available_bytes=5 * 1024^3),
    parent_bytes=6 * 1024^3
)
stopifnot(
    large_parent$workers == 1L,
    large_parent$charged_worker_bytes == 8 * 1024^3,
    large_parent$inherited_worker_bytes == 6 * 1024^3
)
stopifnot(
    batched$workers == 4L,
    single_batch$workers == 4L,
    length(single_batch$groups) == 1L,
    identical(unname(lengths(batched$groups)), c(3L, 3L, 3L, 1L)),
    batched$batch_size == 3L,
    batched$derivative_bytes == 1024,
    bounded_trace_chunk >= 64L,
    bounded_trace_chunk <= 1024L,
    log(bounded_trace_chunk, base=2) %% 1 == 0,
    automatic_score$workers == if (.Platform$OS.type == 'windows') 1L else 2L,
    automatic_score$blas_threads == if (
        .Platform$OS.type == 'windows'
    ) 8L else 4L,
    identical(automatic_score$worker_source, 'automatic'),
    memory_limited$workers == if (.Platform$OS.type == 'windows') 1L else 2L,
    memory_limited$blas_threads == if (
        .Platform$OS.type == 'windows'
    ) 8L else 4L,
    identical(
        memory_limited$memory_limited,
        .Platform$OS.type != 'windows'
    ),
    identical(memory_limited$memory_source, 'synthetic')
)

many_tasks <- parallel_plan(8L, 40L)
few_tasks <- parallel_plan(8L, 2L)
explicit <- parallel_plan(8L, 40L, 2L)
if (.Platform$OS.type == 'windows') {
    stopifnot(
        many_tasks$workers == 1L,
        many_tasks$blas_threads == 8L,
        few_tasks$workers == 1L,
        few_tasks$blas_threads == 8L
    )
} else {
    stopifnot(
        many_tasks$workers == 8L,
        many_tasks$blas_threads == 1L,
        few_tasks$workers == 2L,
        few_tasks$blas_threads == 4L,
        explicit$workers == 2L,
        explicit$blas_threads == 4L
    )
}
stopifnot(
    many_tasks$workers * many_tasks$blas_threads <= many_tasks$cores,
    few_tasks$workers * few_tasks$blas_threads <= few_tasks$cores,
    identical(explicit$worker_source, 'explicit')
)

initial_threads <- blas_threads()
observed_threads <- with_blas_threads(1L, blas_threads())
stopifnot(observed_threads == 1L, blas_threads() == initial_threads)

if (.Platform$OS.type != 'windows') {
    fork_plan <- parallel_plan(4L, 2L)
    worker_threads <- with_blas_threads(
        fork_plan$blas_threads,
        unlist(parallel::mclapply(
            seq_len(fork_plan$workers),
            function(index) cdrgam:::.cdrgam_blas_threads(),
            mc.cores=fork_plan$workers,
            mc.set.seed=FALSE
        ))
    )
    stopifnot(
        if (identical(Sys.info()[['sysname']], 'Darwin')) {
            all(is.finite(worker_threads) & worker_threads >= 1L)
        } else all(worker_threads == fork_plan$blas_threads),
        blas_threads() == initial_threads
    )
}

cat('Parallel phase-planning checks passed.\n')

# Peak growth is measured where Linux allows resetting the peak counter.
growth <- cdrgam:::.cdrgam_measure_peak_growth({
    block <- numeric(64 * 1024^2 / 8) + 1
    sum(block)
})
stopifnot(growth$value == 64 * 1024^2 / 8)
if (is.finite(growth$bytes)) stopifnot(growth$bytes >= 32 * 1024^2)

# A measured worker is charged 1.5 times its private memory instead of the
# parent's resident memory, and never less than its estimated allocation.
local({
    memory <- cdrgam:::.cdrgam_worker_memory
    on.exit(rm(list=ls(memory), envir=memory))
    synthetic <- list(source='synthetic', available_bytes=20 * 1024^3)
    plan <- function(per_worker) memory_parallel_plan(
        8L, 8L, per_worker_bytes=per_worker, memory_fraction=1,
        reserve_bytes=0, memory=synthetic, parent_bytes=16 * 1024^3,
        label='test_task'
    )
    forked <- .Platform$OS.type != 'windows'
    estimated <- plan(1024^2)
    stopifnot(estimated$workers == 1L,
        identical(estimated$worker_bytes_source, 'estimated'))
    cdrgam:::.cdrgam_record_worker_bytes('test_task', c(2 * 1024^3, NA))
    cdrgam:::.cdrgam_record_worker_bytes('test_task', 1024^3)
    stopifnot(cdrgam:::.cdrgam_measured_worker_bytes('test_task') == 2 * 1024^3)
    measured <- plan(1024^2)
    floored <- plan(5 * 1024^3)
    # Windows has no forked workers, so every plan there has one worker.
    stopifnot(
        identical(measured$worker_bytes_source, 'measured'),
        measured$charged_worker_bytes == 3 * 1024^3,
        measured$memory_workers == 6L,
        measured$workers == if (forked) 6L else 1L,
        floored$charged_worker_bytes == 5 * 1024^3,
        floored$workers == if (forked) 4L else 1L
    )
    if (forked) {
        parts <- cdrgam:::.cdrgam_forked_lapply(
            1:4, function(i) i^2, mc.cores=2L, label='test_forked'
        )
        stopifnot(identical(parts, as.list((1:4)^2)))
        if (file.exists('/proc/self/smaps_rollup')) {
            stopifnot(cdrgam:::.cdrgam_measured_worker_bytes('test_forked') > 0)
        }
    }
})
