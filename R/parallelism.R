.cdrgam_positive_integer <- function(value, field) {
    if (length(value) != 1L || !is.numeric(value) || !is.finite(value) ||
            value < 1 || value != as.integer(value)) {
        stop(field, ' must be a positive integer')
    }
    as.integer(value)
}

.cdrgam_available_cores <- function(value=NULL) {
    if (!is.null(value)) {
        return(.cdrgam_positive_integer(value, 'sparse_control$cores'))
    }
    detected <- suppressWarnings(parallelly::availableCores(omit=0L))
    if (!length(detected) || !is.finite(detected[[1L]]) ||
            detected[[1L]] < 1) return(1L)
    as.integer(detected[[1L]])
}

.cdrgam_parallel_plan <- function(cores, tasks, workers=NULL) {
    cores <- .cdrgam_positive_integer(cores, 'core budget')
    tasks <- .cdrgam_positive_integer(tasks, 'parallel task count')
    forked <- .Platform$OS.type != 'windows'
    requested_workers <- if (is.null(workers)) {
        if (forked) min(cores, tasks) else 1L
    } else {
        .cdrgam_positive_integer(workers, 'parallel worker count')
    }
    resolved_workers <- min(requested_workers, cores, tasks)
    if (!forked) resolved_workers <- 1L
    list(
        cores=cores,
        workers=resolved_workers,
        blas_threads=max(1L, cores %/% resolved_workers),
        forked=forked,
        worker_source=if (is.null(workers)) 'automatic' else 'explicit'
    )
}

.cdrgam_score_parallel_plan <- function(cores, tasks, workers=NULL) {
    automatic <- is.null(workers)
    if (automatic) {
        workers <- max(1L, floor(sqrt(as.double(cores))))
    }
    plan <- .cdrgam_parallel_plan(cores, tasks, workers)
    plan$worker_source <- if (automatic) 'automatic' else 'explicit'
    plan
}

# Memory that forked workers actually cost, measured in the workers and kept
# per kind of parallel task. A forked worker shares its parent's pages until
# it writes to them, so the operating system, and a Slurm memory limit,
# charges it only for its private pages: what it allocates and what it
# copies on write. Plans charge a worker 1.5 times the largest private size
# measured for that task, and at least its estimated own allocation, which
# replaces the conservative estimate once a measurement exists.
.cdrgam_worker_memory <- new.env(parent=emptyenv())

# Private resident bytes of the calling process, or NA where
# /proc/self/smaps_rollup is unavailable.
.cdrgam_private_bytes <- function() {
    path <- '/proc/self/smaps_rollup'
    lines <- tryCatch(readLines(path, warn=FALSE), error=function(error) NULL)
    if (is.null(lines)) return(NA_real_)
    lines <- grep('^Private_(Clean|Dirty):', lines, value=TRUE)
    if (!length(lines)) return(NA_real_)
    1024 * sum(as.numeric(sub('^[^:]+: *([0-9]+) kB.*$', '\\1', lines)))
}

.cdrgam_record_worker_bytes <- function(label, bytes) {
    bytes <- bytes[is.finite(bytes)]
    if (is.null(label) || !length(bytes)) return(invisible(NULL))
    previous <- .cdrgam_worker_memory[[label]]
    current <- max(bytes, if (is.null(previous)) 0 else previous)
    assign(label, current, envir=.cdrgam_worker_memory)
    invisible(current)
}

.cdrgam_measured_worker_bytes <- function(label) {
    if (is.null(label)) return(NA_real_)
    value <- .cdrgam_worker_memory[[label]]
    if (is.null(value) || !is.finite(value) || value <= 0) NA_real_ else value
}

# parallel::mclapply over forked workers that also returns each worker's
# private memory and records the largest under `label`. Elements that fail
# are returned as mclapply returns them.
#
# Each worker runs a minor garbage collection after every element. A forked
# worker inherits its parent's collection threshold, which R raises after a
# process allocates heavily, so without it a worker can keep the garbage of
# several elements. On a gaulss system with 2,522 coefficients, the second
# exact outer Hessian of a fit raised each likelihood-derivative worker from
# 3 GB to 12 GB, and the job from 32 GB to 104 GB, because the first
# Hessian's trace matrices had raised the parent's threshold. A minor
# collection visits only objects the worker allocated, so it does not copy
# the parent's pages as a full collection would.
.cdrgam_forked_lapply <- function(X, FUN, mc.cores, label=NULL,
        mc.preschedule=TRUE, mc.set.seed=FALSE) {
    output <- parallel::mclapply(
        X,
        function(element) {
            value <- FUN(element)
            gc(verbose=FALSE, full=FALSE)
            list(value=value, private_bytes=.cdrgam_private_bytes())
        },
        mc.cores=mc.cores,
        mc.preschedule=mc.preschedule,
        mc.set.seed=mc.set.seed
    )
    measured <- vapply(output, function(part) {
        if (is.list(part) && is.numeric(part$private_bytes)) {
            part$private_bytes
        } else NA_real_
    }, numeric(1))
    .cdrgam_record_worker_bytes(label, measured)
    lapply(output, function(part) {
        if (is.list(part) && identical(names(part), c('value', 'private_bytes'))) {
            part$value
        } else part
    })
}

# Limits parallel workers so that their memory fits the available budget.
# Workers are forked copies of the calling process; once a child's garbage
# collector writes to inherited objects, the operating system copies those
# pages. R's collector sets a mark bit in every live object it visits, so one
# full collection in a child can copy nearly all of its parent. Until a
# worker of the same `label` has been measured, each worker is therefore
# charged `per_worker_bytes`, the memory it allocates itself, plus
# `fork_fraction` of the parent's resident memory `parent_bytes`. After a
# measurement, it is charged 1.5 times the measured private memory, and at
# least `per_worker_bytes`.
.cdrgam_memory_parallel_plan <- function(
        cores, tasks, workers=NULL, per_worker_bytes,
        memory_fraction=0.5, reserve_bytes=512 * 1024^2,
        memory=.cdrgam_memory_availability(),
        parent_bytes=.cdrgam_proc_memory('VmRSS'),
        fork_fraction=1, label=NULL
) {
    plan <- .cdrgam_parallel_plan(cores, tasks, workers)
    requested_workers <- plan$workers
    if (length(per_worker_bytes) != 1L || !is.numeric(per_worker_bytes) ||
            !is.finite(per_worker_bytes) || per_worker_bytes <= 0) {
        stop('per_worker_bytes must be one positive finite number')
    }
    if (length(memory_fraction) != 1L || !is.numeric(memory_fraction) ||
            !is.finite(memory_fraction) || memory_fraction <= 0 ||
            memory_fraction > 1) {
        stop('memory_fraction must lie in (0, 1]')
    }
    if (length(reserve_bytes) != 1L || !is.numeric(reserve_bytes) ||
            !is.finite(reserve_bytes) || reserve_bytes < 0) {
        stop('reserve_bytes must be one nonnegative finite number')
    }
    available <- memory$available_bytes
    budget <- if (is.finite(available)) {
        max(0, min(memory_fraction * available, available - reserve_bytes))
    } else NA_real_
    if (length(fork_fraction) != 1L || !is.numeric(fork_fraction) ||
            !is.finite(fork_fraction) || fork_fraction < 0) {
        stop('fork_fraction must be one nonnegative finite number')
    }
    inherited_bytes <- if (length(parent_bytes) == 1L &&
            is.numeric(parent_bytes) && is.finite(parent_bytes) &&
            parent_bytes > 0) {
        fork_fraction * parent_bytes
    } else 0
    measured_bytes <- .cdrgam_measured_worker_bytes(label)
    charged_bytes <- if (is.finite(measured_bytes)) {
        inherited_bytes <- 0
        max(1.5 * measured_bytes, per_worker_bytes)
    } else per_worker_bytes + inherited_bytes
    memory_workers <- if (is.finite(budget)) {
        max(1L, floor(budget / charged_bytes))
    } else plan$workers
    resolved_workers <- min(plan$workers, memory_workers)
    plan$workers <- as.integer(resolved_workers)
    plan$blas_threads <- max(1L, plan$cores %/% plan$workers)
    plan$requested_workers <- as.integer(requested_workers)
    plan$per_worker_bytes <- as.numeric(per_worker_bytes)
    plan$inherited_worker_bytes <- as.numeric(inherited_bytes)
    plan$charged_worker_bytes <- as.numeric(charged_bytes)
    plan$measured_worker_bytes <- as.numeric(measured_bytes)
    plan$worker_bytes_source <- if (is.finite(measured_bytes)) {
        'measured'
    } else 'estimated'
    plan$memory_workers <- as.integer(memory_workers)
    plan$memory_limited <- plan$workers < requested_workers
    plan$memory_fraction <- memory_fraction
    plan$memory_reserve_bytes <- reserve_bytes
    plan$memory_budget_bytes <- budget
    plan$memory_source <- memory$source
    plan$memory_available_bytes <- available
    plan
}

.cdrgam_sparse_worker_bytes <- function(
        system, factor, transient_bytes=0
) {
    system_nonzeros <- as.double(Matrix::nnzero(system))
    factor_nonzeros <- as.double(.cdr_factor_nonzeros(factor))
    if (length(transient_bytes) != 1L || !is.numeric(transient_bytes) ||
            !is.finite(transient_bytes) || transient_bytes < 0) {
        stop('transient_bytes must be one nonnegative finite number')
    }
    max(
        1,
        48 * system_nonzeros + 64 * factor_nonzeros + transient_bytes
    )
}

.cdrgam_sparse_score_batch_plan <- function(
        task_count, workers, derivative_bytes, batch_size=NULL,
        memory_fraction=0.55
) {
    task_count <- .cdrgam_positive_integer(task_count, 'score task count')
    workers <- min(
        .cdrgam_positive_integer(workers, 'score worker count'),
        task_count
    )
    maximum_batch <- task_count
    derivative_bytes <- max(1, as.double(derivative_bytes))
    if (length(memory_fraction) != 1L || !is.numeric(memory_fraction) ||
            !is.finite(memory_fraction) || memory_fraction <= 0 ||
            memory_fraction > 1) {
        stop('score batch memory_fraction must lie in (0, 1]')
    }
    memory <- .cdrgam_memory_availability()
    memory_batch <- if (is.finite(memory$available_bytes)) {
        max(1L, floor(
            memory_fraction * memory$available_bytes / derivative_bytes
        ))
    } else 1L
    resolved_batch_size <- if (is.null(batch_size)) {
        min(maximum_batch, memory_batch)
    } else {
        min(maximum_batch, .cdrgam_positive_integer(
            batch_size, 'sparse_control$score_batch_size'
        ))
    }
    groups <- split(
        seq_len(task_count),
        ceiling(seq_len(task_count) / resolved_batch_size)
    )
    list(
        workers=min(workers, task_count),
        groups=groups,
        batch_size=resolved_batch_size,
        derivative_bytes=derivative_bytes,
        memory_fraction=memory_fraction,
        memory=memory
    )
}

.cdrgam_sparse_trace_chunk_size <- function(
        dimension, workers, memory=.cdrgam_memory_availability()
) {
    dimension <- .cdrgam_positive_integer(dimension, 'trace dimension')
    workers <- .cdrgam_positive_integer(workers, 'trace worker count')
    if (!is.finite(memory$available_bytes)) return(256L)
    candidate <- floor(
        0.1 * memory$available_bytes / (16 * dimension * workers)
    )
    candidate <- min(1024L, max(64L, as.integer(candidate)))
    as.integer(2^floor(log(candidate, base=2)))
}

.cdrgam_blas_threads <- function() {
    value <- suppressWarnings(RhpcBLASctl::blas_get_num_procs())
    if (!length(value) || !is.finite(value[[1L]]) || value[[1L]] < 1) {
        return(1L)
    }
    as.integer(value[[1L]])
}

.cdrgam_with_blas_threads <- function(threads, code) {
    threads <- .cdrgam_positive_integer(threads, 'BLAS thread count')
    previous <- .cdrgam_blas_threads()
    on.exit(RhpcBLASctl::blas_set_num_threads(previous), add=TRUE)
    RhpcBLASctl::blas_set_num_threads(threads)
    force(code)
}
