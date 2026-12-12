# Device selection for dense linear algebra.
#
# Dense kernels ask .cdr_device_select() where to run, passing their flop
# count and the bytes their operands need on the device. The policy is
# options(cdrgam.device=): "cpu" always uses the CPU, "cuda" requires a CUDA
# device through the torch package, and "auto" (the default) uses CUDA when
# torch sees a device, the operation is at least
# getOption("cdrgam.device_min_flops", 1e11) flops, and its operands fit in
# 90% of the device's free memory. Every decision is recorded, so fits can
# report which device ran each stage.

.cdr_device_state <- new.env(parent=emptyenv())

.cdr_device_option <- function(device=NULL) {
    device <- if (is.null(device)) getOption('cdrgam.device', 'auto') else device
    if (!is.character(device) || length(device) != 1L ||
            !(device %in% c('auto', 'cpu', 'cuda'))) {
        stop('cdrgam.device must be "auto", "cpu", or "cuda"')
    }
    device
}

# Whether torch is installed with its libraries and sees a CUDA device.
# The answer is cached for the session.
.cdr_cuda_available <- function() {
    if (!is.null(.cdr_device_state$cuda)) return(.cdr_device_state$cuda)
    # A CUDA build of torch fails to load its libraries on a node without
    # CUDA and prints why; the probe keeps that quiet.
    available <- FALSE
    probe <- function() suppressWarnings(suppressMessages(
        requireNamespace('torch', quietly=TRUE) && isTRUE(tryCatch(
            torch::torch_is_installed() && torch::cuda_is_available(),
            error=function(error) FALSE
        ))
    ))
    messages <- utils::capture.output(type='message', {
        printed <- utils::capture.output(available <- probe())
    })
    .cdr_device_state$cuda <- available
    available
}

# Free memory on the current CUDA device in bytes, or NA when unknown.
.cdr_cuda_free_bytes <- function() {
    visible <- strsplit(Sys.getenv('CUDA_VISIBLE_DEVICES', ''), ',')[[1L]]
    index <- if (length(visible) && nzchar(visible[[1L]])) visible[[1L]] else '0'
    output <- tryCatch(suppressWarnings(system2(
        'nvidia-smi',
        c('--query-gpu=memory.free', '--format=csv,noheader,nounits',
            '-i', index),
        stdout=TRUE, stderr=FALSE
    )), error=function(error) character())
    value <- suppressWarnings(as.numeric(output[1L]))
    if (length(value) != 1L || !is.finite(value)) return(NA_real_)
    value * 2^20
}

# The device for one operation: "cpu" or "cuda".
.cdr_device_select <- function(flops, bytes, device=NULL, stage=NULL) {
    requested <- .cdr_device_option(device)
    selected <- if (identical(requested, 'cpu')) 'cpu' else {
        available <- .cdr_cuda_available()
        if (identical(requested, 'cuda') && !available) {
            stop('cdrgam.device is "cuda", but torch sees no CUDA device')
        }
        if (!available) 'cpu' else if (identical(requested, 'cuda')) {
            'cuda'
        } else {
            free <- .cdr_cuda_free_bytes()
            large <- flops >= getOption('cdrgam.device_min_flops', 1e11)
            fits <- is.finite(free) && bytes <= 0.9 * free
            if (large && fits) 'cuda' else 'cpu'
        }
    }
    if (!is.null(stage)) .cdr_device_record(stage, selected)
    selected
}

.cdr_device_record <- function(stage, device) {
    record <- .cdr_device_state$record
    if (is.null(record)) record <- character()
    record[[stage]] <- device
    .cdr_device_state$record <- record
    invisible(device)
}

# The devices recorded since the last reset, named by stage.
.cdr_device_record_take <- function() {
    record <- .cdr_device_state$record
    .cdr_device_state$record <- NULL
    if (is.null(record)) character() else record
}

# A sparse matrix as a float64 COO tensor on `device`. R torch takes 1-based
# indices.
# Symmetric storage is expanded, since it holds one triangle.
.cdr_torch_sparse <- function(matrix, device) {
    matrix <- methods::as(methods::as(matrix, 'generalMatrix'),
        'CsparseMatrix')
    columns <- rep.int(seq_len(ncol(matrix)), diff(matrix@p))
    indices <- torch::torch_tensor(
        rbind(matrix@i + 1L, columns), dtype=torch::torch_long()
    )
    values <- torch::torch_tensor(as.numeric(matrix@x),
        dtype=torch::torch_float64())
    torch::torch_sparse_coo_tensor(indices, values, dim(matrix))$
        coalesce()$to(device=device)
}

# Bytes a COO tensor of `nonzeros` entries holds: two long indices and one
# double value per entry.
.cdr_torch_sparse_bytes <- function(nonzeros) 24 * nonzeros

# T[j, k] = tr(Z M_j Z M_k) for a symmetric dense Z and symmetric sparse
# M_k on CUDA. Over row blocks R, T accumulates the Gram of the blocks
# Z[R, ] M_j = (M_j Z[, R])' and M_k[R, ] Z = (M_k[, R])' Z. The M_k stay on
# the device when they fit in `budget_bytes` beside Z and the blocks;
# otherwise each block uploads them again.
.cdr_pair_traces_cuda <- function(Z, matrices, budget_bytes, block_rows=NULL) {
    device <- torch::torch_device('cuda')
    p <- nrow(Z)
    count <- length(matrices)
    matrices <- lapply(matrices, function(M) {
        methods::as(methods::as(M, 'generalMatrix'), 'CsparseMatrix')
    })
    nonzeros <- vapply(matrices, function(M) length(M@x), numeric(1))
    dense_bytes <- 8 * p^2
    resident_bytes <- .cdr_torch_sparse_bytes(sum(nonzeros))
    resident <- dense_bytes + resident_bytes <= 0.5 * budget_bytes
    held <- dense_bytes + if (resident) resident_bytes else {
        .cdr_torch_sparse_bytes(max(nonzeros))
    }
    if (is.null(block_rows)) {
        block_rows <- floor((budget_bytes - held) / (2 * count * p * 8 * 1.25))
    }
    block_rows <- as.integer(max(1L, min(p, block_rows)))
    if (block_rows < 16L && p > 16L) {
        stop('The GPU does not have enough free memory for the trace blocks')
    }
    Zt <- torch::torch_tensor(Z, dtype=torch::torch_float64(), device=device)
    full <- if (resident) lapply(matrices, .cdr_torch_sparse, device=device)
    traces <- torch::torch_zeros(count, count, dtype=torch::torch_float64(),
        device=device)
    for (start in seq.int(1L, p, by=block_rows)) {
        rows <- start:min(p, start + block_rows - 1L)
        width <- length(rows)
        left <- torch::torch_empty(count, width * p,
            dtype=torch::torch_float64(), device=device)
        right <- torch::torch_empty_like(left)
        columns <- Zt[, rows]
        for (k in seq_len(count)) {
            M <- if (resident) full[[k]] else {
                .cdr_torch_sparse(matrices[[k]], device)
            }
            # (M Z[, R])' is Z[R, ] M; flattening its transpose row-major
            # matches the row-major flattening of M[R, ] Z below.
            left[k, ] <- torch::torch_mm(M, columns)$t()$contiguous()$
                reshape(-1L)
            slice <- .cdr_torch_sparse(
                Matrix::t(matrices[[k]][, rows, drop=FALSE]), device
            )
            right[k, ] <- torch::torch_mm(slice, Zt)$reshape(-1L)
        }
        traces$add_(torch::torch_mm(left, right$t()))
        rm(left, right, columns)
    }
    output <- as.matrix(traces$cpu())
    rm(traces, Zt, full)
    gc()
    torch::cuda_empty_cache()
    list(traces=(output + t(output)) / 2, block_rows=block_rows,
        resident=resident)
}
