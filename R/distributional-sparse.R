.cdrgam_distributional_sparse_setup <- function(design, sparse_control, ...) {
    .fit_sparse_gaussian(
        design=design,
        family=stats::gaussian(),
        method='REML',
        trace=FALSE,
        sparse_control=sparse_control[intersect(
            names(sparse_control), c('crossprod_chunk_size', 'supernodal')
        )],
        setup_only=TRUE,
        ...
    )
}

.cdrgam_distributional_component_signature <- function(component) {
    if (inherits(component, 'cdrgam_sparse_grouped_component')) {
        return(list(
            grouped=TRUE,
            dimension=c(
                .sparse_component_nrow(component),
                .sparse_component_ncol(component)
            ),
            values=.solver_numeric_signature(component$base),
            groups=.solver_numeric_signature(component$group_index)
        ))
    }
    values <- if (methods::is(component, 'sparseMatrix')) {
        methods::slot(component, 'x')
    } else component
    list(
        grouped=FALSE,
        dimension=dim(component),
        nonzeros=as.numeric(Matrix::nnzero(component)),
        values=.solver_numeric_signature(values)
    )
}

.cdrgam_distributional_checkpoint_signature <- function(
        design, assemblies, family, control
) {
    parameter_signature <- Map(function(parameter_design, assembly) {
        list(
            formula=paste(deparse(parameter_design$effective_formula),
                collapse=''),
            observations=as.integer(assembly$observation_count),
            dimension=as.integer(assembly$dimension),
            coefficient_names=as.character(assembly$coefficient_names),
            smoothing_parameters=as.character(assembly$sp_names),
            response=.solver_numeric_signature(assembly$setup$y),
            weights=.solver_numeric_signature(assembly$setup$w),
            offset=.solver_numeric_signature(assembly$setup$offset),
            design=lapply(
                assembly$matrices,
                .cdrgam_distributional_component_signature
            ),
            penalties=lapply(assembly$penalty_components, function(penalty) {
                list(
                    dimension=dim(penalty),
                    nonzeros=as.numeric(Matrix::nnzero(penalty)),
                    values=.solver_numeric_signature(methods::slot(
                        penalty, 'x'
                    ))
                )
            })
        )
    }, design$parameters, assemblies)
    names(parameter_signature) <- names(assemblies)
    family_links <- if (is.null(family$linfo)) {
        family$link
    } else vapply(family$linfo, function(link) {
        if (!is.null(link$link)) link$link else link$name
    }, character(1))
    optimizer_signature <- list(
        gradient=control$gradient_method,
        gradient_probes=control$gradient_probes,
        optimizer_maxit=control$optimizer_maxit,
        optimizer_gradient_tolerance=
            control$optimizer_gradient_tolerance,
        optimizer_relative_tolerance=
            control$optimizer_relative_tolerance,
        inner_tolerance=control$inner_tolerance,
        inner_relative_tolerance=control$inner_relative_tolerance,
        inner_maxit=control$inner_maxit,
        lower=-25,
        upper=25
    )
    # Keep the historical default signature stable so parameter-only
    # checkpoints written before trust refinement can still be resumed.
    if (!identical(as.numeric(control$optimizer_trust_radius), 2)) {
        optimizer_signature$optimizer_trust_radius <-
            control$optimizer_trust_radius
    }
    default_adaptive_maxit <- if (identical(control$inner_maxit, 200L)) {
        600L
    } else control$inner_maxit
    if (!identical(control$inner_adaptive_maxit, default_adaptive_maxit)) {
        optimizer_signature$inner_adaptive_maxit <-
            control$inner_adaptive_maxit
    }
    # The expected-information criterion differs from the observed one, so
    # its checkpoints are not interchangeable. Only "expected" is recorded,
    # so that checkpoints written before 0.6.7, which used the observed
    # form, keep their signatures and still resume under "observed".
    if (identical(control$laplace_hessian, 'expected')) {
        optimizer_signature$laplace_hessian <- 'expected'
    }
    if (identical(control$inner_algorithm, 'schur')) {
        optimizer_signature$inner_algorithm <- 'schur'
        optimizer_signature$inner_schur_rank <- control$inner_schur_rank
    }
    if (identical(control$criterion, 'QNCV')) {
        optimizer_signature$criterion <- 'QNCV'
        optimizer_signature$gamma <- control$gamma
        optimizer_signature$qncv_batch_size <- control$qncv_batch_size
    }
    list(
        version=1L,
        backend='distributional-sparse',
        family=family$family,
        links=family_links,
        parameters=parameter_signature,
        optimizer=optimizer_signature
    )
}

.cdrgam_sparse_penalty <- function(assembly, sp) {
    penalty <- Matrix::Matrix(
        0, assembly$dimension, assembly$dimension, sparse=TRUE
    )
    for (i in seq_along(sp)) {
        penalty <- penalty + sp[[i]] * assembly$penalty_components[[i]]
    }
    Matrix::forceSymmetric(penalty, uplo='U')
}

# Factors `system + shift * I` with CHOLMOD and returns a CHMfactor, or NULL
# when the matrix is not positive definite. `supernodal` may be NA, which
# lets CHOLMOD choose; a `previous` factor keeps its own type. Matrix::Cholesky and
# Matrix::update leak the partial factor when they stop on such a matrix
# (Matrix 1.7-6 to 1.7-8), and the gaulss damping ladder fails routinely, so
# a solve grew by gigabytes; the C routine frees it instead. A `previous`
# factor of a matrix with the same pattern supplies the ordering and
# symbolic analysis.
.cdrgam_cholmod_factor <- function(system, supernodal, shift=0,
        previous=NULL) {
    if (!methods::is(system, 'dsCMatrix')) {
        system <- methods::as(
            methods::as(Matrix::forceSymmetric(system), 'CsparseMatrix'),
            'dMatrix'
        )
    }
    .Call(cdrgam_cholmod_factor, system, as.logical(supernodal),
        as.numeric(shift), previous)
}

.cdrgam_sparse_factor <- function(system, supernodal, previous=NULL,
        shift=0) {
    factor <- if (!is.null(previous)) tryCatch(
        .cdrgam_cholmod_factor(system, supernodal, shift, previous),
        error=function(error) NULL
    )
    if (is.null(factor)) {
        factor <- .cdrgam_cholmod_factor(system, supernodal, shift)
    }
    if (is.null(factor)) stop('The system is not positive definite')
    factor
}

.cdrgam_gaulss_step_factor <- function(system, supernodal, previous=NULL) {
    attempt <- function(candidate, prior=NULL) tryCatch(
        withCallingHandlers(
            .cdrgam_sparse_factor(candidate, supernodal, prior),
            warning=function(warning) stop(conditionMessage(warning))
        ),
        error=function(error) NULL
    )
    factor <- attempt(system, previous)
    if (is.null(factor) && !is.null(previous)) factor <- attempt(system)
    if (!is.null(factor)) return(list(factor=factor, damping=0))
    diagonal_scale <- max(abs(Matrix::diag(system)), 1)
    for (relative in c(
            1e-10, 1e-8, 1e-6, 1e-4, 1e-2, 1e-1, 1, 10
        )) {
        damping <- relative * diagonal_scale
        factor <- tryCatch(
            .cdrgam_sparse_factor(system, supernodal, shift=damping),
            error=function(error) NULL
        )
        if (!is.null(factor)) {
            return(list(factor=factor, damping=damping))
        }
    }
    stop('Could not factor a damped gaulss Fisher-scoring system')
}

.cdrgam_distributional_sparse_predictor <- function(
        assembly, coefficients, offset
) {
    .cdrgam_sparse_linear_predictor(
        assembly,
        coefficients,
        offset,
        assembly$crossprod_chunk_size
    )
}

.cdrgam_distributional_sparse_predictor_batch <- function(
        assembly, coefficients
) {
    coefficients <- as.matrix(coefficients)
    output <- matrix(
        0, nrow=assembly$observation_count, ncol=ncol(coefficients)
    )
    chunk_size <- min(
        assembly$crossprod_chunk_size, assembly$observation_count
    )
    for (start in seq.int(1L, assembly$observation_count, by=chunk_size)) {
        rows <- start:min(
            assembly$observation_count, start + chunk_size - 1L
        )
        output[rows, ] <- as.matrix(
            .cdrgam_sparse_design_chunk(assembly, rows) %*% coefficients
        )
    }
    output
}

.cdrgam_distributional_cache_designs <- function(assemblies) {
    observation_count <- assemblies$location$observation_count
    sample_count <- min(
        observation_count,
        assemblies$location$crossprod_chunk_size,
        assemblies$scale$crossprod_chunk_size
    )
    sample_rows <- seq_len(sample_count)
    sample <- lapply(assemblies, function(assembly) {
        .cdrgam_sparse_design_chunk(assembly, sample_rows)
    })
    # The cache holds each design and its column split for the moment
    # kernel, whose dense block repeats the dense columns as a base matrix.
    # Row groups store the sparse columns again as dense blocks, which take
    # at most about as much memory as the sparse chunk itself. With several
    # moment workers, the kept row-range splits hold one more copy of the
    # split and its groups, so the projection counts the cache twice.
    projected_bytes <- 2 * sum(vapply(sample, function(chunk) {
        2 * utils::object.size(chunk) + utils::object.size(
            .sparse_column_split(chunk)$dense_block
        )
    }, numeric(1))) * observation_count / sample_count
    # The cache replaces rebuilding every design chunk in every moments pass,
    # which on large designs costs about 20 times as long as a cached pass.
    # The projection already overstates the cache, so a quarter of available
    # memory leaves room for the factor, traces, and workers.
    memory <- .cdrgam_memory_availability()
    enabled <- is.finite(memory$available_bytes) &&
        1.25 * projected_bytes <= 0.25 * memory$available_bytes
    if (enabled) {
        assemblies <- lapply(assemblies, function(assembly) {
            assembly$cached_design <- .cdrgam_sparse_design_chunk(
                assembly, seq_len(assembly$observation_count)
            )
            assembly$cached_split <- .sparse_column_split(
                assembly$cached_design, row_groups=TRUE
            )
            assembly$split_store <- new.env(parent=emptyenv())
            assembly
        })
    }
    bytes <- if (enabled) sum(vapply(assemblies, function(assembly) {
        utils::object.size(assembly$cached_design) +
            utils::object.size(assembly$cached_split$dense_block) +
            utils::object.size(assembly$cached_split$groups)
    }, numeric(1))) else 0
    list(
        assemblies=assemblies,
        enabled=enabled,
        bytes=bytes,
        projected_bytes=projected_bytes,
        memory_source=memory$source,
        memory_available_bytes=memory$available_bytes
    )
}

.cdrgam_gaulss_sparse_moments <- function(
        assemblies, coefficients, sigma, q, residual, weights,
        include_observed=FALSE, include_cross=include_observed,
        include_information=TRUE,
        workers=1L, blas_threads=1L,
        parameters=c('location', 'scale')
) {
    parameters <- match.arg(
        parameters, c('location', 'scale'), several.ok=TRUE
    )
    if (isTRUE(include_observed) && length(parameters) != 2L) {
        stop('Observed gaulss moments require location and scale')
    }
    if (isTRUE(include_observed) && !isTRUE(include_information)) {
        stop('Observed gaulss moments require information matrices')
    }
    use_location <- 'location' %in% parameters
    use_scale <- 'scale' %in% parameters
    location <- assemblies$location
    scale <- assemblies$scale
    chunk_sizes <- c(
        if (use_location) location$crossprod_chunk_size,
        if (use_scale) scale$crossprod_chunk_size
    )
    chunk_size <- min(chunk_sizes)
    starts <- seq.int(1L, location$observation_count, by=chunk_size)
    workers <- min(
        .cdrgam_positive_integer(workers, 'gaulss moment worker count'),
        length(starts)
    )
    # Cached designs carry a column split, so each information product reuses
    # the dense block instead of rebuilding it from the sparse design.
    # Row-range splits are built once, before workers fork, and kept on the
    # assembly's split store for later iterations.
    information_design <- function(assembly, X, rows) {
        split <- assembly$cached_split
        if (is.null(split)) return(X)
        if (length(rows) == split$rows &&
                identical(rows, seq_len(split$rows))) {
            return(split)
        }
        store <- assembly$split_store
        key <- paste(rows[[1L]], rows[[length(rows)]], length(rows))
        if (is.environment(store) && !is.null(store[[key]])) {
            return(store[[key]])
        }
        part <- .sparse_column_split_rows(split, rows)
        if (is.environment(store)) assign(key, part, envir=store)
        part
    }
    gradient_part <- function(assembly, X, rows, score) {
        if (is.null(assembly$cached_split)) {
            return(as.numeric(Matrix::crossprod(X, score)))
        }
        .sparse_split_vector_crossprod(
            information_design(assembly, NULL, rows), score
        )
    }
    evaluate <- function(local_batches) {
        location_gradient <- if (use_location) numeric(location$dimension)
        scale_gradient <- if (use_scale) numeric(scale$dimension)
        location_sum <- .sparse_pairwise_sum()
        scale_sum <- .sparse_pairwise_sum()
        cross_sum <- .sparse_pairwise_sum()
        for (rows in local_batches) {
        X_location <- if (use_location && is.null(location$cached_split)) {
            .cdrgam_sparse_design_chunk(location, rows)
        }
        X_scale <- if (use_scale && is.null(scale$cached_split)) {
            .cdrgam_sparse_design_chunk(scale, rows)
        }
        sigma_rows <- sigma[rows]
        q_rows <- q[rows]
        residual_rows <- residual[rows]
        weight_rows <- weights[rows]
        if (use_location) {
            location_score <- weight_rows * (-residual_rows / sigma_rows^2)
            location_gradient <- location_gradient +
                gradient_part(location, X_location, rows, location_score)
            if (isTRUE(include_information)) {
                location_part <- .sparse_chunk_crossprod(
                    information_design(location, X_location, rows),
                    weights=weight_rows / sigma_rows^2
                )
                location_sum$add(location_part)
            }
        }
        if (use_scale) {
            scale_score <- weight_rows * q_rows * (
                1 / sigma_rows - residual_rows^2 / sigma_rows^3
            )
            scale_gradient <- scale_gradient +
                gradient_part(scale, X_scale, rows, scale_score)
            if (isTRUE(include_information)) {
                scale_part <- if (isTRUE(include_observed)) {
                    scale_weight <- weight_rows * (
                        q_rows * (
                            1 / sigma_rows - residual_rows^2 / sigma_rows^3
                        ) +
                            q_rows^2 * (
                                -1 / sigma_rows^2 +
                                    3 * residual_rows^2 / sigma_rows^4
                            )
                    )
                    .sparse_chunk_crossprod(
                        information_design(scale, X_scale, rows),
                        weights=scale_weight
                    )
                } else {
                    .sparse_chunk_crossprod(
                        information_design(scale, X_scale, rows),
                        weights=weight_rows * 2 * q_rows^2 / sigma_rows^2
                    )
                }
                scale_sum$add(scale_part)
            }
        }
        if (isTRUE(include_observed)) {
            cross_weight <- weight_rows * 2 * q_rows * residual_rows /
                sigma_rows^3
            cross_part <- if (isTRUE(include_cross)) {
                left <- information_design(location, X_location, rows)
                right <- information_design(scale, X_scale, rows)
                if (inherits(left, 'cdrgam_column_split') &&
                        inherits(right, 'cdrgam_column_split')) {
                    .sparse_split_crossprod_pair(
                        left, right, weights=cross_weight
                    )
                } else Matrix::crossprod(
                    X_location, Matrix::Diagonal(x=cross_weight) %*% X_scale
                )
            } else NULL
            if (isTRUE(include_cross)) {
                cross_sum$add(cross_part)
            }
        }
        }
        list(
            gradients=list(
                location=location_gradient,
                scale=scale_gradient
            ),
            information=list(
                location=location_sum$result(),
                scale=scale_sum$result(),
                cross=cross_sum$result()
            )
        )
    }
    cached <- (!use_location || !is.null(location$cached_design)) &&
        (!use_scale || !is.null(scale$cached_design))
    groups <- if (cached) {
        lapply(seq_len(workers), function(worker) {
            first <- floor(
                (worker - 1L) * location$observation_count / workers
            ) + 1L
            last <- floor(worker * location$observation_count / workers)
            list(seq.int(first, last))
        })
    } else {
        lapply(
            split(starts, rep(seq_len(workers), length.out=length(starts))),
            function(local_starts) lapply(local_starts, function(start) {
                start:min(
                    location$observation_count, start + chunk_size - 1L
                )
            })
        )
    }
    if (cached) {
        # Keep only the current row ranges, so trying another worker count
        # does not leave a second copy of the design.
        batches <- unlist(groups, recursive=FALSE)
        keys <- vapply(batches, function(batch) {
            paste(batch[[1L]], batch[[length(batch)]], length(batch))
        }, character(1))
        for (assembly in list(location, scale)) {
            store <- assembly$split_store
            if (is.environment(store)) {
                stale <- setdiff(ls(store, all.names=TRUE), keys)
                if (length(stale)) rm(list=stale, envir=store)
            }
        }
        for (batch in batches) {
            if (use_location) information_design(location, NULL, batch)
            if (use_scale) information_design(scale, NULL, batch)
        }
    }
    parts <- if (workers > 1L && .Platform$OS.type != 'windows') {
        .cdrgam_with_blas_threads(blas_threads, suppressWarnings(
            .cdrgam_forked_lapply(
                groups,
                evaluate,
                mc.cores=workers,
                label='gaulss_moments'
            )
        ))
    } else lapply(groups, evaluate)
    valid <- length(parts) == length(groups) && all(vapply(
        parts,
        function(part) is.list(part) &&
            is.list(part$gradients) && is.list(part$information),
        logical(1)
    ))
    if (!valid) stop('A parallel gaulss moment batch failed')
    add <- function(field, parameter) {
        values <- lapply(parts, function(part) part[[field]][[parameter]])
        values <- Filter(Negate(is.null), values)
        if (!length(values)) return(NULL)
        Reduce(`+`, values)
    }
    list(
        gradients=list(
            location=add('gradients', 'location'),
            scale=add('gradients', 'scale')
        ),
        information=list(
            location=add('information', 'location'),
            scale=add('information', 'scale'),
            cross=if (isTRUE(include_observed) && isTRUE(include_cross)) {
                add('information', 'cross')
            } else NULL
        ),
        chunks=length(starts),
        batches=sum(lengths(groups)),
        workers=workers
    )
}

.cdrgam_gaulss_numerically_converged <- function(
        directional_derivative, best_change, objective,
        minimum_step=2^-20
) {
    values <- c(
        directional_derivative, best_change, objective, minimum_step
    )
    if (any(!is.finite(values)) || directional_derivative >= 0 ||
            minimum_step <= 0) return(FALSE)
    numerical_floor <- 1000 * .Machine$double.eps * (1 + abs(objective))
    minimum_step * -directional_derivative <= numerical_floor &&
        best_change <= numerical_floor
}

.cdrgam_gaulss_relative_convergence <- function(
        previous, current, directional_derivative, tolerance=1e-8
) {
    values <- c(previous, current, directional_derivative, tolerance)
    if (any(!is.finite(values)) || tolerance <= 0 || current > previous ||
            directional_derivative >= 0) {
        return(list(
            converged=FALSE,
            actual=Inf,
            predicted=Inf
        ))
    }
    scale <- 1 + abs(previous)
    actual <- (previous - current) / scale
    predicted <- -directional_derivative / scale
    list(
        converged=actual <= tolerance && predicted <= tolerance,
        actual=actual,
        predicted=predicted
    )
}

.cdrgam_anderson_candidate <- function(
        states, residuals, block_sizes, depth=2L, ridge=1e-10
) {
    count <- min(length(states), length(residuals))
    depth <- min(as.integer(depth), count - 1L)
    if (depth < 1L || length(block_sizes) < 1L ||
            sum(block_sizes) != length(states[[count]])) return(NULL)
    indices <- seq.int(count - depth, count)
    local_states <- states[indices]
    local_residuals <- residuals[indices]
    if (any(vapply(
            c(local_states, local_residuals),
            function(value) length(value) != sum(block_sizes) ||
                any(!is.finite(value)),
            logical(1)
        ))) return(NULL)
    state_differences <- vapply(seq_len(depth), function(index) {
        local_states[[index + 1L]] - local_states[[index]]
    }, numeric(sum(block_sizes)))
    residual_differences <- vapply(seq_len(depth), function(index) {
        local_residuals[[index + 1L]] - local_residuals[[index]]
    }, numeric(sum(block_sizes)))
    current_state <- local_states[[depth + 1L]]
    current_residual <- local_residuals[[depth + 1L]]
    block <- rep(seq_along(block_sizes), block_sizes)
    scales <- vapply(seq_along(block_sizes), function(index) {
        rows <- block == index
        residual_scale <- sqrt(mean(current_residual[rows]^2))
        state_scale <- sqrt(mean(current_state[rows]^2))
        max(residual_scale, sqrt(.Machine$double.eps) * (1 + state_scale))
    }, numeric(1))
    scaled_differences <- residual_differences / scales[block]
    scaled_residual <- current_residual / scales[block]
    gram <- crossprod(scaled_differences)
    stabilization <- max(ridge * max(1, sum(diag(gram))), .Machine$double.eps)
    coefficients <- tryCatch(
        solve(
            gram + diag(stabilization, nrow=depth),
            as.numeric(crossprod(scaled_differences, scaled_residual))
        ),
        error=function(error) NULL
    )
    if (is.null(coefficients) || any(!is.finite(coefficients)) ||
            max(abs(coefficients)) > 10) return(NULL)
    candidate <- current_state + current_residual -
        as.numeric((state_differences + residual_differences) %*% coefficients)
    if (any(!is.finite(candidate))) NULL else candidate
}

.cdrgam_gaulss_block_update <- function(
        parameter, assembly, coefficients, predictors, gradient, information,
        penalty, factor, objective, value
) {
    system <- Matrix::forceSymmetric(information + penalty, uplo='U')
    factorization <- .cdrgam_gaulss_step_factor(
        system, assembly$supernodal, factor
    )
    step <- -as.numeric(.cdr_factor_solve(factorization$factor, gradient))
    predictor_step <- .cdrgam_distributional_sparse_predictor(
        assembly, step, numeric(assembly$observation_count)
    )
    directional_derivative <- sum(gradient * step)
    step_size <- 1
    minimum_step <- 2^-20
    best_change <- Inf
    while (step_size >= minimum_step) {
        candidate_coefficients <- coefficients
        candidate_predictors <- predictors
        candidate_coefficients[[parameter]] <-
            coefficients[[parameter]] + step_size * step
        candidate_predictors[[parameter]] <-
            predictors[[parameter]] + step_size * predictor_step
        candidate_value <- objective(
            candidate_coefficients, candidate_predictors
        )
        best_change <- min(best_change, candidate_value - value, na.rm=TRUE)
        if (is.finite(candidate_value) && candidate_value < value) {
            return(list(
                coefficients=candidate_coefficients,
                predictors=candidate_predictors,
                value=candidate_value,
                factor=factorization$factor,
                damping=factorization$damping,
                accepted=TRUE,
                step=step_size * step,
                directional_derivative=directional_derivative,
                best_change=best_change,
                numerically_converged=FALSE
            ))
        }
        step_size <- step_size / 2
    }
    list(
        coefficients=coefficients,
        predictors=predictors,
        value=value,
        factor=factorization$factor,
        damping=factorization$damping,
        accepted=FALSE,
        step=numeric(length(step)),
        directional_derivative=directional_derivative,
        best_change=best_change,
        numerically_converged=.cdrgam_gaulss_numerically_converged(
            directional_derivative, best_change, value, minimum_step
        )
    )
}

.cdrgam_gaulss_cross_product <- function(
        assemblies, cross_weight, vectors, workers=1L, blas_threads=1L,
        outputs=c('location', 'scale')
) {
    outputs <- match.arg(
        outputs, c('location', 'scale'), several.ok=TRUE
    )
    observation_count <- assemblies$location$observation_count
    matrix_input <- list(
        location=is.matrix(vectors$location),
        scale=is.matrix(vectors$scale)
    )
    predictions <- list(
        location=if ('scale' %in% outputs) {
            .cdrgam_distributional_sparse_predictor_batch(
                assemblies$location, vectors$location
            )
        } else NULL,
        scale=if ('location' %in% outputs) {
            .cdrgam_distributional_sparse_predictor_batch(
                assemblies$scale, vectors$scale
            )
        } else NULL
    )
    if (length(outputs) > 1L &&
            ncol(predictions$location) != ncol(predictions$scale)) {
        stop('Joint gaulss cross-products require equal batch widths')
    }
    chunk_size <- min(
        assemblies$location$crossprod_chunk_size,
        assemblies$scale$crossprod_chunk_size
    )
    starts <- seq.int(1L, observation_count, by=chunk_size)
    workers <- min(
        .cdrgam_positive_integer(workers, 'gaulss cross-product worker count'),
        length(starts)
    )
    groups <- split(starts, rep(seq_len(workers), length.out=length(starts)))
    evaluate <- function(local_starts) {
        location <- if ('location' %in% outputs) {
            matrix(
                0, nrow=assemblies$location$dimension,
                ncol=ncol(predictions$scale)
            )
        } else NULL
        scale <- if ('scale' %in% outputs) {
            matrix(
                0, nrow=assemblies$scale$dimension,
                ncol=ncol(predictions$location)
            )
        } else NULL
        for (start in local_starts) {
            rows <- start:min(observation_count, start + chunk_size - 1L)
            X_location <- if ('location' %in% outputs) {
                .cdrgam_sparse_design_chunk(assemblies$location, rows)
            } else NULL
            X_scale <- if ('scale' %in% outputs) {
                .cdrgam_sparse_design_chunk(assemblies$scale, rows)
            } else NULL
            local_weight <- cross_weight[rows]
            if ('location' %in% outputs) {
                location <- location + as.matrix(Matrix::crossprod(
                    X_location,
                    local_weight * predictions$scale[rows, , drop=FALSE]
                ))
            }
            if ('scale' %in% outputs) {
                scale <- scale + as.matrix(Matrix::crossprod(
                    X_scale,
                    local_weight * predictions$location[rows, , drop=FALSE]
                ))
            }
        }
        list(location=location, scale=scale)
    }
    parts <- if (workers > 1L && .Platform$OS.type != 'windows') {
        .cdrgam_with_blas_threads(blas_threads, suppressWarnings(
            parallel::mclapply(
                groups, evaluate, mc.cores=workers,
                mc.preschedule=TRUE, mc.set.seed=FALSE
            )
        ))
    } else lapply(groups, evaluate)
    list(
        location=if ('location' %in% outputs) {
            value <- Reduce(`+`, lapply(parts, `[[`, 'location'))
            if (matrix_input$scale) value else as.numeric(value)
        } else NULL,
        scale=if ('scale' %in% outputs) {
            value <- Reduce(`+`, lapply(parts, `[[`, 'scale'))
            if (matrix_input$location) value else as.numeric(value)
        } else NULL
    )
}

.cdrgam_bicgstab <- function(
        right_hand_side, product, preconditioner, tolerance=1e-6,
        maxit=50L, residual_measure=NULL, initial_solution=NULL,
        progress=NULL
) {
    notify <- function(event, ...) {
        if (is.function(progress)) progress(event, ...)
        invisible(NULL)
    }
    timed_application <- function(kind, iteration, application, operation) {
        notify(
            paste0('Krylov ', kind, ' started'),
            iteration=iteration, application=application
        )
        started <- proc.time()[['elapsed']]
        value <- operation()
        seconds <- proc.time()[['elapsed']] - started
        if (identical(kind, 'operator')) {
            operator_seconds <<- operator_seconds + seconds
            operator_applications <<- operator_applications + 1L
        } else {
            preconditioner_seconds <<- preconditioner_seconds + seconds
            preconditioner_applications <<- preconditioner_applications + 1L
        }
        notify(
            paste0('Krylov ', kind, ' complete'),
            iteration=iteration,
            application=application,
            seconds=format(seconds, digits=5),
            cumulative_seconds=format(
                if (identical(kind, 'operator')) {
                    operator_seconds
                } else preconditioner_seconds,
                digits=5
            )
        )
        value
    }
    right_hand_side <- as.numeric(right_hand_side)
    if (is.null(residual_measure)) {
        residual_measure <- function(value) sqrt(sum(value^2))
    }
    operator_seconds <- 0
    preconditioner_seconds <- 0
    operator_applications <- 0L
    preconditioner_applications <- 0L
    residual_scale <- residual_measure(right_hand_side)
    if (!is.finite(residual_scale) || residual_scale < 0) {
        stop('Krylov residual measure was not finite and nonnegative')
    }
    if (residual_scale <= .Machine$double.eps) residual_scale <- 1
    warm_started <- length(initial_solution) == length(right_hand_side) &&
        all(is.finite(initial_solution))
    solution <- if (warm_started) {
        as.numeric(initial_solution)
    } else numeric(length(right_hand_side))
    residual <- if (warm_started) {
        right_hand_side - timed_application(
            'operator', 0L, 1L, function() product(solution)
        )
    } else right_hand_side
    residual_norm <- residual_measure(residual) / residual_scale
    initial_residual <- residual_norm
    if (warm_started && (!is.finite(residual_norm) || residual_norm >= 1)) {
        notify(
            'Krylov warm start rejected',
            residual=format(residual_norm, digits=5)
        )
        solution <- numeric(length(right_hand_side))
        residual <- right_hand_side
        residual_norm <- 1
        warm_started <- FALSE
    }
    shadow <- residual
    notify(
        'Krylov solve started',
        dimension=length(right_hand_side),
        tolerance=format(tolerance, digits=5),
        maximum_iterations=maxit,
        residual=format(residual_norm, digits=5),
        warm_start=warm_started
    )
    if (residual_norm <= tolerance) {
        notify(
            'Krylov solve complete',
            iterations=0L,
            residual=format(residual_norm, digits=5),
            termination='initial residual',
            operator_seconds='0',
            preconditioner_seconds='0'
        )
        return(list(
            solution=solution, converged=TRUE, iterations=0L,
            residual=residual_norm, termination='initial residual',
            warm_started=warm_started,
            initial_residual=initial_residual,
            operator_applications=operator_applications,
            preconditioner_applications=preconditioner_applications,
            operator_seconds=operator_seconds,
            preconditioner_seconds=preconditioner_seconds
        ))
    }
    rho <- alpha <- omega <- 1
    direction <- image <- numeric(length(residual))
    termination <- 'iteration limit'
    iteration <- 0L
    for (iteration in seq_len(maxit)) {
        next_rho <- sum(shadow * residual)
        if (!is.finite(next_rho) || abs(next_rho) <= .Machine$double.eps) {
            termination <- 'rho breakdown'
            break
        }
        beta <- (next_rho / rho) * (alpha / omega)
        direction <- residual + beta * (direction - omega * image)
        preconditioned_direction <- timed_application(
            'preconditioner', iteration, 1L,
            function() preconditioner(direction)
        )
        image <- timed_application(
            'operator', iteration, 1L,
            function() product(preconditioned_direction)
        )
        denominator <- sum(shadow * image)
        if (!is.finite(denominator) ||
                abs(denominator) <= .Machine$double.eps) {
            termination <- 'alpha breakdown'
            break
        }
        alpha <- next_rho / denominator
        intermediate <- residual - alpha * image
        intermediate_norm <- residual_measure(intermediate) / residual_scale
        if (is.finite(intermediate_norm) && intermediate_norm <= tolerance) {
            solution <- solution + alpha * preconditioned_direction
            residual_norm <- intermediate_norm
            termination <- 'tolerance'
            output <- list(
                solution=solution, converged=TRUE, iterations=iteration,
                residual=residual_norm, termination=termination,
                warm_started=warm_started,
                initial_residual=initial_residual,
                operator_applications=operator_applications,
                preconditioner_applications=preconditioner_applications,
                operator_seconds=operator_seconds,
                preconditioner_seconds=preconditioner_seconds
            )
            notify(
                'Krylov solve complete',
                iterations=iteration,
                residual=format(residual_norm, digits=5),
                termination=termination,
                operator_seconds=format(operator_seconds, digits=5),
                preconditioner_seconds=format(
                    preconditioner_seconds, digits=5
                )
            )
            return(output)
        }
        preconditioned_intermediate <- timed_application(
            'preconditioner', iteration, 2L,
            function() preconditioner(intermediate)
        )
        image_intermediate <- timed_application(
            'operator', iteration, 2L,
            function() product(preconditioned_intermediate)
        )
        denominator <- sum(image_intermediate^2)
        if (!is.finite(denominator) ||
                denominator <= .Machine$double.eps) {
            termination <- 'omega breakdown'
            break
        }
        omega <- sum(image_intermediate * intermediate) / denominator
        if (!is.finite(omega) || abs(omega) <= .Machine$double.eps) {
            termination <- 'omega breakdown'
            break
        }
        solution <- solution + alpha * preconditioned_direction +
            omega * preconditioned_intermediate
        residual <- intermediate - omega * image_intermediate
        residual_norm <- residual_measure(residual) / residual_scale
        if (is.finite(residual_norm) && residual_norm <= tolerance) {
            termination <- 'tolerance'
            output <- list(
                solution=solution, converged=TRUE, iterations=iteration,
                residual=residual_norm, termination=termination,
                warm_started=warm_started,
                initial_residual=initial_residual,
                operator_applications=operator_applications,
                preconditioner_applications=preconditioner_applications,
                operator_seconds=operator_seconds,
                preconditioner_seconds=preconditioner_seconds
            )
            notify(
                'Krylov solve complete',
                iterations=iteration,
                residual=format(residual_norm, digits=5),
                termination=termination,
                operator_seconds=format(operator_seconds, digits=5),
                preconditioner_seconds=format(
                    preconditioner_seconds, digits=5
                )
            )
            return(output)
        }
        notify(
            'Krylov iteration complete',
            iteration=iteration,
            residual=format(residual_norm, digits=5),
            operator_seconds=format(operator_seconds, digits=5),
            preconditioner_seconds=format(
                preconditioner_seconds, digits=5
            )
        )
        rho <- next_rho
    }
    output <- list(
        solution=solution, converged=FALSE,
        iterations=iteration,
        residual=residual_norm, termination=termination,
        warm_started=warm_started,
        initial_residual=initial_residual,
        operator_applications=operator_applications,
        preconditioner_applications=preconditioner_applications,
        operator_seconds=operator_seconds,
        preconditioner_seconds=preconditioner_seconds
    )
    notify(
        'Krylov solve complete',
        iterations=iteration,
        residual=format(residual_norm, digits=5),
        termination=termination,
        operator_seconds=format(operator_seconds, digits=5),
        preconditioner_seconds=format(preconditioner_seconds, digits=5)
    )
    output
}

.cdrgam_fgmres <- function(
        right_hand_side, product, preconditioner, tolerance=1e-6,
        maxit=20L, residual_measure=NULL, initial_solution=NULL,
        progress=NULL
) {
    notify <- function(event, ...) {
        if (is.function(progress)) progress(event, ...)
        invisible(NULL)
    }
    timed_application <- function(kind, iteration, application, operation) {
        notify(
            paste0('Krylov ', kind, ' started'),
            iteration=iteration, application=application
        )
        started <- proc.time()[['elapsed']]
        value <- operation()
        seconds <- proc.time()[['elapsed']] - started
        if (identical(kind, 'operator')) {
            operator_seconds <<- operator_seconds + seconds
            operator_applications <<- operator_applications + 1L
        } else {
            preconditioner_seconds <<- preconditioner_seconds + seconds
            preconditioner_applications <<- preconditioner_applications + 1L
        }
        notify(
            paste0('Krylov ', kind, ' complete'),
            iteration=iteration,
            application=application,
            seconds=format(seconds, digits=5),
            cumulative_seconds=format(
                if (identical(kind, 'operator')) {
                    operator_seconds
                } else preconditioner_seconds,
                digits=5
            )
        )
        value
    }
    least_squares <- function(matrix, right_hand_side) {
        decomposition <- svd(matrix, nu=nrow(matrix), nv=ncol(matrix))
        if (!length(decomposition$d)) return(numeric(ncol(matrix)))
        threshold <- max(dim(matrix)) * max(decomposition$d) *
            .Machine$double.eps
        keep <- decomposition$d > threshold
        if (!any(keep)) return(numeric(ncol(matrix)))
        indices <- which(keep)
        projected <- as.numeric(crossprod(
            decomposition$u[, indices, drop=FALSE], right_hand_side
        )) / decomposition$d[indices]
        as.numeric(
            decomposition$v[, indices, drop=FALSE] %*% projected
        )
    }
    right_hand_side <- as.numeric(right_hand_side)
    dimension <- length(right_hand_side)
    maxit <- min(as.integer(maxit), dimension)
    if (is.null(residual_measure)) {
        residual_measure <- function(value) sqrt(sum(value^2))
    }
    operator_seconds <- 0
    preconditioner_seconds <- 0
    operator_applications <- 0L
    preconditioner_applications <- 0L
    residual_scale <- residual_measure(right_hand_side)
    if (!is.finite(residual_scale) || residual_scale < 0) {
        stop('Krylov residual measure was not finite and nonnegative')
    }
    if (residual_scale <= .Machine$double.eps) residual_scale <- 1
    warm_started <- length(initial_solution) == dimension &&
        all(is.finite(initial_solution))
    solution <- if (warm_started) {
        as.numeric(initial_solution)
    } else numeric(dimension)
    residual <- if (warm_started) {
        right_hand_side - timed_application(
            'operator', 0L, 1L, function() product(solution)
        )
    } else right_hand_side
    residual_norm <- residual_measure(residual) / residual_scale
    initial_residual <- residual_norm
    if (warm_started && (!is.finite(residual_norm) || residual_norm >= 1)) {
        notify(
            'Krylov warm start rejected',
            residual=format(residual_norm, digits=5)
        )
        solution <- numeric(dimension)
        residual <- right_hand_side
        residual_norm <- 1
        warm_started <- FALSE
    }
    notify(
        'Krylov solve started',
        method='fgmres',
        dimension=dimension,
        tolerance=format(tolerance, digits=5),
        maximum_iterations=maxit,
        residual=format(residual_norm, digits=5),
        warm_start=warm_started
    )
    finish <- function(converged, iterations, termination) {
        output <- list(
            solution=solution,
            converged=converged,
            iterations=as.integer(iterations),
            residual=residual_norm,
            termination=termination,
            warm_started=warm_started,
            initial_residual=initial_residual,
            operator_applications=operator_applications,
            preconditioner_applications=preconditioner_applications,
            operator_seconds=operator_seconds,
            preconditioner_seconds=preconditioner_seconds
        )
        notify(
            'Krylov solve complete',
            method='fgmres',
            iterations=iterations,
            residual=format(residual_norm, digits=5),
            termination=termination,
            operator_seconds=format(operator_seconds, digits=5),
            preconditioner_seconds=format(preconditioner_seconds, digits=5)
        )
        output
    }
    if (residual_norm <= tolerance) {
        return(finish(TRUE, 0L, 'initial residual'))
    }
    euclidean_norm <- sqrt(sum(residual^2))
    if (!is.finite(euclidean_norm) ||
            euclidean_norm <= .Machine$double.eps) {
        return(finish(FALSE, 0L, 'initial residual breakdown'))
    }
    initial_solution_value <- solution
    basis <- matrix(0, nrow=dimension, ncol=maxit + 1L)
    images <- matrix(0, nrow=dimension, ncol=maxit)
    hessenberg <- matrix(0, nrow=maxit + 1L, ncol=maxit)
    basis[, 1L] <- residual / euclidean_norm
    termination <- 'iteration limit'
    iteration <- 0L
    for (iteration in seq_len(maxit)) {
        images[, iteration] <- timed_application(
            'preconditioner', iteration, 1L,
            function() preconditioner(basis[, iteration])
        )
        candidate_image <- timed_application(
            'operator', iteration, 1L,
            function() product(images[, iteration])
        )
        for (index in seq_len(iteration)) {
            coefficient <- sum(basis[, index] * candidate_image)
            hessenberg[index, iteration] <- coefficient
            candidate_image <- candidate_image -
                coefficient * basis[, index]
        }
        for (index in seq_len(iteration)) {
            correction <- sum(basis[, index] * candidate_image)
            hessenberg[index, iteration] <-
                hessenberg[index, iteration] + correction
            candidate_image <- candidate_image - correction * basis[, index]
        }
        next_norm <- sqrt(sum(candidate_image^2))
        hessenberg[iteration + 1L, iteration] <- next_norm
        breakdown <- !is.finite(next_norm) ||
            next_norm <= sqrt(.Machine$double.eps)
        if (!breakdown) {
            basis[, iteration + 1L] <- candidate_image / next_norm
        }
        local_hessenberg <- hessenberg[
            seq_len(iteration + 1L), seq_len(iteration), drop=FALSE
        ]
        local_right_hand_side <- c(
            euclidean_norm, numeric(iteration)
        )
        coefficients <- least_squares(
            local_hessenberg, local_right_hand_side
        )
        solution <- initial_solution_value + as.numeric(
            images[, seq_len(iteration), drop=FALSE] %*% coefficients
        )
        residual_coordinates <- local_right_hand_side -
            as.numeric(local_hessenberg %*% coefficients)
        candidate_residual <- as.numeric(
            basis[, seq_len(iteration + 1L), drop=FALSE] %*%
                residual_coordinates
        )
        residual_norm <- residual_measure(candidate_residual) / residual_scale
        notify(
            'Krylov iteration complete',
            method='fgmres',
            iteration=iteration,
            residual=format(residual_norm, digits=5),
            operator_seconds=format(operator_seconds, digits=5),
            preconditioner_seconds=format(
                preconditioner_seconds, digits=5
            )
        )
        if (is.finite(residual_norm) && residual_norm <= tolerance) {
            return(finish(TRUE, iteration, 'tolerance'))
        }
        if (breakdown) {
            termination <- 'Arnoldi breakdown'
            break
        }
    }
    finish(FALSE, iteration, termination)
}

.cdrgam_gaulss_block_precondition <- function(
        vector, factors, split_vector,
        mode=c('diagonal', 'triangular'), cross_scale=NULL
) {
    mode <- match.arg(mode)
    vectors <- split_vector(vector)
    location <- as.numeric(.cdr_factor_solve(
        factors$location, vectors$location
    ))
    scale_rhs <- vectors$scale
    if (identical(mode, 'triangular')) {
        if (!is.function(cross_scale)) {
            stop('A cross-scale action is required for triangular solves')
        }
        scale_rhs <- scale_rhs - cross_scale(location)
    }
    scale <- as.numeric(.cdr_factor_solve(factors$scale, scale_rhs))
    c(location, scale)
}

.cdrgam_gaulss_schur_preconditioner <- function(
        diagonal_solve, correction, right_hand_side, rank=6L, progress=NULL
) {
    notify <- function(event, ...) {
        if (is.function(progress)) progress(event, ...)
        invisible(NULL)
    }
    baseline <- list(
        apply=diagonal_solve,
        rank=0L,
        middle_minimum=NA_real_,
        middle_maximum=NA_real_
    )
    dimension <- length(right_hand_side)
    rank <- min(as.integer(rank), dimension)
    if (!is.finite(rank) || rank < 1L || dimension < 1L) return(baseline)
    notify(
        'Schur preconditioner setup started',
        dimension=dimension,
        requested_rank=rank
    )
    started <- proc.time()[['elapsed']]
    sketch <- matrix(0, nrow=dimension, ncol=rank)
    leading <- diagonal_solve(right_hand_side)
    leading_norm <- sqrt(sum(leading^2))
    if (!is.finite(leading_norm) || leading_norm <= .Machine$double.eps) {
        leading <- right_hand_side
        leading_norm <- sqrt(sum(leading^2))
    }
    if (!is.finite(leading_norm) || leading_norm <= .Machine$double.eps) {
        return(baseline)
    }
    sketch[, 1L] <- leading / leading_norm
    if (rank > 1L) {
        indices <- seq_len(dimension)
        for (column in 2:rank) {
            phase <- indices * (sqrt(2) * column + sqrt(3)) + column^2
            sketch[, column] <- ifelse(sin(phase) >= 0, 1, -1)
        }
    }
    sketch <- qr.Q(qr(sketch), complete=FALSE)
    apply_batch <- function(operation, values) {
        batched <- tryCatch(operation(values), error=function(error) NULL)
        if (is.matrix(batched) && identical(dim(batched), dim(values))) {
            return(batched)
        }
        vapply(seq_len(ncol(values)), function(column) {
            operation(values[, column])
        }, numeric(nrow(values)))
    }
    image <- apply_batch(correction, sketch)
    gram <- (crossprod(sketch, image) + crossprod(image, sketch)) / 2
    decomposition <- eigen(gram, symmetric=TRUE)
    scale <- max(abs(decomposition$values), 1)
    keep <- decomposition$values > 1e-8 * scale
    if (!any(keep)) {
        notify(
            'Schur preconditioner setup complete',
            seconds=format(proc.time()[['elapsed']] - started, digits=5),
            retained_rank=0L,
            reason='no positive sampled correction directions'
        )
        return(baseline)
    }
    vectors <- decomposition$vectors[, keep, drop=FALSE]
    values <- decomposition$values[keep]
    low_rank <- image %*% sweep(vectors, 2L, sqrt(values), `/`)
    diagonal_low_rank <- apply_batch(diagonal_solve, low_rank)
    middle <- diag(ncol(low_rank)) - crossprod(
        low_rank, diagonal_low_rank
    )
    middle <- (middle + t(middle)) / 2
    middle_decomposition <- eigen(middle, symmetric=TRUE)
    middle_scale <- max(abs(middle_decomposition$values), 1)
    floor <- 1e-6 * middle_scale
    inverse_values <- ifelse(
        middle_decomposition$values >= 0, 1, -1
    ) / pmax(abs(middle_decomposition$values), floor)
    apply <- function(vector) {
        base <- diagonal_solve(vector)
        coordinates <- crossprod(low_rank, base)
        correction_coordinates <- middle_decomposition$vectors %*% (
            inverse_values * crossprod(
                middle_decomposition$vectors, coordinates
            )
        )
        as.numeric(base + diagonal_low_rank %*% correction_coordinates)
    }
    notify(
        'Schur preconditioner setup complete',
        seconds=format(proc.time()[['elapsed']] - started, digits=5),
        retained_rank=ncol(low_rank),
        middle_minimum=format(
            min(abs(middle_decomposition$values)), digits=5
        ),
        middle_maximum=format(
            max(abs(middle_decomposition$values)), digits=5
        )
    )
    list(
        apply=apply,
        rank=as.integer(ncol(low_rank)),
        middle_minimum=min(abs(middle_decomposition$values)),
        middle_maximum=max(abs(middle_decomposition$values))
    )
}

.cdrgam_gaulss_schur_solve <- function(
        systems, factors, gradients, cross_location, cross_scale,
        tolerance, maxit, initial_solution=NULL,
        eliminate=c('auto', 'location', 'scale'), preconditioner_rank=6L,
        progress=NULL
) {
    eliminate <- match.arg(eliminate)
    dimensions <- vapply(systems, nrow, integer(1))
    if (identical(eliminate, 'auto')) {
        eliminate <- if (dimensions[['location']] >=
                dimensions[['scale']]) 'location' else 'scale'
    }
    remaining <- if (identical(eliminate, 'location')) 'scale' else 'location'
    solve_block <- function(parameter, right_hand_side) {
        solved <- .cdr_factor_solve(factors[[parameter]], right_hand_side)
        if (is.matrix(right_hand_side)) as.matrix(solved) else as.numeric(solved)
    }
    cross_from <- function(parameter, vector) {
        if (identical(parameter, 'location')) {
            cross_scale(vector)
        } else cross_location(vector)
    }
    eliminated_gradient <- gradients[[eliminate]]
    remaining_gradient <- gradients[[remaining]]
    right_hand_side <- -remaining_gradient + cross_from(
        eliminate, solve_block(eliminate, eliminated_gradient)
    )
    product <- function(vector) {
        crossed <- cross_from(remaining, vector)
        as.numeric(systems[[remaining]] %*% vector) -
            cross_from(eliminate, solve_block(eliminate, crossed))
    }
    correction <- function(vector) {
        cross_from(
            eliminate,
            solve_block(eliminate, cross_from(remaining, vector))
        )
    }
    diagonal_preconditioner <- function(vector) {
        solve_block(remaining, vector)
    }
    approximation <- .cdrgam_gaulss_schur_preconditioner(
        diagonal_preconditioner,
        correction,
        right_hand_side,
        rank=preconditioner_rank,
        progress=progress
    )
    preconditioner <- approximation$apply
    residual_measure <- function(vector) {
        sqrt(sum(diagonal_preconditioner(vector)^2))
    }
    initial_remaining <- NULL
    if (length(initial_solution) == sum(dimensions) &&
            all(is.finite(initial_solution))) {
        ranges <- split(
            seq_len(sum(dimensions)),
            rep(names(dimensions), dimensions)
        )
        initial_remaining <- initial_solution[ranges[[remaining]]]
    }
    solved <- .cdrgam_fgmres(
        right_hand_side, product, preconditioner,
        tolerance=tolerance,
        maxit=min(as.integer(maxit), dimensions[[remaining]]),
        residual_measure=residual_measure,
        initial_solution=initial_remaining,
        progress=progress
    )
    if (any(!is.finite(solved$solution))) {
        solved$eliminate <- eliminate
        solved$remaining <- remaining
        solved$schur_preconditioner_rank <- approximation$rank
        return(solved)
    }
    steps <- list(location=NULL, scale=NULL)
    steps[[remaining]] <- solved$solution
    steps[[eliminate]] <- solve_block(
        eliminate,
        -eliminated_gradient - cross_from(remaining, solved$solution)
    )
    solved$solution <- unlist(steps, use.names=FALSE)
    solved$eliminate <- eliminate
    solved$remaining <- remaining
    solved$schur_preconditioner_rank <- approximation$rank
    solved
}

.cdrgam_gaulss_coupled_update <- function(
        assemblies, coefficients, predictors, gradients, moments, penalties,
        factors, cross_weight, objective, value, workers=1L, blas_threads=1L,
        previous_nonlinear_norm=NA_real_, initial_solution=NULL,
        preconditioner_mode=c('diagonal', 'triangular', 'schur'),
        schur_rank=6L, progress=NULL
) {
    preconditioner_mode <- match.arg(preconditioner_mode)
    if (is.function(progress)) progress(
        'coupled factorization started',
        preconditioner=preconditioner_mode
    )
    factor_started <- proc.time()[['elapsed']]
    systems <- list(
        location=Matrix::forceSymmetric(
            moments$information$location + penalties$location, uplo='U'
        ),
        scale=Matrix::forceSymmetric(
            moments$information$scale + penalties$scale, uplo='U'
        )
    )
    factorizations <- Map(function(system, assembly, previous) {
        .cdrgam_gaulss_step_factor(system, assembly$supernodal, previous)
    }, systems, assemblies, factors)
    factors <- lapply(factorizations, `[[`, 'factor')
    if (is.function(progress)) progress(
        'coupled factorization complete',
        seconds=format(proc.time()[['elapsed']] - factor_started, digits=5)
    )
    dimensions <- vapply(assemblies, `[[`, integer(1), 'dimension')
    ranges <- split(seq_len(sum(dimensions)), rep(names(dimensions), dimensions))
    split_vector <- function(vector) list(
        location=vector[ranges$location], scale=vector[ranges$scale]
    )
    gradient <- unlist(gradients, use.names=FALSE)
    product <- function(vector) {
        vectors <- split_vector(vector)
        cross <- .cdrgam_gaulss_cross_product(
            assemblies, cross_weight, vectors,
            workers=workers, blas_threads=blas_threads
        )
        unlist(list(
            location=as.numeric(systems$location %*% vectors$location) +
                cross$location,
            scale=as.numeric(systems$scale %*% vectors$scale) + cross$scale
        ), use.names=FALSE)
    }
    cross_scale <- function(location) {
        .cdrgam_gaulss_cross_product(
            assemblies, cross_weight,
            list(location=location, scale=numeric(dimensions[['scale']])),
            workers=workers, blas_threads=blas_threads,
            outputs='scale'
        )$scale
    }
    cross_location <- function(scale) {
        .cdrgam_gaulss_cross_product(
            assemblies, cross_weight,
            list(location=numeric(dimensions[['location']]), scale=scale),
            workers=workers, blas_threads=blas_threads,
            outputs='location'
        )$location
    }
    diagonal_preconditioner <- function(vector) {
        .cdrgam_gaulss_block_precondition(
            vector, factors, split_vector, mode='diagonal'
        )
    }
    preconditioner <- if (identical(preconditioner_mode, 'diagonal')) {
        diagonal_preconditioner
    } else if (identical(preconditioner_mode, 'triangular')) function(vector) {
        .cdrgam_gaulss_block_precondition(
            vector, factors, split_vector, mode='triangular',
            cross_scale=cross_scale
        )
    } else diagonal_preconditioner
    residual_measure <- function(vector) {
        sqrt(sum(diagonal_preconditioner(vector)^2))
    }
    nonlinear_norm <- residual_measure(gradient)
    linear_tolerance <- .cdrgam_gaulss_forcing_tolerance(
        nonlinear_norm, previous_nonlinear_norm
    )
    linear_acceptance_tolerance <- if (identical(
        preconditioner_mode, 'schur'
    )) {
        .cdrgam_gaulss_relaxed_forcing_tolerance(linear_tolerance)
    } else linear_tolerance
    solved <- if (identical(preconditioner_mode, 'schur')) {
        .cdrgam_gaulss_schur_solve(
            systems, factors, gradients,
            cross_location, cross_scale,
            tolerance=linear_acceptance_tolerance,
            maxit=12L,
            initial_solution=initial_solution,
            preconditioner_rank=schur_rank,
            progress=progress
        )
    } else .cdrgam_bicgstab(
        -gradient, product, preconditioner,
        tolerance=linear_tolerance, maxit=min(12L, length(gradient)),
        residual_measure=residual_measure,
        initial_solution=initial_solution,
        progress=progress
    )
    if (any(!is.finite(solved$solution))) {
        stop(
            'Matrix-free coupled solve failed: ', solved$termination,
            '; relative residual ', format(solved$residual, digits=5)
        )
    }
    linear_converged <- FALSE
    if (identical(preconditioner_mode, 'schur')) {
        full_residual <- -gradient - product(solved$solution)
        solved$residual <- residual_measure(full_residual) /
            max(residual_measure(-gradient), .Machine$double.eps)
        linear_converged <- is.finite(solved$residual) &&
            solved$residual <= linear_tolerance
        if (!is.finite(solved$residual) ||
                solved$residual > linear_acceptance_tolerance) {
            stop(
                'Matrix-free Schur solve failed full-system certification; ',
                'relative residual ', format(solved$residual, digits=5),
                '; acceptance tolerance ',
                format(linear_acceptance_tolerance, digits=5)
            )
        }
    } else if (!isTRUE(solved$converged)) {
        stop(
            'Matrix-free coupled solve failed: ', solved$termination,
            '; relative residual ', format(solved$residual, digits=5)
        )
    } else linear_converged <- TRUE
    step <- solved$solution
    steps <- split_vector(step)
    predictor_steps <- Map(function(assembly, parameter_step) {
        .cdrgam_distributional_sparse_predictor(
            assembly, parameter_step,
            numeric(assembly$observation_count)
        )
    }, assemblies, steps)
    directional_derivative <- sum(gradient * step)
    if (!is.finite(directional_derivative) || directional_derivative >= 0) {
        stop(
            'Matrix-free coupled solve did not produce a descent direction; ',
            'directional derivative ',
            format(directional_derivative, digits=5)
        )
    }
    if (!linear_converged && is.function(progress)) progress(
        'coupled inexact direction eligible',
        residual=format(solved$residual, digits=5),
        forcing_tolerance=format(linear_tolerance, digits=5),
        acceptance_tolerance=format(
            linear_acceptance_tolerance, digits=5
        )
    )
    step_size <- 1
    minimum_step <- 2^-20
    best_change <- Inf
    while (step_size >= minimum_step) {
        candidate_coefficients <- Map(function(current, candidate_step) {
            current + step_size * candidate_step
        }, coefficients, steps)
        candidate_predictors <- Map(function(current, candidate_step) {
            current + step_size * candidate_step
        }, predictors, predictor_steps)
        candidate_value <- objective(
            candidate_coefficients, candidate_predictors
        )
        best_change <- min(best_change, candidate_value - value, na.rm=TRUE)
        if (is.finite(candidate_value) && candidate_value < value) {
            return(list(
                coefficients=candidate_coefficients,
                predictors=candidate_predictors,
                value=candidate_value,
                factors=factors,
                damping=max(vapply(
                    factorizations, `[[`, numeric(1), 'damping'
                )),
                accepted=TRUE,
                step=step_size * step,
                linear_iterations=solved$iterations,
                linear_residual=solved$residual,
                linear_tolerance=linear_tolerance,
                linear_acceptance_tolerance=linear_acceptance_tolerance,
                linear_converged=linear_converged,
                linear_warm_started=solved$warm_started,
                linear_initial_residual=solved$initial_residual,
                linear_solution=solved$solution,
                preconditioner_mode=preconditioner_mode,
                nonlinear_norm=nonlinear_norm,
                directional_derivative=step_size * directional_derivative,
                best_change=best_change,
                numerically_converged=FALSE
            ))
        }
        step_size <- step_size / 2
    }
    list(
        coefficients=coefficients,
        predictors=predictors,
        value=value,
        factors=factors,
        damping=max(vapply(
            factorizations, `[[`, numeric(1), 'damping'
        )),
        accepted=FALSE,
        step=numeric(length(step)),
        linear_iterations=solved$iterations,
        linear_residual=solved$residual,
        linear_tolerance=linear_tolerance,
        linear_acceptance_tolerance=linear_acceptance_tolerance,
        linear_converged=linear_converged,
        linear_warm_started=solved$warm_started,
        linear_initial_residual=solved$initial_residual,
        linear_solution=solved$solution,
        preconditioner_mode=preconditioner_mode,
        nonlinear_norm=nonlinear_norm,
        directional_derivative=directional_derivative,
        best_change=best_change,
        numerically_converged=.cdrgam_gaulss_numerically_converged(
            directional_derivative, best_change, value, minimum_step
        )
    )
}

# Returns the direct Newton step for the joint gaulss system and its factor,
# or NULL when the observed penalized Hessian cannot be factored or the step
# is not a descent direction. `moments` must hold observed information with
# the location-by-scale block. A `previous` factor of the same pattern is
# updated numerically, which skips the symbolic analysis.
.cdrgam_gaulss_newton_step <- function(
        moments, penalties, gradients, dimensions, previous=NULL
) {
    attempt <- .cdrgam_gaulss_newton_attempt(
        moments, penalties, gradients, dimensions, previous
    )
    attempt$step
}

# Returns `step`, the Newton step or NULL, and `reason`, why the step was
# refused: `no cross block`, `not positive definite` (the Cholesky
# factorization failed), `non-finite step`, or `not a descent direction`.
.cdrgam_gaulss_newton_attempt <- function(
        moments, penalties, gradients, dimensions, previous=NULL
) {
    refuse <- function(reason) list(step=NULL, reason=reason)
    information <- moments$information
    if (is.null(information$cross)) return(refuse('no cross block'))
    hessian <- Matrix::forceSymmetric(rbind(
        cbind(information$location + penalties$location, information$cross),
        cbind(Matrix::t(information$cross), information$scale + penalties$scale)
    ), uplo='U')
    gradient <- unlist(gradients, use.names=FALSE)
    attempt <- function(expression) tryCatch(
        withCallingHandlers(
            expression,
            warning=function(warning) stop(conditionMessage(warning))
        ),
        error=function(error) NULL
    )
    solve <- function(factor) -as.numeric(Matrix::solve(factor, gradient))
    # An updated factor keeps the previous symbolic pattern; check the solve
    # so that a changed Hessian pattern falls back to a fresh factorization.
    solved <- function(step) all(is.finite(step)) && sqrt(sum(
        (as.numeric(hessian %*% step) + gradient)^2
    )) <= 1e-8 * max(1, sqrt(sum(gradient^2)))
    factor <- if (!is.null(previous)) attempt(
        .cdrgam_cholmod_factor(hessian, NA, previous=previous)
    )
    step <- if (!is.null(factor)) solve(factor)
    if (is.null(factor) || !solved(step)) {
        factor <- attempt(.cdrgam_cholmod_factor(hessian, NA))
        if (is.null(factor)) return(refuse('not positive definite'))
        step <- solve(factor)
    }
    if (!all(is.finite(step))) return(refuse('non-finite step'))
    if (sum(gradient * step) >= 0) return(refuse('not a descent direction'))
    location <- seq_len(dimensions[['location']])
    list(step=list(
        steps=list(location=step[location], scale=step[-location]),
        factor=factor
    ), reason=NA_character_)
}

# A modified Newton step for when the observed penalized Hessian cannot be
# factored or gives no descent direction. The observed scale and
# location-by-scale curvature is blended toward the expected information,
# whose penalized Hessian is positive definite: the scale block becomes
# E + weight * (O - E) and the cross block weight * C, for the largest weight
# in `weights` that gives a descent step. `observed` holds observed moments
# and `expected` the expected moments at the same coefficients. The location
# block is the same in both. It returns `step`, the step or NULL when no
# weight works; `weight`, the weight used; and `reasons`, named by weight,
# why each larger weight was refused.
.cdrgam_gaulss_blended_newton_step <- function(
        observed, expected, penalties, gradients, dimensions, previous=NULL,
        weights=c(0.5, 0.25)
) {
    reasons <- character()
    if (is.null(observed$information$cross)) {
        return(list(step=NULL, weight=NA_real_, reasons=reasons))
    }
    difference <- observed$information$scale - expected$information$scale
    for (weight in weights) {
        blended <- list(information=list(
            location=expected$information$location,
            scale=expected$information$scale + weight * difference,
            cross=weight * observed$information$cross
        ))
        attempt <- .cdrgam_gaulss_newton_attempt(
            blended, penalties, gradients, dimensions, previous
        )
        if (!is.null(attempt$step)) {
            return(list(step=attempt$step, weight=weight, reasons=reasons))
        }
        reasons[[format(weight)]] <- attempt$reason
    }
    list(step=NULL, weight=NA_real_, reasons=reasons)
}

# Chooses the inner algorithm. `auto` uses `joint`, which factors the full
# penalized Hessian, unless its estimated factor needs more than a quarter of
# `available_bytes`; then it uses the matrix-free `mixed` algorithm. Without
# an estimate, `auto` uses `joint`.
.cdrgam_gaulss_inner_algorithm <- function(
        algorithm='auto', dimension, factor_bytes=NULL, available_bytes=NULL
) {
    algorithm <- match.arg(
        algorithm, c('auto', 'mixed', 'schur', 'alternating', 'joint')
    )
    if (!identical(algorithm, 'auto')) return(algorithm)
    too_large <- length(factor_bytes) == 1L && is.finite(factor_bytes) &&
        length(available_bytes) == 1L && is.finite(available_bytes) &&
        factor_bytes > 0.25 * available_bytes
    if (too_large) 'mixed' else 'joint'
}

# Estimates the bytes of a sparse Cholesky factor of the full penalized gaulss
# Hessian. The Hessian pattern is the union of the location, location-by-scale,
# and scale cross-product patterns of the designs and the penalty patterns.
# Factoring a diagonally dominant matrix with that pattern gives the factor's
# nonzero count without forming the Hessian values.
.cdrgam_gaulss_joint_factor_bytes <- function(assemblies) {
    pattern <- function(X) {
        X <- methods::as(methods::as(X, 'CsparseMatrix'), 'generalMatrix')
        X@x <- rep.int(1, length(X@x))
        X
    }
    location <- pattern(.cdrgam_sparse_design_chunk(
        assemblies$location, seq_len(assemblies$location$observation_count)
    ))
    scale <- pattern(.cdrgam_sparse_design_chunk(
        assemblies$scale, seq_len(assemblies$scale$observation_count)
    ))
    penalty_pattern <- function(assembly) {
        dimension <- assembly$dimension
        output <- Matrix::sparseMatrix(
            i=integer(), j=integer(), x=numeric(), dims=c(dimension, dimension)
        )
        for (component in assembly$penalty_components) {
            output <- output + abs(methods::as(component, 'generalMatrix'))
        }
        output
    }
    structure <- rbind(
        cbind(Matrix::crossprod(location) + penalty_pattern(
            assemblies$location
        ), Matrix::crossprod(location, scale)),
        cbind(Matrix::crossprod(scale, location), Matrix::crossprod(scale) +
            penalty_pattern(assemblies$scale))
    )
    structure <- methods::as(structure, 'generalMatrix')
    structure@x <- rep.int(-1, length(structure@x))
    dominant <- Matrix::forceSymmetric(structure + Matrix::Diagonal(
        nrow(structure), x=diff(structure@p) + 2
    ), uplo='U')
    factor <- Matrix::Cholesky(dominant, perm=TRUE, LDL=FALSE, super=FALSE)
    # A simplicial factor stores one double and one row index per nonzero.
    12 * length(factor@x)
}

.cdrgam_gaulss_forcing_tolerance <- function(
        nonlinear_norm, previous_norm=NA_real_, minimum=1e-6,
        maximum=0.1, gamma=0.9, exponent=1.5
) {
    if (!is.finite(nonlinear_norm) || nonlinear_norm < 0 ||
            !is.finite(previous_norm) || previous_norm <= 0) {
        return(maximum)
    }
    ratio <- nonlinear_norm / previous_norm
    min(maximum, max(minimum, gamma * ratio^exponent))
}

.cdrgam_gaulss_relaxed_forcing_tolerance <- function(
        forcing_tolerance, maximum=0.5
) {
    min(maximum, sqrt(max(0, forcing_tolerance)))
}

.cdrgam_gaulss_retry_delay <- function(consecutive_failures, maximum=8L) {
    consecutive_failures <- max(0L, as.integer(consecutive_failures))
    maximum <- max(0L, as.integer(maximum))
    if (consecutive_failures == 0L || maximum == 0L) return(0L)
    as.integer(min(maximum, 2^min(consecutive_failures - 1L, 30L)))
}

.cdrgam_gaulss_resume_state <- function(
        coefficients, predictors, algorithm, mixed_iterations=0L,
        moment_workers=1L, anderson_states=list(), anderson_residuals=list(),
        anderson_attempts=0L, anderson_acceptances=0L,
        coupled_disabled=FALSE, coupled_failures=0L,
        coupled_consecutive_failures=0L, coupled_retry_delay=0L,
        coupled_linear_solution=NULL, nonlinear_norm=NA_real_
) {
    list(
        parameter_coefficients=coefficients,
        linear_predictors=do.call(cbind, predictors),
        algorithm=algorithm,
        mixed_iterations=as.integer(mixed_iterations),
        moment_workers=as.integer(moment_workers),
        anderson_states=anderson_states,
        anderson_residuals=anderson_residuals,
        anderson_attempts=as.integer(anderson_attempts),
        anderson_acceptances=as.integer(anderson_acceptances),
        coupled_disabled=isTRUE(coupled_disabled),
        coupled_failures=as.integer(coupled_failures),
        coupled_consecutive_failures=as.integer(
            coupled_consecutive_failures
        ),
        coupled_retry_delay=as.integer(coupled_retry_delay),
        coupled_linear_solution=coupled_linear_solution,
        nonlinear_norm=nonlinear_norm
    )
}

.cdrgam_gaulss_solution_resume_state <- function(solution) {
    fields <- c(
        'parameter_coefficients', 'linear_predictors', 'algorithm',
        'mixed_iterations', 'moment_workers', 'anderson_states',
        'anderson_residuals', 'anderson_attempts', 'anderson_acceptances',
        'coupled_disabled', 'coupled_failures',
        'coupled_consecutive_failures', 'coupled_retry_delay',
        'coupled_linear_solution', 'nonlinear_norm'
    )
    solution[intersect(fields, names(solution))]
}

# Finds a step out of a saddle of the penalized gaulss objective along the
# eigenvector of `hessian` with the most negative eigenvalue, signed to point
# downhill. Step lengths from 16 down to 2^-12 are tried and the one with the
# lowest objective is kept if it lowers the objective. Returns the new
# coefficients, or NULL coefficients when no direction curves downward or no
# step helps. The dense eigendecomposition is skipped above `maximum_dimension`
# coefficients.
.cdrgam_gaulss_saddle_step <- function(
        hessian, gradient, coefficients, objective, value,
        maximum_dimension=12000L
) {
    none <- list(coefficients=NULL, eigenvalue=NA_real_, step=NA_real_,
        improvement=NA_real_)
    if (nrow(hessian) > maximum_dimension) return(none)
    decomposition <- tryCatch(
        eigen(as.matrix(hessian), symmetric=TRUE),
        error=function(error) NULL
    )
    if (is.null(decomposition)) return(none)
    last <- length(decomposition$values)
    eigenvalue <- decomposition$values[[last]]
    none$eigenvalue <- eigenvalue
    if (!is.finite(eigenvalue) || eigenvalue >= 0) return(none)
    direction <- decomposition$vectors[, last]
    if (sum(direction * gradient) > 0) direction <- -direction
    dimensions <- lengths(coefficients)
    split <- function(vector) list(
        location=vector[seq_len(dimensions[['location']])],
        scale=vector[dimensions[['location']] +
            seq_len(dimensions[['scale']])]
    )
    current <- unlist(coefficients, use.names=FALSE)
    best <- list(value=value, step=NA_real_, coefficients=NULL)
    for (step in 2^(4:-12)) {
        candidate <- split(current + step * direction)
        candidate_value <- tryCatch(objective(candidate),
            error=function(error) Inf)
        if (is.finite(candidate_value) && candidate_value < best$value) {
            best <- list(value=candidate_value, step=step,
                coefficients=candidate)
        }
    }
    list(
        coefficients=best$coefficients,
        eigenvalue=eigenvalue,
        step=best$step,
        improvement=value - best$value
    )
}

.cdrgam_gaulss_sparse_fixed <- function(
        assemblies, smoothing_parameters, b, tolerance=1e-5,
        relative_tolerance=1e-8, maxit=200L, initial=NULL, cores=1L,
        moment_workers=NULL, schur_rank=6L,
        algorithm=c('auto', 'mixed', 'schur', 'alternating', 'joint'),
        progress=NULL, checkpoint=NULL, saddle_escapes=1L
) {
    notify <- function(event, ...) {
        if (is.function(progress)) progress(event, ...)
        invisible(NULL)
    }
    dimension <- sum(vapply(assemblies, `[[`, integer(1), 'dimension'))
    dimensions <- vapply(assemblies, `[[`, integer(1), 'dimension')
    algorithm <- .cdrgam_gaulss_inner_algorithm(
        match.arg(algorithm), dimension
    )
    counts <- vapply(
        assemblies, function(assembly) length(assembly$penalty_components),
        integer(1)
    )
    location_indices <- seq_len(counts[['location']])
    scale_indices <- counts[['location']] + seq_len(counts[['scale']])
    penalties <- list(
        location=.cdrgam_sparse_penalty(
            assemblies$location, smoothing_parameters[location_indices]
        ),
        scale=.cdrgam_sparse_penalty(
            assemblies$scale, smoothing_parameters[scale_indices]
        )
    )
    y <- assemblies$location$setup$y
    weights <- assemblies$location$setup$w
    if (is.null(weights)) weights <- rep.int(1, length(y))
    cores <- .cdrgam_available_cores(cores)
    requested_moment_workers <- .cdrgam_parallel_plan(
        cores,
        max(1L, ceiling(length(y) / min(
            assemblies$location$crossprod_chunk_size,
            assemblies$scale$crossprod_chunk_size
        ))),
        moment_workers
    )$workers
    resolved_moment_workers <- 1L
    offsets <- lapply(assemblies, function(assembly) {
        value <- assembly$setup$offset
        if (is.null(value)) numeric(length(y)) else value
    })
    objective <- function(coefficients, predictors=NULL) {
        if (is.null(predictors)) {
            predictors <- Map(
                .cdrgam_distributional_sparse_predictor,
                assemblies,
                coefficients,
                offsets
            )
        }
        sigma <- b + exp(predictors$scale)
        if (any(!is.finite(sigma))) return(Inf)
        residual <- y - predictors$location
        sum(weights * (log(sigma) + 0.5 * (residual / sigma)^2)) +
            0.5 * as.numeric(Matrix::crossprod(
                coefficients$location, penalties$location %*% coefficients$location
            )) +
            0.5 * as.numeric(Matrix::crossprod(
                coefficients$scale, penalties$scale %*% coefficients$scale
            ))
    }
    coefficients <- if (!is.null(initial) &&
            is.list(initial$parameter_coefficients)) {
        initial$parameter_coefficients
    } else if (is.list(initial) &&
            all(c('location', 'scale') %in% names(initial))) {
        initial[c('location', 'scale')]
    } else NULL
    valid_initial <- !is.null(coefficients) &&
        length(coefficients$location) == assemblies$location$dimension &&
        length(coefficients$scale) == assemblies$scale$dimension &&
        all(is.finite(unlist(coefficients, use.names=FALSE)))
    notify(
        'solve started',
        algorithm=algorithm,
        dimension=dimension,
        observations=length(y),
        warm_start=valid_initial,
        maximum_iterations=maxit
    )
    resolved_moment_workers <- if (valid_initial &&
            length(initial$moment_workers) == 1L &&
            is.finite(initial$moment_workers)) {
        min(requested_moment_workers, as.integer(initial$moment_workers))
    } else 1L
    calibrate_moment_workers <- function(moments, output_multiplier=1) {
        # Without a measurement the plan is calibrated once; a measurement of
        # the workers' private memory replaces the estimate, so the plan is
        # revised after every parallel moments pass.
        measured <- is.finite(.cdrgam_measured_worker_bytes('gaulss_moments'))
        if (requested_moment_workers <= 1L ||
                (resolved_moment_workers > 1L && !measured)) {
            return(invisible(resolved_moment_workers))
        }
        output_bytes <- sum(vapply(
            c(moments$gradients, moments$information),
            function(value) if (is.null(value)) 0 else utils::object.size(value),
            numeric(1)
        )) * output_multiplier
        plan <- .cdrgam_memory_parallel_plan(
            cores=cores,
            tasks=max(1L, moments$chunks),
            workers=requested_moment_workers,
            per_worker_bytes=max(1, 2 * output_bytes),
            memory_fraction=0.35,
            reserve_bytes=1024^3,
            label='gaulss_moments'
        )
        resolved_moment_workers <<- plan$workers
        invisible(resolved_moment_workers)
    }
    retained_predictors <- if (valid_initial &&
            is.matrix(initial$linear_predictors) &&
            nrow(initial$linear_predictors) == length(y) &&
            all(c('location', 'scale') %in%
                colnames(initial$linear_predictors)) &&
            all(is.finite(initial$linear_predictors))) {
        list(
            location=initial$linear_predictors[, 'location'],
            scale=initial$linear_predictors[, 'scale']
        )
    } else NULL
    retained_factors <- if (valid_initial &&
            is.list(initial$inner_factors) &&
            all(c('location', 'scale') %in% names(initial$inner_factors))) {
        initial$inner_factors
    } else list(location=NULL, scale=NULL)
    if (!valid_initial) {
        notify('initialization started')
        initial_sigma <- sqrt(stats::weighted.mean(
            (y - stats::weighted.mean(y, weights))^2, weights
        ))
        initial_eta_scale <- rep.int(
            log(max(initial_sigma - b, 1e-4)), length(y)
        )
        coefficients <- list(
            location=numeric(assemblies$location$dimension),
            scale=numeric(assemblies$scale$dimension)
        )
        predictors <- list(
            location=offsets$location,
            scale=initial_eta_scale
        )
        q <- exp(predictors$scale)
        sigma <- b + q
        initial_moments_started <- proc.time()[['elapsed']]
        moments <- .cdrgam_gaulss_sparse_moments(
            assemblies, coefficients, sigma, q, y - predictors$location,
            weights, parameters='location'
        )
        notify(
            'initial moments complete',
            seconds=format(
                proc.time()[['elapsed']] - initial_moments_started,
                digits=5
            ),
            chunks=moments$chunks
        )
        calibrate_moment_workers(moments, output_multiplier=2)
        location_system <- Matrix::forceSymmetric(
            moments$information$location + penalties$location, uplo='U'
        )
        location_rhs <- -moments$gradients$location
        factor_location <- .cdrgam_gaulss_step_factor(
            location_system, assemblies$location$supernodal
        )$factor
        coefficients$location <- as.numeric(
            .cdr_factor_solve(factor_location, location_rhs)
        )
        scale_system <- NULL
        scale_rhs <- numeric(assemblies$scale$dimension)
        scale_starts <- seq.int(
            1L, length(y), by=assemblies$scale$crossprod_chunk_size
        )
        notify('initial scale system started', chunks=length(scale_starts))
        scale_started <- proc.time()[['elapsed']]
        for (chunk_index in seq_along(scale_starts)) {
            start <- scale_starts[[chunk_index]]
            rows <- start:min(
                length(y),
                start + assemblies$scale$crossprod_chunk_size - 1L
            )
            X <- .cdrgam_sparse_design_chunk(assemblies$scale, rows)
            part <- Matrix::crossprod(
                Matrix::Diagonal(x=sqrt(weights[rows])) %*% X
            )
            scale_system <- if (is.null(scale_system)) {
                part
            } else scale_system + part
            scale_rhs <- scale_rhs + as.numeric(Matrix::crossprod(
                X,
                weights[rows] *
                    (initial_eta_scale[rows] - offsets$scale[rows])
            ))
            notify(
                'initial scale chunk complete',
                chunk=chunk_index,
                chunks=length(scale_starts),
                seconds=format(
                    proc.time()[['elapsed']] - scale_started,
                    digits=5
                )
            )
        }
        scale_system <- Matrix::forceSymmetric(
            scale_system + penalties$scale, uplo='U'
        )
        factor_scale <- .cdrgam_gaulss_step_factor(
            scale_system, assemblies$scale$supernodal
        )$factor
        coefficients$scale <- as.numeric(
            .cdr_factor_solve(factor_scale, scale_rhs)
        )
        notify(
            'initialization complete',
            seconds=format(
                proc.time()[['elapsed']] - initial_moments_started,
                digits=5
            )
        )
    }
    predictors <- if (!is.null(retained_predictors)) {
        retained_predictors
    } else Map(
        .cdrgam_distributional_sparse_predictor,
        assemblies,
        coefficients,
        offsets
    )
    value <- objective(coefficients, predictors)
    if (!is.finite(value) && valid_initial) {
        return(.cdrgam_gaulss_sparse_fixed(
            assemblies, smoothing_parameters, b,
            tolerance=tolerance, relative_tolerance=relative_tolerance,
            maxit=maxit, initial=NULL,
            cores=cores, moment_workers=moment_workers,
            schur_rank=schur_rank, algorithm=algorithm, progress=progress,
            checkpoint=checkpoint
        ))
    }
    converged <- FALSE
    gradient_norm <- Inf
    termination <- 'iteration limit'
    step_norm <- NA_real_
    directional_derivative <- NA_real_
    best_line_search_change <- NA_real_
    step_mode <- NA_character_
    linear_iterations <- 0L
    linear_residual <- NA_real_
    linear_tolerance <- NA_real_
    linear_acceptance_tolerance <- NA_real_
    linear_converged <- NA
    linear_warm_started <- FALSE
    linear_initial_residual <- NA_real_
    linear_preconditioner <- NA_character_
    relative_reduction <- Inf
    relative_predicted_reduction <- Inf
    anderson_states <- if (valid_initial &&
            is.list(initial$anderson_states)) {
        initial$anderson_states
    } else list()
    anderson_residuals <- if (valid_initial &&
            is.list(initial$anderson_residuals)) {
        initial$anderson_residuals
    } else list()
    anderson_attempts <- if (valid_initial &&
            length(initial$anderson_attempts) == 1L &&
            is.finite(initial$anderson_attempts)) {
        as.integer(initial$anderson_attempts)
    } else 0L
    anderson_acceptances <- if (valid_initial &&
            length(initial$anderson_acceptances) == 1L &&
            is.finite(initial$anderson_acceptances)) {
        as.integer(initial$anderson_acceptances)
    } else 0L
    maximum_damping <- 0
    # Smallest line-search step size accepted, as a fraction of the proposed
    # step; recorded for diagnostics only.
    minimum_step_size <- 1
    factor_location <- retained_factors$location
    factor_scale <- retained_factors$scale
    factor_joint <- NULL
    coupled_disabled <- !identical(algorithm, 'schur') && valid_initial &&
        isTRUE(initial$coupled_disabled)
    coupled_failures <- if (valid_initial &&
            length(initial$coupled_failures) == 1L &&
            is.finite(initial$coupled_failures)) {
        as.integer(initial$coupled_failures)
    } else 0L
    coupled_consecutive_failures <- if (valid_initial &&
            length(initial$coupled_consecutive_failures) == 1L &&
            is.finite(initial$coupled_consecutive_failures)) {
        as.integer(initial$coupled_consecutive_failures)
    } else 0L
    coupled_retry_delay <- if (identical(algorithm, 'schur') &&
            valid_initial &&
            length(initial$coupled_retry_delay) == 1L &&
            is.finite(initial$coupled_retry_delay) &&
            initial$coupled_retry_delay >= 0) {
        as.integer(initial$coupled_retry_delay)
    } else 0L
    nonlinear_norm <- if (valid_initial &&
            length(initial$nonlinear_norm) == 1L &&
            is.finite(initial$nonlinear_norm) &&
            initial$nonlinear_norm >= 0) {
        initial$nonlinear_norm
    } else NA_real_
    coupled_linear_solution <- if (valid_initial &&
            length(initial$coupled_linear_solution) == dimension &&
            all(is.finite(initial$coupled_linear_solution))) {
        as.numeric(initial$coupled_linear_solution)
    } else NULL
    mixed_iteration_offset <- if (valid_initial &&
            initial$algorithm %in% c('mixed', 'schur') &&
            length(initial$mixed_iterations) == 1L &&
            is.finite(initial$mixed_iterations)) {
        as.integer(initial$mixed_iterations)
    } else 0L
    # The joint algorithm takes direct Newton steps on the observed penalized
    # Hessian, including the location-by-scale block, after two Fisher steps.
    # A Hessian that cannot be factored, or a step that does not descend,
    # is retried with the observed scale and cross curvature blended toward
    # the expected information, and otherwise falls back to the Fisher step.
    # After three consecutive fallbacks, Newton steps pause for 2, 4, 8, then
    # at most 16 Fisher iterations before the next attempt, because Newton steps often fail far from the
    # optimum and succeed once Fisher steps have moved closer.
    newton_failures <- 0L
    newton_retry_delay <- 0L
    newton_steps <- 0L
    newton_factor <- NULL
    for (iteration in seq_len(maxit)) {
        global_iteration <- mixed_iteration_offset + iteration
        if (is.function(checkpoint)) checkpoint(
            .cdrgam_gaulss_resume_state(
                coefficients, predictors, algorithm,
                mixed_iterations=global_iteration - 1L,
                moment_workers=resolved_moment_workers,
                anderson_states=anderson_states,
                anderson_residuals=anderson_residuals,
                anderson_attempts=anderson_attempts,
                anderson_acceptances=anderson_acceptances,
                coupled_disabled=coupled_disabled,
                coupled_failures=coupled_failures,
                coupled_consecutive_failures=
                    coupled_consecutive_failures,
                coupled_retry_delay=coupled_retry_delay,
                coupled_linear_solution=coupled_linear_solution,
                nonlinear_norm=nonlinear_norm
            )
        )
        coupled_eligible <- algorithm %in% c('mixed', 'schur') &&
            global_iteration > 2L && !coupled_disabled
        coupled_step <- coupled_eligible && coupled_retry_delay <= 0L
        newton_step <- identical(algorithm, 'joint') &&
            global_iteration > 2L && newton_retry_delay <= 0L
        if (!newton_step && newton_retry_delay > 0L) {
            newton_retry_delay <- newton_retry_delay - 1L
        }
        if (coupled_eligible && !coupled_step) {
            notify(
                'coupled update skipped',
                iteration=global_iteration,
                retry_delay=coupled_retry_delay
            )
            coupled_retry_delay <- max(0L, coupled_retry_delay - 1L)
        }
        notify(
            'iteration started',
            iteration=global_iteration,
            objective=format(value, digits=10),
            coupled=coupled_step,
            moment_workers=resolved_moment_workers
        )
        q <- exp(predictors$scale)
        sigma <- b + q
        residual <- y - predictors$location
        moments_started <- proc.time()[['elapsed']]
        notify(
            'moments started',
            iteration=mixed_iteration_offset + iteration,
            coupled=coupled_step,
            workers=resolved_moment_workers
        )
        moments <- .cdrgam_gaulss_sparse_moments(
            assemblies, coefficients, sigma, q, residual, weights,
            include_observed=coupled_step || newton_step,
            include_cross=newton_step,
            workers=resolved_moment_workers,
            blas_threads=max(1L, cores %/% resolved_moment_workers)
        )
        notify(
            'moments complete',
            iteration=mixed_iteration_offset + iteration,
            seconds=format(
                proc.time()[['elapsed']] - moments_started, digits=5
            ),
            chunks=moments$chunks,
            workers=resolved_moment_workers
        )
        calibrate_moment_workers(moments)
        gradients <- list(
            location=moments$gradients$location +
                as.numeric(penalties$location %*% coefficients$location),
            scale=moments$gradients$scale +
                as.numeric(penalties$scale %*% coefficients$scale)
        )
        gradient_norm <- max(abs(unlist(gradients, use.names=FALSE)))
        if (gradient_norm < tolerance) {
            converged <- TRUE
            termination <- 'score tolerance'
            break
        }
        coupled_failed <- FALSE
        if (coupled_step) {
            coupled_value <- value
            requested_preconditioner <- if (identical(
                algorithm, 'schur'
            )) 'schur' else 'diagonal'
            coupled_progress <- function(event, ...) notify(
                event,
                inner_iteration=mixed_iteration_offset + iteration,
                ...
            )
            coupled_update <- tryCatch(
                .cdrgam_gaulss_coupled_update(
                    assemblies, coefficients, predictors, gradients,
                    moments, penalties,
                    list(location=factor_location, scale=factor_scale),
                    weights * 2 * q * residual / sigma^3,
                    objective, value,
                    workers=requested_moment_workers,
                    blas_threads=max(1L, cores %/% requested_moment_workers),
                    previous_nonlinear_norm=nonlinear_norm,
                    initial_solution=coupled_linear_solution,
                    preconditioner_mode=requested_preconditioner,
                    schur_rank=schur_rank,
                    progress=coupled_progress
                ),
                error=function(error) {
                    notify(
                        'coupled update failed',
                        iteration=mixed_iteration_offset + iteration,
                        reason=conditionMessage(error)
                    )
                    NULL
                }
            )
            if (!is.null(coupled_update)) {
                factor_location <- coupled_update$factors$location
                factor_scale <- coupled_update$factors$scale
                maximum_damping <- max(
                    maximum_damping, coupled_update$damping
                )
                step_norm <- max(abs(coupled_update$step))
                directional_derivative <-
                    coupled_update$directional_derivative
                best_line_search_change <- coupled_update$best_change
                linear_iterations <- coupled_update$linear_iterations
                linear_residual <- coupled_update$linear_residual
                linear_tolerance <- coupled_update$linear_tolerance
                linear_acceptance_tolerance <-
                    coupled_update$linear_acceptance_tolerance
                linear_converged <- coupled_update$linear_converged
                linear_warm_started <- coupled_update$linear_warm_started
                linear_initial_residual <-
                    coupled_update$linear_initial_residual
                linear_preconditioner <-
                    coupled_update$preconditioner_mode
                nonlinear_norm <- coupled_update$nonlinear_norm
                step_mode <- 'coupled'
                if (coupled_update$accepted) {
                    coupled_consecutive_failures <- 0L
                    coupled_retry_delay <- 0L
                    coupled_linear_solution <-
                        coupled_update$linear_solution
                    coefficients <- coupled_update$coefficients
                    predictors <- coupled_update$predictors
                    value <- coupled_update$value
                    relative <- .cdrgam_gaulss_relative_convergence(
                        coupled_value,
                        value,
                        directional_derivative,
                        relative_tolerance
                    )
                    relative_reduction <- relative$actual
                    relative_predicted_reduction <- relative$predicted
                    notify(
                        'iteration complete',
                        iteration=mixed_iteration_offset + iteration,
                        mode='coupled',
                        objective=format(value, digits=10),
                        gradient=format(gradient_norm, digits=5),
                        linear_iterations=linear_iterations,
                        linear_residual=format(linear_residual, digits=5),
                        linear_tolerance=format(linear_tolerance, digits=5),
                        linear_acceptance_tolerance=format(
                            linear_acceptance_tolerance, digits=5
                        ),
                        linear_converged=linear_converged,
                        linear_warm_start=linear_warm_started,
                        linear_preconditioner=linear_preconditioner,
                        linear_initial_residual=format(
                            linear_initial_residual, digits=5
                        ),
                        relative_reduction=format(
                            relative_reduction, digits=5
                        ),
                        relative_predicted_reduction=format(
                            relative_predicted_reduction, digits=5
                        )
                    )
                    if (isTRUE(relative$converged)) {
                        converged <- TRUE
                        termination <- 'relative objective tolerance'
                        break
                    }
                    next
                }
                if (coupled_update$numerically_converged) {
                    converged <- TRUE
                    termination <- 'numerical precision'
                    break
                }
            }
            coupled_failures <- coupled_failures + 1L
            coupled_consecutive_failures <-
                coupled_consecutive_failures + 1L
            coupled_linear_solution <- NULL
            if (identical(algorithm, 'schur')) {
                coupled_retry_delay <- .cdrgam_gaulss_retry_delay(
                    coupled_consecutive_failures
                )
            } else {
                coupled_disabled <- coupled_consecutive_failures >= 3L
            }
            notify(
                if (coupled_disabled) {
                    'coupled updates disabled'
                } else 'coupled update deferred',
                iteration=mixed_iteration_offset + iteration,
                failures=coupled_failures,
                consecutive_failures=coupled_consecutive_failures,
                retry_delay=coupled_retry_delay,
                reason=if (is.null(coupled_update)) {
                    'bounded Krylov probe failed'
                } else 'coupled line search rejected the probe direction'
            )
            coupled_failed <- TRUE
        }
        if (algorithm %in% c('alternating', 'mixed', 'schur')) {
            block_started <- proc.time()[['elapsed']]
            iteration_value <- value
            iteration_coefficients <- unlist(coefficients, use.names=FALSE)
            notify(
                'alternating update started',
                iteration=mixed_iteration_offset + iteration
            )
            location_update <- .cdrgam_gaulss_block_update(
                'location', assemblies$location, coefficients, predictors,
                gradients$location, moments$information$location,
                penalties$location, factor_location, objective, value
            )
            coefficients <- location_update$coefficients
            predictors <- location_update$predictors
            value <- location_update$value
            factor_location <- location_update$factor

            q <- exp(predictors$scale)
            sigma <- b + q
            residual <- y - predictors$location
            scale_moments <- .cdrgam_gaulss_sparse_moments(
                assemblies, coefficients, sigma, q, residual, weights,
                include_information=coupled_step,
                workers=resolved_moment_workers,
                blas_threads=max(1L, cores %/% resolved_moment_workers),
                parameters='scale'
            )
            scale_gradient <- scale_moments$gradients$scale +
                as.numeric(penalties$scale %*% coefficients$scale)
            scale_update <- .cdrgam_gaulss_block_update(
                'scale', assemblies$scale, coefficients, predictors,
                scale_gradient,
                if (coupled_step) {
                    scale_moments$information$scale
                } else moments$information$scale,
                penalties$scale, factor_scale, objective, value
            )
            coefficients <- scale_update$coefficients
            predictors <- scale_update$predictors
            value <- scale_update$value
            factor_scale <- scale_update$factor

            accepted <- c(
                location=location_update$accepted,
                scale=scale_update$accepted
            )
            maximum_damping <- max(
                maximum_damping,
                location_update$damping,
                scale_update$damping
            )
            accepted_steps <- c(location_update$step, scale_update$step)
            step_norm <- max(abs(accepted_steps))
            directional_derivative <-
                sum(gradients$location * location_update$step) +
                sum(scale_gradient * scale_update$step)
            best_line_search_change <- min(
                location_update$best_change,
                scale_update$best_change,
                na.rm=TRUE
            )
            accepted_names <- names(accepted)[accepted]
            step_mode <- if (length(accepted_names)) {
                paste0(
                    if (coupled_failed) 'coupled-fallback-' else {
                        'alternating-'
                    },
                    paste(accepted_names, collapse='-')
                )
            } else 'alternating-none'
            if (!any(accepted)) {
                numerical <- c(
                    location_update$numerically_converged,
                    scale_update$numerically_converged
                )
                if (all(numerical)) {
                    converged <- TRUE
                    termination <- 'numerical precision'
                } else {
                    termination <- 'alternating line search failed'
                }
                break
            }
            mapped_coefficients <- unlist(coefficients, use.names=FALSE)
            acceleration_eligible <- identical(algorithm, 'alternating') ||
                coupled_disabled
            if (acceleration_eligible) {
                anderson_states <- c(
                    anderson_states, list(iteration_coefficients)
                )
                anderson_residuals <- c(
                    anderson_residuals,
                    list(mapped_coefficients - iteration_coefficients)
                )
                retained <- tail(seq_along(anderson_states), 3L)
                anderson_states <- anderson_states[retained]
                anderson_residuals <- anderson_residuals[retained]
            } else {
                anderson_states <- list()
                anderson_residuals <- list()
            }
            global_iteration <- mixed_iteration_offset + iteration
            attempt_acceleration <- acceleration_eligible &&
                length(anderson_states) >= 3L &&
                global_iteration %% 3L == 0L
            if (attempt_acceleration) {
                anderson_attempts <- anderson_attempts + 1L
                candidate_vector <- .cdrgam_anderson_candidate(
                    anderson_states,
                    anderson_residuals,
                    dimensions,
                    depth=2L
                )
                if (!is.null(candidate_vector)) {
                    candidate_coefficients <- list(
                        location=candidate_vector[
                            seq_len(dimensions[['location']])
                        ],
                        scale=tail(candidate_vector, dimensions[['scale']])
                    )
                    candidate_predictors <- Map(
                        .cdrgam_distributional_sparse_predictor,
                        assemblies,
                        candidate_coefficients,
                        offsets
                    )
                    candidate_value <- objective(
                        candidate_coefficients, candidate_predictors
                    )
                    if (is.finite(candidate_value) &&
                            candidate_value < value) {
                        coefficients <- candidate_coefficients
                        predictors <- candidate_predictors
                        value <- candidate_value
                        best_line_search_change <- min(
                            best_line_search_change,
                            candidate_value - iteration_value
                        )
                        accepted_step <-
                            candidate_vector - iteration_coefficients
                        directional_derivative <- sum(
                            unlist(gradients, use.names=FALSE) * accepted_step
                        )
                        step_norm <- max(abs(accepted_step))
                        step_mode <- paste0(step_mode, '-anderson')
                        anderson_acceptances <- anderson_acceptances + 1L
                    }
                }
            }
            relative <- .cdrgam_gaulss_relative_convergence(
                iteration_value,
                value,
                directional_derivative,
                relative_tolerance
            )
            relative_reduction <- relative$actual
            relative_predicted_reduction <- relative$predicted
            notify(
                'iteration complete',
                iteration=mixed_iteration_offset + iteration,
                mode=step_mode,
                seconds=format(
                    proc.time()[['elapsed']] - block_started, digits=5
                ),
                objective=format(value, digits=10),
                gradient=format(gradient_norm, digits=5),
                relative_reduction=format(relative_reduction, digits=5),
                relative_predicted_reduction=format(
                    relative_predicted_reduction, digits=5
                ),
                anderson_attempts=anderson_attempts,
                anderson_acceptances=anderson_acceptances
            )
            if (isTRUE(relative$converged)) {
                converged <- TRUE
                termination <- 'relative objective tolerance'
                break
            }
            next
        }
        newton_attempt <- if (newton_step) .cdrgam_gaulss_newton_attempt(
            moments, penalties, gradients, dimensions, newton_factor
        )
        newton <- newton_attempt$step
        if (newton_step && is.null(newton)) {
            observed <- moments
            # The Fisher step needs the expected scale information.
            moments <- .cdrgam_gaulss_sparse_moments(
                assemblies, coefficients, sigma, q, residual, weights,
                workers=resolved_moment_workers,
                blas_threads=max(1L, cores %/% resolved_moment_workers)
            )
            blended <- .cdrgam_gaulss_blended_newton_step(
                observed, moments, penalties, gradients, dimensions,
                newton_factor
            )
            newton <- blended$step
            if (is.null(newton)) {
                newton_failures <- newton_failures + 1L
                if (newton_failures >= 3L) {
                    newton_retry_delay <- as.integer(min(16L,
                        2L^min(4L, newton_failures - 2L)))
                }
            }
            notify(
                'Newton step rejected',
                iteration=global_iteration,
                failures=newton_failures,
                retry_delay=newton_retry_delay,
                reason=newton_attempt$reason,
                blended_weight=if (is.null(newton)) 'none' else blended$weight,
                blended_reasons=if (length(blended$reasons)) paste(
                    paste0(names(blended$reasons), ': ', blended$reasons),
                    collapse='; '
                ) else 'none'
            )
            rm(observed)
        }
        if (!is.null(newton)) {
            newton_factor <- newton$factor
            newton_failures <- 0L
            newton_steps <- newton_steps + 1L
            steps <- newton$steps
        } else {
            systems <- list(
                location=Matrix::forceSymmetric(
                    moments$information$location + penalties$location,
                    uplo='U'
                ),
                scale=Matrix::forceSymmetric(
                    moments$information$scale + penalties$scale,
                    uplo='U'
                )
            )
            location_factorization <- .cdrgam_gaulss_step_factor(
                systems$location,
                assemblies$location$supernodal,
                factor_location
            )
            scale_factorization <- .cdrgam_gaulss_step_factor(
                systems$scale,
                assemblies$scale$supernodal,
                factor_scale
            )
            factor_location <- location_factorization$factor
            factor_scale <- scale_factorization$factor
            maximum_damping <- max(
                maximum_damping,
                location_factorization$damping,
                scale_factorization$damping
            )
            steps <- list(
                location=-as.numeric(.cdr_factor_solve(
                    factor_location, gradients$location
                )),
                scale=-as.numeric(.cdr_factor_solve(
                    factor_scale, gradients$scale
                ))
            )
        }
        gradient_vector <- unlist(gradients, use.names=FALSE)
        step_vector <- unlist(steps, use.names=FALSE)
        step_norm <- max(abs(step_vector))
        directional_derivative <- sum(gradient_vector * step_vector)
        predictor_steps <- Map(function(assembly, step) {
            .cdrgam_distributional_sparse_predictor(
                assembly,
                step,
                numeric(assembly$observation_count)
            )
        }, assemblies, steps)
        step_size <- 1
        minimum_step <- 2^-20
        accepted <- FALSE
        step_mode <- if (!is.null(newton)) 'newton' else 'joint'
        accepted_step <- NULL
        best_line_search_change <- Inf
        while (step_size >= minimum_step) {
            candidate <- Map(function(current, step) {
                current + step_size * step
            }, coefficients, steps)
            candidate_predictors <- Map(function(current, step) {
                current + step_size * step
            }, predictors, predictor_steps)
            candidate_value <- objective(candidate, candidate_predictors)
            best_line_search_change <- min(
                best_line_search_change, candidate_value - value,
                na.rm=TRUE
            )
            if (is.finite(candidate_value) && candidate_value < value) {
                coefficients <- candidate
                predictors <- candidate_predictors
                value <- candidate_value
                accepted <- TRUE
                accepted_step <- step_size * step_vector
                minimum_step_size <- min(minimum_step_size, step_size)
                break
            }
            step_size <- step_size / 2
        }
        if (!accepted) {
            block_derivatives <- vapply(names(steps), function(parameter) {
                sum(gradients[[parameter]] * steps[[parameter]])
            }, numeric(1))
            for (parameter in names(sort(block_derivatives))) {
                block_step_size <- 1
                while (block_step_size >= minimum_step) {
                    candidate <- coefficients
                    candidate_predictors <- predictors
                    candidate[[parameter]] <- coefficients[[parameter]] +
                        block_step_size * steps[[parameter]]
                    candidate_predictors[[parameter]] <-
                        predictors[[parameter]] +
                        block_step_size * predictor_steps[[parameter]]
                    candidate_value <- objective(
                        candidate, candidate_predictors
                    )
                    best_line_search_change <- min(
                        best_line_search_change,
                        candidate_value - value,
                        na.rm=TRUE
                    )
                    if (is.finite(candidate_value) && candidate_value < value) {
                        coefficients <- candidate
                        predictors <- candidate_predictors
                        value <- candidate_value
                        accepted <- TRUE
                        step_mode <- paste0(parameter, '-only')
                        accepted_step <- numeric(length(step_vector))
                        parameter_offset <- if (identical(
                                parameter, 'location'
                            )) 0L else length(steps$location)
                        indices <- parameter_offset +
                            seq_along(steps[[parameter]])
                        accepted_step[indices] <-
                            block_step_size * steps[[parameter]]
                        minimum_step_size <- min(
                            minimum_step_size, block_step_size
                        )
                        break
                    }
                    block_step_size <- block_step_size / 2
                }
                if (accepted) break
            }
        }
        if (accepted && max(abs(accepted_step)) < tolerance / 100) {
            converged <- TRUE
            termination <- 'step tolerance'
            break
        }
        if (!accepted) {
            if (.cdrgam_gaulss_numerically_converged(
                    directional_derivative,
                    best_line_search_change,
                    value,
                    minimum_step
                )) {
                converged <- TRUE
                termination <- 'numerical precision'
                break
            }
            termination <- 'line search failed'
            break
        }
    }
    q <- exp(predictors$scale)
    sigma <- b + q
    residual <- y - predictors$location
    notify(
        'final Hessian moments started',
        iterations=iteration,
        termination=termination
    )
    final_started <- proc.time()[['elapsed']]
    observed <- .cdrgam_gaulss_sparse_moments(
        assemblies, coefficients, sigma, q, residual, weights,
        include_observed=TRUE,
        workers=resolved_moment_workers,
        blas_threads=max(1L, cores %/% resolved_moment_workers)
    )
    notify(
        'final Hessian moments complete',
        seconds=format(proc.time()[['elapsed']] - final_started, digits=5),
        chunks=observed$chunks
    )
    likelihood_hessian <- rbind(
        cbind(observed$information$location, observed$information$cross),
        cbind(
            Matrix::t(observed$information$cross),
            observed$information$scale
        )
    )
    penalty <- Matrix::bdiag(penalties$location, penalties$scale)
    hessian <- Matrix::forceSymmetric(
        likelihood_hessian + penalty, uplo='U'
    )
    joint_factorization <- .cdrgam_gaulss_step_factor(
        hessian,
        assemblies$location$supernodal || assemblies$scale$supernodal,
        factor_joint
    )
    joint_factor <- joint_factorization$factor
    maximum_damping <- max(maximum_damping, joint_factorization$damping)
    # The penalized objective decrease a full Newton step would predict from
    # the returned coefficients, half of g' H^-1 g with the observed Hessian.
    # It is in objective units, so it does not depend on how coefficients are
    # scaled. Recorded for diagnostics; it does not affect termination. When
    # the Hessian needed damping to factor, it uses the damped Hessian.
    final_gradient <- c(
        observed$gradients$location +
            as.numeric(penalties$location %*% coefficients$location),
        observed$gradients$scale +
            as.numeric(penalties$scale %*% coefficients$scale)
    )
    newton_decrement <- tryCatch(
        sum(final_gradient * as.numeric(
            .cdr_factor_solve(joint_factor, final_gradient)
        )) / 2,
        error=function(error) NA_real_
    )
    notify(
        'solve complete',
        iterations=iteration,
        converged=converged,
        termination=termination,
        objective=format(value, digits=10),
        gradient=format(gradient_norm, digits=5),
        final_gradient=format(max(abs(final_gradient)), digits=5),
        newton_decrement=format(newton_decrement, digits=5),
        minimum_step_size=format(minimum_step_size, digits=5),
        final_damping=format(joint_factorization$damping, digits=5),
        maximum_damping=format(maximum_damping, digits=5)
    )
    # A Hessian that needs damping to factor is not positive definite, so
    # the returned point is not a minimum: some direction still curves
    # downward, and the damped log-determinant would misstate the Laplace
    # criterion. The solve steps along the most negative curvature direction
    # and continues. If it still ends damped, it reports no convergence, and
    # the caller tries another start or rejects the evaluation.
    escape <- NULL
    if (joint_factorization$damping > 0 && saddle_escapes > 0L) {
        escape <- .cdrgam_gaulss_saddle_step(
            hessian, final_gradient, coefficients, objective, value
        )
        notify(
            'saddle escape',
            accepted=!is.null(escape$coefficients),
            eigenvalue=format(escape$eigenvalue, digits=5),
            step=format(escape$step, digits=5),
            improvement=format(escape$improvement, digits=5)
        )
        if (!is.null(escape$coefficients)) {
            continued <- .cdrgam_gaulss_sparse_fixed(
                assemblies, smoothing_parameters, b, tolerance=tolerance,
                relative_tolerance=relative_tolerance, maxit=maxit,
                initial=escape$coefficients, cores=cores,
                moment_workers=moment_workers, schur_rank=schur_rank,
                algorithm=algorithm, progress=progress, checkpoint=checkpoint,
                saddle_escapes=saddle_escapes - 1L
            )
            continued$iterations <- continued$iterations + iteration
            continued$maximum_damping <- max(
                continued$maximum_damping, maximum_damping
            )
            continued$saddle_escapes <- 1L + if (is.null(
                continued$saddle_escapes
            )) 0L else continued$saddle_escapes
            return(continued)
        }
    }
    if (joint_factorization$damping > 0) {
        converged <- FALSE
        termination <- 'indefinite Hessian'
        notify(
            'solve not converged',
            termination=termination,
            final_damping=format(joint_factorization$damping, digits=5)
        )
    }
    list(
        coefficients=unlist(coefficients, use.names=FALSE),
        parameter_coefficients=coefficients,
        linear_predictors=do.call(cbind, predictors),
        fitted_values=cbind(location=predictors$location, scale=1 / sigma),
        sigma=sigma,
        residuals=residual,
        objective=value,
        likelihood_hessian=likelihood_hessian,
        hessian=hessian,
        factor=joint_factor,
        penalty=penalty,
        parameter_penalties=penalties,
        inner_factors=list(
            location=factor_location,
            scale=factor_scale
        ),
        converged=converged,
        iterations=iteration,
        newton_steps=newton_steps,
        gradient_norm=gradient_norm,
        termination=termination,
        step_norm=step_norm,
        newton_decrement=newton_decrement,
        minimum_step_size=minimum_step_size,
        final_damping=joint_factorization$damping,
        saddle_escapes=0L,
        directional_derivative=directional_derivative,
        best_line_search_change=best_line_search_change,
        step_mode=step_mode,
        linear_iterations=linear_iterations,
        linear_residual=linear_residual,
        linear_tolerance=linear_tolerance,
        linear_acceptance_tolerance=linear_acceptance_tolerance,
        linear_converged=linear_converged,
        linear_warm_started=linear_warm_started,
        linear_initial_residual=linear_initial_residual,
        linear_preconditioner=linear_preconditioner,
        coupled_linear_solution=coupled_linear_solution,
        relative_reduction=relative_reduction,
        relative_predicted_reduction=relative_predicted_reduction,
        relative_tolerance=relative_tolerance,
        anderson_attempts=anderson_attempts,
        anderson_acceptances=anderson_acceptances,
        anderson_states=anderson_states,
        anderson_residuals=anderson_residuals,
        nonlinear_norm=nonlinear_norm,
        maximum_damping=maximum_damping,
        prior_weights=weights,
        chunks=observed$chunks,
        moment_workers=resolved_moment_workers,
        algorithm=algorithm,
        coupled_disabled=coupled_disabled,
        coupled_failures=coupled_failures,
        coupled_consecutive_failures=coupled_consecutive_failures,
        coupled_retry_delay=coupled_retry_delay,
        mixed_iterations=if (algorithm %in% c('mixed', 'schur')) {
            mixed_iteration_offset + iteration
        } else 0L,
        warm_started=valid_initial
    )
}

.cdrgam_sparse_row_inner <- function(design, coefficient_by_row) {
    coefficient_by_row <- as.matrix(coefficient_by_row)
    if (ncol(design) != nrow(coefficient_by_row) ||
            nrow(design) != ncol(coefficient_by_row)) {
        stop('Row-inner-product dimensions do not match')
    }
    if (!methods::is(design, 'sparseMatrix')) {
        return(rowSums(design * t(coefficient_by_row)))
    }
    entries <- Matrix::summary(design)
    if (!nrow(entries)) return(numeric(nrow(design)))
    values <- entries$x * coefficient_by_row[cbind(
        entries$j, entries$i
    )]
    summed <- rowsum(values, entries$i, reorder=FALSE)
    output <- numeric(nrow(design))
    output[as.integer(rownames(summed))] <- summed[, 1L]
    output
}

.cdrgam_gaulss_sparse_qncv <- function(
        assemblies, solution, gamma=1, batch_size=NULL,
        coefficient_derivatives=NULL, hessian_derivatives=NULL,
        workers=1L, blas_threads=1L, resume=NULL, checkpoint=NULL
) {
    if (length(gamma) != 1L || !is.numeric(gamma) ||
            !is.finite(gamma) || gamma <= 0) {
        stop('gamma must be one positive finite number')
    }
    dimensions <- vapply(assemblies, `[[`, integer(1), 'dimension')
    ranges <- split(seq_len(sum(dimensions)), rep(names(dimensions), dimensions))
    derivative_count <- if (is.null(coefficient_derivatives)) 0L else {
        coefficient_derivatives <- as.matrix(coefficient_derivatives)
        ncol(coefficient_derivatives)
    }
    if (derivative_count && (
            nrow(coefficient_derivatives) != sum(dimensions) ||
            length(hessian_derivatives) != derivative_count)) {
        stop('QNCV derivatives do not match the joint sparse system')
    }
    observation_count <- assemblies$location$observation_count
    if (is.null(batch_size)) batch_size <- min(256L, observation_count)
    batch_size <- min(as.integer(batch_size), observation_count)
    if (!is.finite(batch_size) || batch_size < 1L) {
        stop('QNCV batch size must be positive')
    }
    q <- exp(solution$linear_predictors[, 'scale'])
    sigma <- solution$sigma
    residual <- solution$residuals
    weights <- solution$prior_weights
    location_score <- weights * residual / sigma^2
    scale_score <- weights * q * (
        -1 / sigma + residual^2 / sigma^3
    )
    location_curvature <- weights / sigma^2
    cross_curvature <- weights * 2 * q * residual / sigma^3
    scale_curvature <- weights * (
        q * (1 / sigma - residual^2 / sigma^3) +
            q^2 * (-1 / sigma^2 + 3 * residual^2 / sigma^4)
    )
    starts <- seq.int(1L, observation_count, by=batch_size)
    workers <- min(
        .cdrgam_positive_integer(workers, 'QNCV worker count'),
        length(starts)
    )
    resume_valid <- is.list(resume) &&
        identical(resume$batch_size, batch_size) &&
        identical(resume$observation_count, observation_count) &&
        identical(resume$derivative_count, derivative_count) &&
        is.list(resume$results)
    results <- if (resume_valid) resume$results else list()
    completed_starts <- unlist(lapply(
        results, function(result) result$starts
    ), use.names=FALSE)
    pending_starts <- setdiff(starts, completed_starts)
    evaluate_batches <- function(local_starts) {
        local_rows <- integer()
        local_delta_location <- numeric()
        local_delta_scale <- numeric()
        local_score <- numeric(derivative_count)
        local_minimum_determinant <- Inf
        for (start in local_starts) {
        rows <- start:min(observation_count, start + batch_size - 1L)
        count <- length(rows)
        X_location <- .cdrgam_sparse_design_chunk(
            assemblies$location, rows
        )
        X_scale <- .cdrgam_sparse_design_chunk(assemblies$scale, rows)
        zero_location <- Matrix::Matrix(
            0, dimensions[['location']], count, sparse=TRUE
        )
        zero_scale <- Matrix::Matrix(
            0, dimensions[['scale']], count, sparse=TRUE
        )
        right_hand_sides <- rbind(
            cbind(Matrix::t(X_location), zero_location),
            cbind(zero_scale, Matrix::t(X_scale))
        )
        inverse_rows <- as.matrix(.cdr_factor_solve(
            solution$factor, right_hand_sides
        ))
        location_columns <- seq_len(count)
        scale_columns <- count + seq_len(count)
        a11 <- .cdrgam_sparse_row_inner(
            X_location,
            inverse_rows[ranges$location, location_columns, drop=FALSE]
        )
        a12_location <- .cdrgam_sparse_row_inner(
            X_location,
            inverse_rows[ranges$location, scale_columns, drop=FALSE]
        )
        a12_scale <- .cdrgam_sparse_row_inner(
            X_scale,
            inverse_rows[ranges$scale, location_columns, drop=FALSE]
        )
        a12 <- (a12_location + a12_scale) / 2
        a22 <- .cdrgam_sparse_row_inner(
            X_scale,
            inverse_rows[ranges$scale, scale_columns, drop=FALSE]
        )
        w11 <- location_curvature[rows]
        w12 <- cross_curvature[rows]
        w22 <- scale_curvature[rows]
        c11 <- 1 - a11 * w11 - a12 * w12
        c12 <- -a11 * w12 - a12 * w22
        c21 <- -a12 * w11 - a22 * w12
        c22 <- 1 - a12 * w12 - a22 * w22
        determinant <- c11 * c22 - c12 * c21
        local_minimum_determinant <- min(
            local_minimum_determinant, determinant
        )
        if (any(!is.finite(determinant)) || any(abs(determinant) < 1e-10)) {
            stop('QNCV leave-out system is numerically singular')
        }
        v1 <- a11 * location_score[rows] + a12 * scale_score[rows]
        v2 <- a12 * location_score[rows] + a22 * scale_score[rows]
        delta1 <- -(c22 * v1 - c12 * v2) / determinant
        delta2 <- -(-c21 * v1 + c11 * v2) / determinant
        local_rows <- c(local_rows, rows)
        local_delta_location <- c(local_delta_location, delta1)
        local_delta_scale <- c(local_delta_scale, delta2)
        if (derivative_count) {
            predictor_derivatives <- list(
                location=as.matrix(X_location %*%
                    coefficient_derivatives[
                        ranges$location, , drop=FALSE
                    ]),
                scale=as.matrix(X_scale %*%
                    coefficient_derivatives[ranges$scale, , drop=FALSE])
            )
            z_location <- inverse_rows[, location_columns, drop=FALSE]
            z_scale <- inverse_rows[, scale_columns, drop=FALSE]
            l1 <- location_score[rows]
            l2 <- scale_score[rows]
            for (index in seq_len(derivative_count)) {
                hessian_product <- as.matrix(
                    hessian_derivatives[[index]] %*% inverse_rows
                )
                product_location <- hessian_product[
                    , location_columns, drop=FALSE
                ]
                product_scale <- hessian_product[
                    , scale_columns, drop=FALSE
                ]
                da11 <- -colSums(z_location * product_location)
                da12 <- -0.5 * (
                    colSums(z_location * product_scale) +
                        colSums(z_scale * product_location)
                )
                da22 <- -colSums(z_scale * product_scale)
                deta1 <- predictor_derivatives$location[, index]
                deta2 <- predictor_derivatives$scale[, index]
                dw11 <- -2 * weights[rows] * q[rows] / sigma[rows]^3 *
                    deta2
                dw12 <- -2 * weights[rows] * q[rows] / sigma[rows]^3 *
                    deta1 + 2 * weights[rows] * (
                        q[rows] * residual[rows] / sigma[rows]^3 -
                            3 * q[rows]^2 * residual[rows] /
                                sigma[rows]^4
                    ) * deta2
                scale_residual_weight <- weights[rows] * (
                    -2 * q[rows] * residual[rows] / sigma[rows]^3 +
                        6 * q[rows]^2 * residual[rows] / sigma[rows]^4
                )
                scale_q_weight <- weights[rows] * (
                    1 / sigma[rows] - 3 * q[rows] / sigma[rows]^2 -
                        residual[rows]^2 / sigma[rows]^3 +
                        2 * q[rows]^2 / sigma[rows]^3 +
                        9 * q[rows] * residual[rows]^2 / sigma[rows]^4 -
                        12 * q[rows]^2 * residual[rows]^2 /
                            sigma[rows]^5
                )
                dw22 <- -scale_residual_weight * deta1 +
                    scale_q_weight * q[rows] * deta2
                dl1 <- -w11 * deta1 - w12 * deta2
                dl2 <- -w12 * deta1 - w22 * deta2
                dc11 <- -(da11 * w11 + da12 * w12 +
                    a11 * dw11 + a12 * dw12)
                dc12 <- -(da11 * w12 + da12 * w22 +
                    a11 * dw12 + a12 * dw22)
                dc21 <- -(da12 * w11 + da22 * w12 +
                    a12 * dw11 + a22 * dw12)
                dc22 <- -(da12 * w12 + da22 * w22 +
                    a12 * dw12 + a22 * dw22)
                dv1 <- da11 * l1 + da12 * l2 + a11 * dl1 + a12 * dl2
                dv2 <- da12 * l1 + da22 * l2 + a12 * dl1 + a22 * dl2
                right1 <- dv1 + dc11 * delta1 + dc12 * delta2
                right2 <- dv2 + dc21 * delta1 + dc22 * delta2
                ddelta1 <- -(c22 * right1 - c12 * right2) / determinant
                ddelta2 <- -(-c21 * right1 + c11 * right2) / determinant
                full_derivative <- -(l1 * deta1 + l2 * deta2)
                correction_derivative <-
                    dl1 * delta1 + dl2 * delta2 +
                    l1 * ddelta1 + l2 * ddelta2 -
                    ddelta1 * (w11 * delta1 + w12 * delta2) -
                    ddelta2 * (w12 * delta1 + w22 * delta2) -
                    0.5 * (
                        dw11 * delta1^2 +
                            2 * dw12 * delta1 * delta2 +
                            dw22 * delta2^2
                    )
                local_score[[index]] <- local_score[[index]] + sum(
                    full_derivative - gamma * correction_derivative
                )
            }
        }
        }
        list(
            starts=local_starts,
            rows=local_rows,
            delta_location=local_delta_location,
            delta_scale=local_delta_scale,
            score=local_score,
            minimum_determinant=local_minimum_determinant
        )
    }
    wave_size <- max(workers, 8L * workers)
    waves <- split(
        pending_starts,
        ceiling(seq_along(pending_starts) / wave_size)
    )
    for (wave in waves) {
        wave_workers <- min(workers, length(wave))
        worker_starts <- split(
            wave,
            rep(seq_len(wave_workers), length.out=length(wave))
        )
        current <- if (wave_workers > 1L && .Platform$OS.type != 'windows') {
            .cdrgam_with_blas_threads(blas_threads, suppressWarnings(
                parallel::mclapply(
                    worker_starts,
                    evaluate_batches,
                    mc.cores=wave_workers,
                    mc.preschedule=TRUE,
                    mc.set.seed=FALSE
                )
            ))
        } else {
            lapply(worker_starts, evaluate_batches)
        }
        valid <- length(current) == length(worker_starts) && all(vapply(
            current,
            function(result) is.list(result) &&
                is.numeric(result$minimum_determinant),
            logical(1)
        ))
        if (!valid) stop('A parallel QNCV response batch failed')
        results <- c(results, current)
        if (is.function(checkpoint)) checkpoint(list(
            batch_size=batch_size,
            observation_count=observation_count,
            derivative_count=derivative_count,
            results=results
        ))
    }
    valid <- length(results) > 0L && all(vapply(
        results,
        function(result) is.list(result) &&
            is.numeric(result$minimum_determinant),
        logical(1)
    ))
    if (!valid) stop('A parallel QNCV response batch failed')
    delta_location <- numeric(observation_count)
    delta_scale <- numeric(observation_count)
    score <- numeric(derivative_count)
    for (result in results) {
        delta_location[result$rows] <- result$delta_location
        delta_scale[result$rows] <- result$delta_scale
        score <- score + result$score
    }
    minimum_determinant <- min(vapply(
        results, `[[`, numeric(1), 'minimum_determinant'
    ))
    log_likelihood <- -weights * (
        log(sigma) + 0.5 * (residual / sigma)^2 + 0.5 * log(2 * pi)
    )
    linear_change <- location_score * delta_location +
        scale_score * delta_scale
    quadratic_change <- -(
        location_curvature * delta_location^2 +
            2 * cross_curvature * delta_location * delta_scale +
            scale_curvature * delta_scale^2
    )
    criterion <- -sum(log_likelihood) - gamma * sum(
        linear_change + 0.5 * quadratic_change
    )
    list(
        criterion=criterion,
        linear_predictors=solution$linear_predictors + cbind(
            location=delta_location,
            scale=delta_scale
        ),
        predictor_change=cbind(
            location=delta_location,
            scale=delta_scale
        ),
        score=if (derivative_count) score else NULL,
        minimum_determinant=minimum_determinant,
        batch_size=batch_size,
        workers=workers
    )
}

.cdrgam_gaulss_qncv_direction_plan <- function(
        assemblies, direction_count, cores, workers,
        response_batch_size=256L,
        derivative_workspace_bytes=0,
        memory=.cdrgam_memory_availability()
) {
    direction_count <- .cdrgam_positive_integer(
        direction_count, 'QNCV direction count'
    )
    plan <- .cdrgam_parallel_plan(cores, direction_count, workers)
    requested_workers <- plan$workers
    observation_count <- assemblies$location$observation_count
    sample_count <- min(
        observation_count,
        assemblies$location$crossprod_chunk_size,
        assemblies$scale$crossprod_chunk_size
    )
    sample_rows <- seq_len(sample_count)
    sample <- lapply(assemblies, function(assembly) {
        .cdrgam_sparse_design_chunk(assembly, sample_rows)
    })
    projected_design_bytes <- sum(vapply(
        sample, utils::object.size, numeric(1)
    )) * observation_count / sample_count
    direction_bytes <- 16 * as.double(observation_count) * direction_count
    dimension <- sum(vapply(assemblies, `[[`, integer(1), 'dimension'))
    qncv_worker_bytes <- 80 * as.double(dimension) * response_batch_size
    derivative_workspace_bytes <- max(
        0, as.double(derivative_workspace_bytes)
    )
    rm(sample)
    memory_budget_bytes <- if (is.finite(memory$available_bytes)) {
        0.25 * memory$available_bytes
    } else NA_real_
    memory_workers <- if (is.finite(memory_budget_bytes) &&
            projected_design_bytes > 0) {
        max(0L, floor(
            (memory_budget_bytes - direction_bytes) /
                projected_design_bytes - 1
        ))
    } else 0L
    resolved_workers <- min(requested_workers, memory_workers)
    cache_parallel <- resolved_workers > 1L &&
        .Platform$OS.type != 'windows'
    if (!cache_parallel) resolved_workers <- 1L
    plan$workers <- as.integer(resolved_workers)
    plan$blas_threads <- max(1L, plan$cores %/% plan$workers)
    response_budget_bytes <- if (is.finite(memory$available_bytes)) {
        0.15 * memory$available_bytes
    } else NA_real_
    response_memory_workers <- if (is.finite(response_budget_bytes) &&
            qncv_worker_bytes > 0) {
        max(0L, floor(
            (response_budget_bytes - derivative_workspace_bytes) /
                qncv_worker_bytes
        ))
    } else 0L
    plan$response_workers <- as.integer(max(
        1L, min(requested_workers, response_memory_workers)
    ))
    if (.Platform$OS.type == 'windows') plan$response_workers <- 1L
    plan$response_blas_threads <- max(
        1L, plan$cores %/% plan$response_workers
    )
    plan$requested_workers <- as.integer(requested_workers)
    plan$memory_workers <- as.integer(memory_workers)
    plan$memory_limited <- plan$workers < requested_workers
    plan$memory_source <- memory$source
    plan$memory_available_bytes <- memory$available_bytes
    plan$memory_budget_bytes <- memory_budget_bytes
    plan$projected_design_bytes <- as.numeric(projected_design_bytes)
    plan$direction_bytes <- as.numeric(direction_bytes)
    plan$qncv_worker_bytes <- as.numeric(qncv_worker_bytes)
    plan$derivative_workspace_bytes <- derivative_workspace_bytes
    plan$response_memory_budget_bytes <- response_budget_bytes
    plan$response_memory_workers <- as.integer(response_memory_workers)
    plan$cache_parallel <- cache_parallel
    plan
}

.cdrgam_gaulss_sparse_qncv_score <- function(
        assemblies, solution, sp, family, gamma=1, batch_size=NULL,
        cores=1L, workers=1L, score_batch_size=NULL,
        resume=NULL, checkpoint=NULL
) {
    dimensions <- vapply(assemblies, `[[`, integer(1), 'dimension')
    ranges <- split(seq_len(sum(dimensions)), rep(names(dimensions), dimensions))
    counts <- vapply(
        assemblies,
        function(assembly) length(assembly$penalty_components),
        integer(1)
    )
    tasks <- list()
    offset <- 0L
    for (parameter in names(assemblies)) {
        for (local_index in seq_len(counts[[parameter]])) {
            global_index <- offset + local_index
            tasks[[global_index]] <- list(
                parameter=parameter,
                local_index=local_index,
                global_index=global_index
            )
        }
        offset <- offset + counts[[parameter]]
    }
    if (!length(tasks)) return(numeric())
    derivative_bytes <- max(
        1,
        32 * as.double(Matrix::nnzero(solution$hessian)) +
            16 * as.double(assemblies$location$observation_count)
    )
    plan <- .cdrgam_sparse_score_batch_plan(
        length(tasks), workers, derivative_bytes, score_batch_size,
        memory_fraction=0.25
    )
    direction_plan <- .cdrgam_gaulss_qncv_direction_plan(
        assemblies,
        direction_count=plan$batch_size,
        cores=cores,
        workers=plan$workers,
        response_batch_size=if (is.null(batch_size)) 256L else batch_size,
        derivative_workspace_bytes=derivative_bytes * plan$batch_size
    )
    plan$workers <- direction_plan$workers
    resume_valid <- is.list(resume) &&
        identical(resume$task_count, length(tasks)) &&
        identical(resume$groups, plan$groups) &&
        is.list(resume$results)
    results <- if (resume_valid) resume$results else list()
    active <- if (resume_valid) resume$active else NULL
    evaluate <- function(indices, qncv_resume=NULL, qncv_checkpoint=NULL) tryCatch({
        started <- proc.time()[['elapsed']]
        selected <- tasks[indices]
        penalties <- lapply(selected, function(task) {
            .cdrgam_distributional_global_penalty(
                assemblies, ranges, task$parameter, task$local_index,
                sp[[task$global_index]]
            )
        })
        right_hand_sides <- do.call(cbind, lapply(
            penalties,
            function(penalty) as.numeric(
                penalty %*% solution$coefficients
            )
        ))
        coefficient_derivatives <- -as.matrix(.cdr_factor_solve(
            solution$factor, right_hand_sides
        ))
        likelihood_derivatives <-
            .cdrgam_gaulss_sparse_hessian_directions(
                assemblies,
                solution,
                coefficient_derivatives,
                .cdrgam_gaulss_b(family),
                workers=plan$workers,
                cache_parallel=direction_plan$cache_parallel
            )
        hessian_derivatives <- Map(function(penalty, likelihood) {
            Matrix::forceSymmetric(penalty + likelihood, uplo='U')
        }, penalties, likelihood_derivatives)
        evaluated <- .cdrgam_gaulss_sparse_qncv(
            assemblies,
            solution,
            gamma=gamma,
            batch_size=batch_size,
            coefficient_derivatives=coefficient_derivatives,
            hessian_derivatives=hessian_derivatives,
            workers=direction_plan$response_workers,
            blas_threads=direction_plan$response_blas_threads,
            resume=qncv_resume,
            checkpoint=qncv_checkpoint
        )
        list(
            indices=indices,
            score=evaluated$score,
            criterion=evaluated$criterion,
            minimum_determinant=evaluated$minimum_determinant,
            seconds=proc.time()[['elapsed']] - started,
            error=NULL
        )
    }, error=function(error) list(
        indices=indices,
        score=NULL,
        criterion=NA_real_,
        minimum_determinant=NA_real_,
        seconds=NA_real_,
        error=conditionMessage(error)
    ))
    completed <- unlist(lapply(
        results, function(result) result$indices
    ), use.names=FALSE)
    for (indices in plan$groups) {
        if (all(indices %in% completed)) next
        same_active <- is.list(active) && identical(active$indices, indices)
        qncv_checkpoint <- if (is.function(checkpoint)) {
            function(state) {
                active <<- list(indices=indices, qncv=state)
                checkpoint(list(
                    task_count=length(tasks), groups=plan$groups,
                    results=results, active=active
                ))
            }
        } else NULL
        result <- .cdrgam_with_blas_threads(
            direction_plan$blas_threads,
            evaluate(
                indices,
                qncv_resume=if (same_active) active$qncv else NULL,
                qncv_checkpoint=qncv_checkpoint
            )
        )
        if (!is.null(result$error)) stop(
            'Exact QNCV score batch ',
            paste(result$indices, collapse=', '),
            ' failed: ', result$error
        )
        results[[length(results) + 1L]] <- result
        completed <- c(completed, result$indices)
        active <- NULL
        if (is.function(checkpoint)) checkpoint(list(
            task_count=length(tasks), groups=plan$groups,
            results=results, active=NULL
        ))
    }
    failed <- which(vapply(
        results, function(result) !is.null(result$error), logical(1)
    ))
    if (length(failed)) {
        result <- results[[failed[[1L]]]]
        stop(
            'Exact QNCV score batch ',
            paste(result$indices, collapse=', '),
            ' failed: ', result$error
        )
    }
    output <- numeric(length(tasks))
    for (result in results) output[result$indices] <- result$score
    attr(output, 'criterion') <- results[[1L]]$criterion
    attr(output, 'minimum_determinant') <- min(vapply(
        results, `[[`, numeric(1), 'minimum_determinant'
    ))
    attr(output, 'score_plan') <- list(
        workers=plan$workers,
        response_workers=direction_plan$response_workers,
        requested_workers=direction_plan$requested_workers,
        blas_threads=direction_plan$blas_threads,
        response_blas_threads=direction_plan$response_blas_threads,
        memory_limited=direction_plan$memory_limited,
        design_cache=direction_plan$cache_parallel,
        parallel_axis='QNCV Hessian directions and response batches',
        batches=length(plan$groups),
        batch_size=plan$batch_size,
        response_batch_size=batch_size,
        derivative_bytes=plan$derivative_bytes,
        memory_source=plan$memory$source,
        memory_available_bytes=plan$memory$available_bytes,
        memory_budget_bytes=direction_plan$memory_budget_bytes,
        projected_design_bytes=direction_plan$projected_design_bytes,
        direction_bytes=direction_plan$direction_bytes,
        qncv_worker_bytes=direction_plan$qncv_worker_bytes,
        derivative_workspace_bytes=
            direction_plan$derivative_workspace_bytes,
        response_memory_budget_bytes=
            direction_plan$response_memory_budget_bytes,
        batch_seconds=vapply(results, `[[`, numeric(1), 'seconds')
    )
    output
}

.cdrgam_distributional_global_penalty <- function(
        assemblies, ranges, parameter, index, sp
) {
    dimension <- sum(vapply(assemblies, `[[`, integer(1), 'dimension'))
    derivative <- Matrix::Matrix(
        0, dimension, dimension, sparse=TRUE
    )
    range <- ranges[[parameter]]
    derivative[range, range] <- sp *
        assemblies[[parameter]]$penalty_components[[index]]
    Matrix::forceSymmetric(derivative, uplo='U')
}

# Returns the location, location-by-scale, and scale blocks of a weighted
# joint cross product for one set of design rows: crossprod(X_location,
# location_weight * X_location) and the corresponding cross and scale blocks.
# The designs are chunks or splits from `.sparse_column_split()`; a chunk is
# split once so its dense columns use BLAS in all three products.
.cdrgam_gaulss_weighted_blocks <- function(
        location, scale, location_weight, cross_weight, scale_weight
) {
    if (!inherits(location, 'cdrgam_column_split')) {
        location <- .sparse_column_split(location)
    }
    if (!inherits(scale, 'cdrgam_column_split')) {
        scale <- .sparse_column_split(scale)
    }
    list(
        location=.sparse_chunk_crossprod(location, weights=location_weight),
        cross=.sparse_split_crossprod_pair(
            location, scale, weights=cross_weight
        ),
        scale=.sparse_chunk_crossprod(scale, weights=scale_weight)
    )
}

.cdrgam_gaulss_sparse_hessian_direction <- function(
        assemblies, solution, coefficient_derivative, b
) {
    dimensions <- vapply(assemblies, `[[`, integer(1), 'dimension')
    ranges <- split(seq_len(sum(dimensions)), rep(names(dimensions), dimensions))
    direction <- list(
        location=.cdrgam_distributional_sparse_predictor(
            assemblies$location,
            coefficient_derivative[ranges$location],
            numeric(assemblies$location$observation_count)
        ),
        scale=.cdrgam_distributional_sparse_predictor(
            assemblies$scale,
            coefficient_derivative[ranges$scale],
            numeric(assemblies$scale$observation_count)
        )
    )
    q <- exp(solution$linear_predictors[, 'scale'])
    sigma <- b + q
    residual <- solution$residuals
    weights <- solution$prior_weights
    location_sum <- .sparse_pairwise_sum()
    cross_sum <- .sparse_pairwise_sum()
    scale_sum <- .sparse_pairwise_sum()
    chunk_size <- min(
        assemblies$location$crossprod_chunk_size,
        assemblies$scale$crossprod_chunk_size
    )
    for (start in seq.int(1L, length(residual), by=chunk_size)) {
        rows <- start:min(length(residual), start + chunk_size - 1L)
        X_location <- .cdrgam_sparse_design_chunk(assemblies$location, rows)
        X_scale <- .cdrgam_sparse_design_chunk(assemblies$scale, rows)
        q_rows <- q[rows]
        sigma_rows <- sigma[rows]
        residual_rows <- residual[rows]
        weight_rows <- weights[rows]
        d_location <- direction$location[rows]
        d_scale <- direction$scale[rows]
        hessian_weights <- .cdrgam_gaulss_hessian_weights(
            residual_rows, q_rows, sigma_rows, weight_rows, .cdrgam_gaulss_laplace_form(solution)
        )
        location_scale_weight <- hessian_weights$location_scale
        cross_location_weight <- hessian_weights$cross_location
        cross_scale_weight <- hessian_weights$cross_scale
        scale_residual_weight <- hessian_weights$scale_residual
        scale_q_weight <- hessian_weights$scale_q
        d_location_weight <- location_scale_weight * d_scale
        d_cross_weight <- cross_location_weight * d_location +
            cross_scale_weight * d_scale
        d_scale_weight <- -scale_residual_weight * d_location +
            scale_q_weight * q_rows * d_scale
        blocks <- .cdrgam_gaulss_weighted_blocks(
            X_location, X_scale,
            d_location_weight, d_cross_weight, d_scale_weight
        )
        location_sum$add(blocks$location)
        cross_sum$add(blocks$cross)
        scale_sum$add(blocks$scale)
    }
    location <- location_sum$result()
    cross <- cross_sum$result()
    scale <- scale_sum$result()
    Matrix::forceSymmetric(rbind(
        cbind(location, cross),
        cbind(Matrix::t(cross), scale)
    ), uplo='U')
}

.cdrgam_gaulss_sparse_hessian_directions <- function(
        assemblies, solution, coefficient_derivatives, b, workers=1L,
        cache_parallel=NULL
) {
    coefficient_derivatives <- as.matrix(coefficient_derivatives)
    dimensions <- vapply(assemblies, `[[`, integer(1), 'dimension')
    if (nrow(coefficient_derivatives) != sum(dimensions)) {
        stop('Coefficient derivatives do not match the joint sparse system')
    }
    ranges <- split(seq_len(sum(dimensions)), rep(names(dimensions), dimensions))
    coefficient_directions <- list(
        location=coefficient_derivatives[
            ranges$location, , drop=FALSE
        ],
        scale=coefficient_derivatives[ranges$scale, , drop=FALSE]
    )
    count <- ncol(coefficient_derivatives)
    workers <- min(as.integer(workers), max(1L, count))
    parallel <- workers > 1L && .Platform$OS.type != 'windows'
    cached_design <- NULL
    cache_bytes <- 0
    if (parallel) {
        observation_count <- assemblies$location$observation_count
        sample_count <- min(
            observation_count,
            assemblies$location$crossprod_chunk_size,
            assemblies$scale$crossprod_chunk_size
        )
        sample_rows <- seq_len(sample_count)
        sample <- lapply(assemblies, function(assembly) {
            .cdrgam_sparse_design_chunk(assembly, sample_rows)
        })
        projected_bytes <- sum(vapply(sample, utils::object.size, numeric(1))) *
            observation_count / sample_count
        direction_bytes <- 16 * as.double(observation_count) * count
        cache_safe <- if (is.null(cache_parallel)) {
            memory <- .cdrgam_memory_availability()
            projected_working_bytes <-
                projected_bytes * (workers + 1) + direction_bytes
            is.finite(memory$available_bytes) &&
                projected_working_bytes <= 0.25 * memory$available_bytes
        } else isTRUE(cache_parallel)
        if (cache_safe) {
            cached_design <- lapply(assemblies, function(assembly) {
                .cdrgam_sparse_design_chunk(
                    assembly, seq_len(assembly$observation_count)
                )
            })
            cache_bytes <- sum(vapply(
                cached_design, utils::object.size, numeric(1)
            ))
        }
        rm(sample)
    }
    location <- cross <- scale <- vector('list', count)
    q <- exp(solution$linear_predictors[, 'scale'])
    sigma <- b + q
    residual <- solution$residuals
    weights <- solution$prior_weights
    if (!is.null(cached_design)) {
        direction <- list(
            location=as.matrix(
                cached_design$location %*% coefficient_directions$location
            ),
            scale=as.matrix(
                cached_design$scale %*% coefficient_directions$scale
            )
        )
        hessian_weights <- .cdrgam_gaulss_hessian_weights(
            residual, q, sigma, weights, .cdrgam_gaulss_laplace_form(solution)
        )
        location_scale_weight <- hessian_weights$location_scale
        cross_location_weight <- hessian_weights$cross_location
        cross_scale_weight <- hessian_weights$cross_scale
        scale_residual_weight <- hessian_weights$scale_residual
        scale_q_weight <- hessian_weights$scale_q
        # Split each design once; forked workers share the splits.
        splits <- lapply(names(cached_design), function(parameter) {
            split <- assemblies[[parameter]]$cached_split
            if (is.null(split)) .sparse_column_split(cached_design[[parameter]])
            else split
        })
        names(splits) <- names(cached_design)
        # Each forked worker uses one BLAS thread. Workers that inherit the
        # parent's BLAS threads oversubscribe the cores: on a 1,402-column
        # gaulss system with 52 directions and 8 workers, this stage took
        # 235 s with inherited threads and 20 s with one thread per worker.
        evaluate <- function(index) {
            d_location <- direction$location[, index]
            d_scale <- direction$scale[, index]
            blocks <- .cdrgam_with_blas_threads(
                1L,
                .cdrgam_gaulss_weighted_blocks(
                    splits$location, splits$scale,
                    location_scale_weight * d_scale,
                    cross_location_weight * d_location +
                        cross_scale_weight * d_scale,
                    -scale_residual_weight * d_location +
                        scale_q_weight * q * d_scale
                )
            )
            Matrix::forceSymmetric(rbind(
                cbind(blocks$location, blocks$cross),
                cbind(Matrix::t(blocks$cross), blocks$scale)
            ), uplo='U')
        }
        # Each task returns one sparse p x p matrix of up to 6 p^2 bytes
        # (12 bytes per stored entry of the upper triangle), and its worker
        # briefly holds the matrix, a serialized copy, and the weighted
        # blocks. With prescheduling, a worker returned all of its tasks at
        # once: on a 5,042-coefficient system with 192 directions and 8
        # workers, this step peaked at 86 GB. One task per fork bounds each
        # worker by one matrix, and the memory planner sizes the workers,
        # charging a quarter of the parent's resident memory until a worker
        # has been measured, since workers run only minor collections.
        joint_dimension <- sum(dimensions)
        direction_plan <- .cdrgam_memory_parallel_plan(
            workers, count, workers=workers,
            per_worker_bytes=3 * 6 * as.double(joint_dimension)^2,
            fork_fraction=0.25, label='gaulss_hessian_directions'
        )
        output <- suppressWarnings(.cdrgam_forked_lapply(
            seq_len(count), evaluate, mc.cores=direction_plan$workers,
            mc.preschedule=FALSE, label='gaulss_hessian_directions'
        ))
        valid <- length(output) == count && all(vapply(
            output,
            function(value) methods::is(value, 'sparseMatrix'),
            logical(1)
        ))
        if (valid) {
            attr(output, 'direction_workers') <- direction_plan$workers
            attr(output, 'design_cache_bytes') <- cache_bytes
            return(output)
        }
        warning(
            'Parallel likelihood derivatives failed; retrying with streamed ',
            'serial derivatives',
            call.=FALSE
        )
    }
    chunk_size <- min(
        assemblies$location$crossprod_chunk_size,
        assemblies$scale$crossprod_chunk_size
    )
    for (start in seq.int(1L, length(residual), by=chunk_size)) {
        rows <- start:min(length(residual), start + chunk_size - 1L)
        X_location <- .cdrgam_sparse_design_chunk(assemblies$location, rows)
        X_scale <- .cdrgam_sparse_design_chunk(assemblies$scale, rows)
        direction <- list(
            location=as.matrix(X_location %*%
                coefficient_directions$location),
            scale=as.matrix(X_scale %*% coefficient_directions$scale)
        )
        q_rows <- q[rows]
        sigma_rows <- sigma[rows]
        residual_rows <- residual[rows]
        weight_rows <- weights[rows]
        hessian_weights <- .cdrgam_gaulss_hessian_weights(
            residual_rows, q_rows, sigma_rows, weight_rows, .cdrgam_gaulss_laplace_form(solution)
        )
        location_scale_weight <- hessian_weights$location_scale
        cross_location_weight <- hessian_weights$cross_location
        cross_scale_weight <- hessian_weights$cross_scale
        scale_residual_weight <- hessian_weights$scale_residual
        scale_q_weight <- hessian_weights$scale_q
        split_location <- .sparse_column_split(X_location)
        split_scale <- .sparse_column_split(X_scale)
        for (index in seq_len(count)) {
            d_location <- direction$location[, index]
            d_scale <- direction$scale[, index]
            d_location_weight <- location_scale_weight * d_scale
            d_cross_weight <- cross_location_weight * d_location +
                cross_scale_weight * d_scale
            d_scale_weight <- -scale_residual_weight * d_location +
                scale_q_weight * q_rows * d_scale
            blocks <- .cdrgam_gaulss_weighted_blocks(
                split_location, split_scale,
                d_location_weight, d_cross_weight, d_scale_weight
            )
            location_part <- blocks$location
            cross_part <- blocks$cross
            scale_part <- blocks$scale
            location[[index]] <- if (is.null(location[[index]])) {
                location_part
            } else location[[index]] + location_part
            cross[[index]] <- if (is.null(cross[[index]])) {
                cross_part
            } else cross[[index]] + cross_part
            scale[[index]] <- if (is.null(scale[[index]])) {
                scale_part
            } else scale[[index]] + scale_part
        }
    }
    output <- lapply(seq_len(count), function(index) {
        Matrix::forceSymmetric(rbind(
            cbind(location[[index]], cross[[index]]),
            cbind(Matrix::t(cross[[index]]), scale[[index]])
        ), uplo='U')
    })
    attr(output, 'direction_workers') <- 1L
    attr(output, 'design_cache_bytes') <- 0
    output
}

.cdrgam_gaulss_sparse_score_reference <- function(
        assemblies, solution, sp, family, workers=1L
) {
    dimensions <- vapply(assemblies, `[[`, integer(1), 'dimension')
    ranges <- split(seq_len(sum(dimensions)), rep(names(dimensions), dimensions))
    counts <- vapply(
        assemblies, function(assembly) length(assembly$penalty_components),
        integer(1)
    )
    penalty_scores <- list()
    offset <- 0L
    for (parameter in names(assemblies)) {
        count <- counts[[parameter]]
        indices <- offset + seq_len(count)
        penalty_scores[[parameter]] <- .sparse_penalty_logdet_score(
            assemblies[[parameter]]$blocks,
            sp[indices],
            count
        )
        offset <- offset + count
    }
    beta <- solution$coefficients
    b <- .cdrgam_gaulss_b(family)
    global_index <- 0L
    tasks <- list()
    for (parameter in names(assemblies)) {
        for (local_index in seq_len(counts[[parameter]])) {
            global_index <- global_index + 1L
            tasks[[global_index]] <- list(
                parameter=parameter,
                local_index=local_index,
                global_index=global_index
            )
        }
    }
    evaluate <- function(task) {
        tryCatch({
            penalty_derivative <- .cdrgam_distributional_global_penalty(
                assemblies,
                ranges,
                task$parameter,
                task$local_index,
                sp[[task$global_index]]
            )
            coefficient_derivative <- -as.numeric(.cdr_factor_solve(
                solution$factor,
                penalty_derivative %*% beta
            ))
            likelihood_derivative <-
                .cdrgam_gaulss_sparse_hessian_direction(
                    assemblies, solution, coefficient_derivative, b
                )
            hessian_derivative <- Matrix::forceSymmetric(
                penalty_derivative + likelihood_derivative,
                uplo='U'
            )
            value <- as.numeric(Matrix::crossprod(
                beta, penalty_derivative %*% beta
            )) + .sparse_logdet_score(
                .cdrgam_gaulss_laplace_factor(solution), hessian_derivative,
                chunk_size=256L
            ) - penalty_scores[[task$parameter]][[task$local_index]]
            list(value=value, error=NULL)
        }, error=function(error) {
            list(value=NA_real_, error=conditionMessage(error))
        })
    }
    workers <- min(as.integer(workers), length(tasks))
    parallel <- workers > 1L && .Platform$OS.type != 'windows'
    results <- if (parallel) {
        parallel::mclapply(
            tasks, evaluate, mc.cores=workers, mc.preschedule=FALSE
        )
    } else lapply(tasks, evaluate)
    failed <- which(vapply(
        results, function(result) !is.null(result$error), logical(1)
    ))
    if (length(failed)) {
        first <- failed[[1L]]
        stop(
            'Exact distributional score component ', first,
            ' failed: ', results[[first]]$error
        )
    }
    vapply(results, `[[`, numeric(1), 'value')
}

.cdrgam_gaulss_sparse_score_batch <- function(
        assemblies, solution, sp, family, tasks, penalty_scores,
        trace_workers=1L
) {
    dimensions <- vapply(assemblies, `[[`, integer(1), 'dimension')
    ranges <- split(seq_len(sum(dimensions)), rep(names(dimensions), dimensions))
    beta <- solution$coefficients
    penalty_derivatives <- lapply(tasks, function(task) {
        .cdrgam_distributional_global_penalty(
            assemblies,
            ranges,
            task$parameter,
            task$local_index,
            sp[[task$global_index]]
        )
    })
    .cdrgam_sparse_exact_score_batch(
        solution$factor,
        beta,
        penalty_derivatives,
        vapply(tasks, function(task) {
            penalty_scores[[task$parameter]][[task$local_index]]
        }, numeric(1)),
        likelihood_derivatives=function(coefficient_derivatives) {
            .cdrgam_gaulss_sparse_hessian_directions(
                assemblies,
                solution,
                coefficient_derivatives,
                .cdrgam_gaulss_b(family),
                workers=trace_workers
            )
        },
        trace_workers=trace_workers,
        trace_factor=.cdrgam_gaulss_laplace_factor(solution),
        likelihood_traces=if (isTRUE(getOption(
                'cdrgam.gaulss_trace_kernel', TRUE))) {
            function(coefficient_derivatives) {
                .cdrgam_gaulss_likelihood_traces(
                    assemblies,
                    solution,
                    .cdrgam_gaulss_laplace_factor(solution),
                    coefficient_derivatives,
                    .cdrgam_gaulss_b(family)
                )
            }
        }
    )
}

# Returns the extended Fellner-Schall ratios
#   r_j = (tr(S^- D_j) - tr(H^-1 D_j)) / (beta' D_j beta),  D_j = lambda_j S_j,
# for a Gaussian location-scale solution. At a fixed point of
# lambda_j <- lambda_j r_j the -2 LAML score is zero except for the change of
# the likelihood Hessian with the coefficients, which the update omits
# (Wood and Fasiolo, 2017).
.cdrgam_gaulss_efs_ratios <- function(assemblies, solution, sp, workers=1L) {
    dimensions <- vapply(assemblies, `[[`, integer(1), 'dimension')
    ranges <- split(seq_len(sum(dimensions)), rep(names(dimensions), dimensions))
    beta <- solution$coefficients
    derivatives <- list()
    penalty_scores <- numeric()
    offset <- 0L
    for (parameter in names(assemblies)) {
        count <- length(assemblies[[parameter]]$penalty_components)
        indices <- offset + seq_len(count)
        penalty_scores <- c(penalty_scores, .sparse_penalty_logdet_score(
            assemblies[[parameter]]$blocks, sp[indices], count
        ))
        for (local_index in seq_len(count)) {
            global_index <- offset + local_index
            derivatives[[global_index]] <-
                .cdrgam_distributional_global_penalty(
                    assemblies, ranges, parameter, local_index,
                    sp[[global_index]]
                )
        }
        offset <- offset + count
    }
    if (!length(derivatives)) return(numeric())
    # All traces tr(A^{-1} D_j) in one selected-inverse pass, which groups
    # penalties that share a support and spreads inverse columns over
    # `workers`.
    traces <- .sparse_logdet_scores(
        .cdrgam_gaulss_laplace_factor(solution),
        derivatives,
        rep.int(1, length(derivatives)),
        chunk_size=.cdrgam_sparse_trace_chunk_size(
            sum(dimensions), workers
        ),
        workers=workers
    )
    vapply(seq_along(derivatives), function(index) {
        quadratic <- as.numeric(Matrix::crossprod(
            beta, derivatives[[index]] %*% beta
        ))
        numerator <- penalty_scores[[index]] - traces[[index]]
        if (quadratic > 0 && numerator > 0) {
            numerator / quadratic
        } else if (numerator <= 0) 0 else Inf
    }, numeric(1))
}

# Runs extended Fellner-Schall updates rho_j <- rho_j + log(r_j) on the log
# smoothing parameters, each step capped at `max_step` and clipped to
# [lower, upper]. A step that raises the criterion is halved up to four
# times. `evaluate(log_sp)` returns a list with `criterion` and `solution`;
# `ratios(evaluation, log_sp)` returns r. Parameters whose log value is at
# least `boundary_log_sp` in absolute value and still moving outward are
# reported in `drifting`. Iteration stops when every other parameter moves
# by less than `tolerance` in one step.
.cdrgam_efs_optimize <- function(
        evaluate,
        ratios,
        log_sp,
        lower,
        upper,
        maxit=30L,
        tolerance=0.01,
        max_step=5,
        boundary_log_sp=8,
        reporter=NULL
) {
    current <- evaluate(log_sp)
    history <- list()
    status <- 'max_iterations'
    drifting <- integer()
    for (iteration in seq_len(maxit)) {
        if (is.null(current$solution) || !is.finite(current$criterion)) {
            status <- 'evaluation_failed'
            break
        }
        r <- ratios(current, log_sp)
        step <- ifelse(is.finite(log(r)), log(r), sign(log(r)) * max_step)
        step <- pmax(-max_step, pmin(max_step, step))
        target <- pmin(upper, pmax(lower, log_sp + step))
        step <- target - log_sp
        drifting <- which(
            abs(log_sp) >= boundary_log_sp & sign(step) == sign(log_sp) &
                abs(step) > tolerance
        )
        moving <- setdiff(seq_along(log_sp), drifting)
        largest <- if (length(moving)) max(abs(step[moving])) else 0
        if (largest < tolerance) {
            history[[length(history) + 1L]] <- data.frame(
                iteration=iteration, criterion=current$criterion,
                max_step=largest, drifting=length(drifting), halvings=0L
            )
            status <- 'converged'
            break
        }
        accepted <- NULL
        scale <- 1
        for (halving in 0:4) {
            trial <- log_sp + scale * step
            candidate <- evaluate(trial)
            if (!is.null(candidate$solution) &&
                    is.finite(candidate$criterion) &&
                    candidate$criterion <= current$criterion + 1e-8 *
                        max(1, abs(current$criterion))) {
                accepted <- list(log_sp=trial, evaluation=candidate,
                    halvings=halving)
                break
            }
            scale <- scale / 2
        }
        history[[length(history) + 1L]] <- data.frame(
            iteration=iteration, criterion=current$criterion,
            max_step=largest, drifting=length(drifting),
            halvings=if (is.null(accepted)) NA_integer_ else accepted$halvings
        )
        if (is.null(accepted)) {
            status <- 'no_improvement'
            break
        }
        if (!is.null(reporter)) {
            reporter$emit(
                1L, 'EFS update',
                iteration=iteration,
                criterion=format(accepted$evaluation$criterion, digits=10),
                max_step=format(largest, digits=4),
                drifting=length(drifting),
                halvings=accepted$halvings
            )
        }
        log_sp <- accepted$log_sp
        current <- accepted$evaluation
    }
    list(
        log_sp=log_sp,
        criterion=current$criterion,
        status=status,
        drifting=drifting,
        iterations=length(history),
        history=if (length(history)) do.call(rbind, history) else NULL
    )
}

.cdrgam_gaulss_sparse_score <- function(
        assemblies, solution, sp, family, workers=1L, batch_size=NULL
) {
    counts <- vapply(
        assemblies, function(assembly) length(assembly$penalty_components),
        integer(1)
    )
    penalty_scores <- list()
    offset <- 0L
    tasks <- list()
    for (parameter in names(assemblies)) {
        count <- counts[[parameter]]
        indices <- offset + seq_len(count)
        penalty_scores[[parameter]] <- .sparse_penalty_logdet_score(
            assemblies[[parameter]]$blocks,
            sp[indices],
            count
        )
        for (local_index in seq_len(count)) {
            global_index <- offset + local_index
            tasks[[global_index]] <- list(
                parameter=parameter,
                local_index=local_index,
                global_index=global_index
            )
        }
        offset <- offset + count
    }
    if (!length(tasks)) {
        output <- numeric()
        attr(output, 'score_plan') <- list(
            workers=0L,
            parallel_axis='not required',
            batches=0L,
            batch_size=0L,
            derivative_bytes=0,
            memory_source='not required',
            memory_available_bytes=NA_real_
        )
        return(output)
    }
    derivative_bytes <- max(
        1,
        32 * as.double(Matrix::nnzero(solution$hessian)) +
            16 * as.double(assemblies$location$observation_count)
    )
    plan <- .cdrgam_sparse_score_batch_plan(
        length(tasks), workers, derivative_bytes, batch_size
    )
    groups <- plan$groups
    workers <- plan$workers
    evaluate <- function(indices) tryCatch(
        list(
            indices=indices,
            values=.cdrgam_gaulss_sparse_score_batch(
                assemblies,
                solution,
                sp,
                family,
                tasks[indices],
                penalty_scores,
                trace_workers=workers
            ),
            error=NULL
        ),
        error=function(error) {
            list(indices=indices, values=NULL, error=conditionMessage(error))
        }
    )
    results <- lapply(groups, evaluate)
    missing <- which(!vapply(results, function(result) {
        is.list(result) &&
            all(c('indices', 'values', 'error') %in% names(result))
    }, logical(1)))
    if (length(missing)) {
        stop(
            'Exact distributional score worker ', missing[[1L]],
            ' did not return a result; it may have exceeded its memory limit'
        )
    }
    failed <- which(vapply(
        results, function(result) !is.null(result$error), logical(1)
    ))
    if (length(failed)) {
        first <- results[[failed[[1L]]]]
        stop(
            'Exact distributional score batch ',
            paste(first$indices, collapse=', '),
            ' failed: ', first$error
        )
    }
    output <- numeric(length(tasks))
    for (result in results) output[result$indices] <- result$values
    attr(output, 'score_plan') <- list(
        workers=workers,
        parallel_axis='likelihood directions and inverse columns',
        batches=length(groups),
        batch_size=plan$batch_size,
        derivative_bytes=plan$derivative_bytes,
        memory_source=plan$memory$source,
        memory_available_bytes=plan$memory$available_bytes,
        batch_timings=lapply(results, function(result) {
            attr(result$values, 'timing')
        })
    )
    output
}

.cdrgam_gaulss_sparse_stochastic_score <- function(
        assemblies, solution, sp, family, probes
) {
    probes <- as.matrix(probes)
    dimensions <- vapply(assemblies, `[[`, integer(1), 'dimension')
    dimension <- sum(dimensions)
    if (nrow(probes) != dimension || !ncol(probes)) {
        stop('Stochastic score probes do not match the joint sparse system')
    }
    ranges <- split(seq_len(dimension), rep(names(dimensions), dimensions))
    counts <- vapply(
        assemblies, function(assembly) length(assembly$penalty_components),
        integer(1)
    )
    tasks <- list()
    penalty_scores <- numeric()
    offset <- 0L
    for (parameter in names(assemblies)) {
        count <- counts[[parameter]]
        indices <- offset + seq_len(count)
        local_scores <- .sparse_penalty_logdet_score(
            assemblies[[parameter]]$blocks, sp[indices], count
        )
        for (local_index in seq_len(count)) {
            global_index <- offset + local_index
            tasks[[global_index]] <- list(
                parameter=parameter,
                local_index=local_index,
                global_index=global_index
            )
            penalty_scores[[global_index]] <- local_scores[[local_index]]
        }
        offset <- offset + count
    }
    if (!length(tasks)) return(numeric())

    started <- proc.time()[['elapsed']]
    penalties <- lapply(tasks, function(task) {
        .cdrgam_distributional_global_penalty(
            assemblies, ranges, task$parameter, task$local_index,
            sp[[task$global_index]]
        )
    })
    right_hand_sides <- do.call(cbind, lapply(penalties, function(value) {
        as.numeric(value %*% solution$coefficients)
    }))
    coefficient_derivatives <- -as.matrix(.cdr_factor_solve(
        solution$factor, right_hand_sides
    ))
    coefficient_seconds <- proc.time()[['elapsed']] - started

    started <- proc.time()[['elapsed']]
    inverse_probes <- as.matrix(.cdr_factor_solve(
        .cdrgam_gaulss_laplace_factor(solution), probes
    ))
    probe_solve_seconds <- proc.time()[['elapsed']] - started
    started <- proc.time()[['elapsed']]
    penalty_traces <- vapply(penalties, function(penalty) {
        mean(colSums(
            inverse_probes * as.matrix(penalty %*% probes)
        ))
    }, numeric(1))
    penalty_probe_seconds <- proc.time()[['elapsed']] - started

    location_directions <- coefficient_derivatives[
        ranges$location, , drop=FALSE
    ]
    scale_directions <- coefficient_derivatives[
        ranges$scale, , drop=FALSE
    ]
    likelihood_traces <- numeric(length(tasks))
    q <- exp(solution$linear_predictors[, 'scale'])
    b <- .cdrgam_gaulss_b(family)
    sigma <- b + q
    residual <- solution$residuals
    weights <- solution$prior_weights
    chunk_size <- min(
        assemblies$location$crossprod_chunk_size,
        assemblies$scale$crossprod_chunk_size
    )
    started <- proc.time()[['elapsed']]
    for (start in seq.int(1L, length(residual), by=chunk_size)) {
        rows <- start:min(length(residual), start + chunk_size - 1L)
        X_location <- .cdrgam_sparse_design_chunk(
            assemblies$location, rows
        )
        X_scale <- .cdrgam_sparse_design_chunk(assemblies$scale, rows)
        direction_location <- as.matrix(
            X_location %*% location_directions
        )
        direction_scale <- as.matrix(X_scale %*% scale_directions)
        probe_location <- as.matrix(
            X_location %*% probes[ranges$location, , drop=FALSE]
        )
        probe_scale <- as.matrix(
            X_scale %*% probes[ranges$scale, , drop=FALSE]
        )
        inverse_location <- as.matrix(
            X_location %*% inverse_probes[ranges$location, , drop=FALSE]
        )
        inverse_scale <- as.matrix(
            X_scale %*% inverse_probes[ranges$scale, , drop=FALSE]
        )
        location_leverage <- rowMeans(
            inverse_location * probe_location
        )
        cross_leverage <- rowMeans(
            inverse_location * probe_scale + inverse_scale * probe_location
        )
        scale_leverage <- rowMeans(inverse_scale * probe_scale)

        q_rows <- q[rows]
        sigma_rows <- sigma[rows]
        residual_rows <- residual[rows]
        weight_rows <- weights[rows]
        hessian_weights <- .cdrgam_gaulss_hessian_weights(
            residual_rows, q_rows, sigma_rows, weight_rows, .cdrgam_gaulss_laplace_form(solution)
        )
        location_scale_weight <- hessian_weights$location_scale
        cross_location_weight <- hessian_weights$cross_location
        cross_scale_weight <- hessian_weights$cross_scale
        scale_residual_weight <- hessian_weights$scale_residual
        scale_q_weight <- hessian_weights$scale_q
        for (index in seq_along(tasks)) {
            d_location <- direction_location[, index]
            d_scale <- direction_scale[, index]
            d_location_weight <- location_scale_weight * d_scale
            d_cross_weight <- cross_location_weight * d_location +
                cross_scale_weight * d_scale
            d_scale_weight <- -scale_residual_weight * d_location +
                scale_q_weight * q_rows * d_scale
            likelihood_traces[[index]] <- likelihood_traces[[index]] + sum(
                d_location_weight * location_leverage +
                    d_cross_weight * cross_leverage +
                    d_scale_weight * scale_leverage
            )
        }
    }
    likelihood_seconds <- proc.time()[['elapsed']] - started
    started <- proc.time()[['elapsed']]
    quadratic <- vapply(seq_along(penalties), function(index) {
        as.numeric(Matrix::crossprod(
            solution$coefficients,
            penalties[[index]] %*% solution$coefficients
        ))
    }, numeric(1))
    output <- quadratic + penalty_traces + likelihood_traces - penalty_scores
    attr(output, 'score_plan') <- list(
        method='stochastic matrix-free',
        probes=ncol(probes),
        timing=c(
            coefficient_derivatives=coefficient_seconds,
            probe_solves=probe_solve_seconds,
            penalty_probe_products=penalty_probe_seconds,
            likelihood_quadratic_forms=likelihood_seconds,
            quadratic=proc.time()[['elapsed']] - started
        )
    )
    output
}

.cdrgam_gaulss_cache_candidate <- function(
        parameters, evaluation, best_parameters=NULL, best_evaluation=NULL
) {
    same_as_best <- !is.null(best_parameters) &&
        identical(as.numeric(parameters), as.numeric(best_parameters))
    if (is.null(evaluation$solution) && same_as_best &&
            !is.null(best_evaluation$solution)) {
        return(best_evaluation)
    }
    evaluation
}

.cdrgam_gaulss_sparse_laml <- function(
        assemblies, family, control, reporter=NULL, checkpoint=NULL,
        checkpoint_signature=NULL
) {
    qncv <- identical(control$criterion, 'QNCV')
    counts <- vapply(
        assemblies, function(assembly) length(assembly$penalty_components),
        integer(1)
    )
    initial <- unlist(lapply(
        assemblies, .cdrgam_sparse_initial_sp
    ), use.names=FALSE)
    initial_log_sp <- log(initial)
    raw_checkpoint_state <- .checkpoint_read(checkpoint)
    failed_checkpoint <- is.list(raw_checkpoint_state) &&
        identical(raw_checkpoint_state$backend, 'distributional-sparse') &&
        identical(raw_checkpoint_state$stage, 'optimization') &&
        (length(raw_checkpoint_state$best_criterion) != 1L ||
            !is.finite(raw_checkpoint_state$best_criterion)) &&
        length(raw_checkpoint_state$current_criterion) == 1L &&
        is.finite(raw_checkpoint_state$current_criterion) &&
        raw_checkpoint_state$current_criterion >= 1e49
    checkpoint_state <- if (failed_checkpoint) NULL else {
        .checkpoint_validate(
            raw_checkpoint_state,
            checkpoint_signature,
            checkpoint
        )
    }
    if (!is.null(checkpoint_state) && isTRUE(checkpoint_state$legacy)) {
        stop(
            'Legacy checkpoints cannot resume a distributional fit. Supply ',
            'a different path or remove the stale checkpoint.',
            call.=FALSE
        )
    }
    resumed <- !is.null(checkpoint_state)
    if (is.null(checkpoint_state)) {
        checkpoint_state <- .new_checkpoint_state(
            checkpoint_signature, 'distributional-sparse', 0L
        )
        checkpoint_state$phase <- if (
            identical(control$gradient_method, 'hybrid')
        ) 'stochastic' else 'exact'
        checkpoint_state$stochastic_complete <- FALSE
        checkpoint_state$stochastic_warmup <- NULL
        checkpoint_state$optimizer_counts <- c(`function`=0L, gradient=0L)
        checkpoint_state$exact_restart <- 0L
    }
    b <- .cdrgam_gaulss_b(family)
    checkpoint_count <- function(name) {
        value <- checkpoint_state[[name]]
        if (is.null(value) || !is.finite(value)) 0L else as.integer(value)
    }
    evaluations <- checkpoint_count('evaluation_count')
    score_evaluations <- checkpoint_count('score_evaluations')
    stochastic_score_evaluations <- checkpoint_count(
        'stochastic_score_evaluations'
    )
    cached_parameters <- NULL
    cached_evaluation <- NULL
    best_parameters <- NULL
    best_evaluation <- NULL
    # Inner solves retried from the best evaluation's solution after a warm
    # start failed.
    best_restarts <- 0L
    best_comparisons <- 0L
    best_switches <- 0L
    warm_solution <- NULL
    accepted_parameters <- NULL
    accepted_evaluation <- NULL
    warm_starts <- 0L
    cold_fallbacks <- 0L
    hybrid_warmup_active <- FALSE
    hybrid_rejected_solves <- 0L
    hybrid_rejected_seconds <- 0
    hybrid_reference_seconds <- numeric()
    hybrid_transition <- NULL
    score_plan <- NULL
    stochastic_score_plan <- NULL
    # Warm-up evaluations use the inner tolerance; the exact phase solves more
    # tightly so criterion noise stays below the trust-region improvements.
    active_inner_relative_tolerance <- control$inner_relative_tolerance
    checkpoint_phase <- if (is.null(checkpoint_state$phase)) {
        if (identical(control$gradient_method, 'hybrid')) {
            'stochastic'
        } else 'exact'
    } else checkpoint_state$phase
    write_checkpoint <- function(
            parameters=NULL, evaluation=NULL, phase=checkpoint_phase,
            stage='optimization', optimization=NULL
    ) {
        if (is.null(checkpoint)) return(invisible(FALSE))
        checkpoint_state$stage <<- stage
        checkpoint_state$phase <<- phase
        checkpoint_state$evaluation_count <<- evaluations
        checkpoint_state$score_evaluations <<- score_evaluations
        checkpoint_state$stochastic_score_evaluations <<-
            stochastic_score_evaluations
        checkpoint_state$warm_starts <<- warm_starts
        checkpoint_state$cold_fallbacks <<- cold_fallbacks
        if (!is.null(parameters)) {
            checkpoint_state$current_log_sp <<- as.numeric(parameters)
        }
        if (!is.null(evaluation) && is.finite(evaluation$criterion)) {
            checkpoint_state$current_criterion <<- evaluation$criterion
        }
        if (!is.null(best_parameters) && !is.null(best_evaluation) &&
                is.finite(best_evaluation$criterion)) {
            checkpoint_state$best_log_sp <<- best_parameters
            checkpoint_state$best_criterion <<- best_evaluation$criterion
        }
        if (!is.null(optimization)) {
            checkpoint_state$optimization <<- optimization
        }
        checkpoint_state$updated_at <<- as.character(Sys.time())
        .checkpoint_write(checkpoint_state, checkpoint)
    }
    inflight_matches <- function(parameters) {
        state <- checkpoint_state$inflight
        is.list(state) && identical(
            as.numeric(state$parameters), as.numeric(parameters)
        )
    }
    write_inflight <- function(
            parameters, stage, inner=NULL, criterion_qncv=NULL,
            criterion_result=NULL, score=NULL
    ) {
        if (is.null(checkpoint)) return(invisible(FALSE))
        checkpoint_state$inflight <<- list(
            parameters=as.numeric(parameters),
            stage=stage,
            inner=inner,
            criterion_qncv=criterion_qncv,
            criterion_result=criterion_result,
            score=score,
            updated_at=as.character(Sys.time())
        )
        checkpoint_state$updated_at <<- as.character(Sys.time())
        .checkpoint_write(checkpoint_state, checkpoint)
    }
    if (resumed && !is.null(reporter)) reporter$emit(
        1L,
        'checkpoint resumed',
        path=checkpoint,
        stage=checkpoint_state$stage,
        phase=checkpoint_phase,
        evaluations=evaluations,
        best=checkpoint_state$best_criterion
    )
    if (failed_checkpoint && !is.null(reporter)) reporter$emit(
        1L,
        'failed checkpoint discarded',
        path=checkpoint,
        criterion=raw_checkpoint_state$current_criterion
    )
    dimension <- sum(vapply(assemblies, `[[`, integer(1), 'dimension'))
    gradient_probes <- if (identical(control$gradient_method, 'hybrid')) {
        .deterministic_rademacher(dimension, control$gradient_probes)
    } else NULL
    remember <- function(log_sp, value) {
        cached_parameters <<- as.numeric(log_sp)
        cached_evaluation <<- value
        value
    }
    invalid_evaluation <- function(log_sp, reason) {
        score <- numeric(length(log_sp))
        finite <- is.finite(log_sp)
        excess <- pmax(abs(log_sp[finite]) - 25, 0)
        score[finite] <- 2 * sign(log_sp[finite]) * excess
        if (!is.null(best_parameters) && !any(excess > 0) && all(finite)) {
            score <- 2 * (log_sp - best_parameters)
        }
        value <- list(
            criterion=1e50 + sum(excess^2),
            score=score,
            solution=NULL,
            invalid_reason=reason
        )
        cached <- .cdrgam_gaulss_cache_candidate(
            log_sp, value, best_parameters, best_evaluation
        )
        remember(log_sp, cached)
        value
    }
    score_evaluation <- function(log_sp, value) {
        if (!is.null(value$score) || is.null(value$solution)) return(value)
        score_evaluations <<- score_evaluations + 1L
        score_started <- proc.time()[['elapsed']]
        inflight <- if (inflight_matches(log_sp)) {
            checkpoint_state$inflight
        } else NULL
        inner_state <- .cdrgam_gaulss_solution_resume_state(value$solution)
        score_checkpoint <- function(state) write_inflight(
            log_sp, 'exact_score', inner=inner_state,
            criterion_result=value$solution$qncv, score=state
        )
        scored <- tryCatch(
            list(
                value=if (qncv) {
                    .cdrgam_gaulss_sparse_qncv_score(
                        assemblies,
                        value$solution,
                        value$solution$sp,
                        family,
                        gamma=control$gamma,
                        batch_size=control$qncv_batch_size,
                        cores=control$cores,
                        workers=control$gradient_workers,
                        score_batch_size=control$score_batch_size,
                        resume=if (is.list(inflight)) inflight$score else NULL,
                        checkpoint=score_checkpoint
                    )
                } else {
                    .cdrgam_with_blas_threads(
                        control$gradient_blas_threads,
                        .cdrgam_gaulss_sparse_score(
                            assemblies,
                            value$solution,
                            value$solution$sp,
                            family,
                            workers=control$gradient_workers,
                            batch_size=control$score_batch_size
                        )
                    )
                },
                error=NULL
            ),
            error=function(error) list(
                value=NULL, error=conditionMessage(error)
            )
        )
        score <- scored$value
        if (is.null(score) || any(!is.finite(score))) {
            reason <- if (is.null(score)) {
                paste('exact outer score failed:', scored$error)
            } else 'exact outer score was not finite'
            if (!is.null(reporter)) reporter$emit(
                1L,
                'outer exact score failed',
                evaluation=evaluations,
                reason=reason
            )
            stop(reason, call.=FALSE)
        }
        score_plan <<- attr(score, 'score_plan')
        value$score <- as.numeric(score)
        remember(log_sp, value)
        if (!is.null(best_parameters) && identical(
                as.numeric(log_sp), best_parameters)) {
            best_evaluation <<- value
        }
        checkpoint_state$inflight <<- NULL
        write_checkpoint(log_sp, value, phase='exact')
        if (!is.null(reporter)) reporter$emit(
            1L,
            'outer exact score complete',
            evaluation=evaluations,
            seconds=format(
                proc.time()[['elapsed']] - score_started,
                digits=5
            ),
            batches=score_plan$batches,
            batch_size=score_plan$batch_size,
            workers=score_plan$workers,
            criterion=format(value$criterion, digits=10),
            maximum_score=if (length(value$score)) {
                format(max(abs(value$score)), digits=5)
            } else 'none'
        )
        value
    }
    evaluate <- function(log_sp, need_score=FALSE) {
        if (!is.null(cached_parameters) && identical(
                as.numeric(log_sp), cached_parameters)) {
            if (need_score) {
                return(score_evaluation(log_sp, cached_evaluation))
            }
            return(cached_evaluation)
        }
        evaluations <<- evaluations + 1L
        evaluation_started <- proc.time()[['elapsed']]
        inflight <- if (inflight_matches(log_sp)) {
            checkpoint_state$inflight
        } else NULL
        if (any(!is.finite(log_sp)) || any(abs(log_sp) > 25)) {
            return(invalid_evaluation(
                log_sp, 'smoothing parameters left the finite search region'
            ))
        }
        last_inner_checkpoint <- -Inf
        inner_checkpoint <- function(state) {
            now <- proc.time()[['elapsed']]
            if (!is.finite(last_inner_checkpoint) ||
                    now - last_inner_checkpoint >= 60) {
                write_inflight(log_sp, 'inner', inner=state)
                last_inner_checkpoint <<- now
            }
            invisible(NULL)
        }
        solve_fixed <- function(initial) {
            if (hybrid_warmup_active) {
                policy <- .hybrid_rejection_policy(
                    hybrid_rejected_solves,
                    hybrid_rejected_seconds,
                    hybrid_reference_seconds
                )
                if (policy$transition) {
                    hybrid_transition <<- policy
                    if (!is.null(reporter)) reporter$emit(
                        1L,
                        'stochastic warm-up transition requested',
                        reason=policy$reason,
                        rejected_solves=policy$rejected_solves,
                        rejected_seconds=format(
                            policy$rejected_seconds, digits=5
                        ),
                        reference_seconds=format(
                            policy$reference_seconds, digits=5
                        ),
                        exact_score_budget_seconds=format(
                            policy$seconds_limit, digits=5
                        )
                    )
                    stop(.hybrid_transition_condition(policy))
                }
            }
            solve_started <- proc.time()[['elapsed']]
            inner_progress <- if (is.null(reporter)) NULL else {
                function(event, ...) reporter$emit(
                    1L,
                    paste('inner', event),
                    evaluation=evaluations,
                    ...
                )
            }
            result <- tryCatch({
                solution <- .cdrgam_gaulss_sparse_fixed(
                    assemblies, exp(log_sp), b,
                    tolerance=control$inner_tolerance,
                    relative_tolerance=active_inner_relative_tolerance,
                    maxit=control$inner_maxit,
                    initial=initial,
                    cores=control$cores,
                    schur_rank=control$inner_schur_rank,
                    algorithm=control$inner_algorithm,
                    progress=inner_progress,
                    checkpoint=inner_checkpoint
                )
                total_iterations <- max(
                    solution$iterations,
                    if (length(solution$mixed_iterations) == 1L) {
                        solution$mixed_iterations
                    } else 0L
                )
                maximum_damping <- solution$maximum_damping
                continuations <- 0L
                while (!isTRUE(solution$converged) &&
                        identical(solution$termination, 'iteration limit') &&
                        total_iterations < control$inner_adaptive_maxit &&
                        is.finite(solution$directional_derivative) &&
                        solution$directional_derivative < 0 &&
                        is.finite(solution$best_line_search_change) &&
                        solution$best_line_search_change < 0) {
                    remaining <- control$inner_adaptive_maxit -
                        total_iterations
                    continuations <- continuations + 1L
                    if (!is.null(reporter)) reporter$emit(
                        1L,
                        'inner solve continuation',
                        evaluation=evaluations,
                        completed_iterations=total_iterations,
                        remaining_iterations=remaining,
                        gradient=format(solution$gradient_norm, digits=5),
                        best_change=format(
                            solution$best_line_search_change,
                            digits=5
                        )
                    )
                    continued <- .cdrgam_gaulss_sparse_fixed(
                        assemblies, exp(log_sp), b,
                        tolerance=control$inner_tolerance,
                        relative_tolerance=active_inner_relative_tolerance,
                        maxit=min(control$inner_maxit, remaining),
                        initial=solution,
                        cores=control$cores,
                        schur_rank=control$inner_schur_rank,
                        algorithm=control$inner_algorithm,
                        progress=inner_progress,
                        checkpoint=inner_checkpoint
                    )
                    total_iterations <- total_iterations +
                        continued$iterations
                    maximum_damping <- max(
                        maximum_damping,
                        continued$maximum_damping
                    )
                    solution <- continued
                }
                solution$iterations <- total_iterations
                solution$continuations <- continuations
                solution$maximum_damping <- maximum_damping
                if (identical(control$laplace_hessian, 'expected')) {
                    solution <- .cdrgam_gaulss_laplace_expected(
                        assemblies, solution, b, workers=control$cores
                    )
                }
                list(solution=solution, error=NULL)
            }, error=function(error) {
                list(solution=NULL, error=conditionMessage(error))
            })
            if (hybrid_warmup_active) {
                hybrid_rejected_solves <<- hybrid_rejected_solves + 1L
                hybrid_rejected_seconds <<- hybrid_rejected_seconds +
                    proc.time()[['elapsed']] - solve_started
            }
            result
        }
        fixed_failure <- function(result) {
            if (is.null(result$solution)) {
                return(paste('failed:', result$error))
            }
            solution <- result$solution
            paste0(
                solution$termination,
                ' after ', solution$iterations, ' iterations',
                '; maximum penalized score ',
                format(solution$gradient_norm, digits=5),
                '; proposed-step norm ',
                format(solution$step_norm, digits=5),
                '; step mode ', solution$step_mode,
                '; maximum damping ',
                format(solution$maximum_damping, digits=5)
            )
        }
        resume_solution <- if (is.list(inflight) &&
                is.list(inflight$inner)) inflight$inner else NULL
        initial_solution <- if (!is.null(resume_solution)) {
            resume_solution
        } else warm_solution
        used_warm_start <- !is.null(initial_solution)
        if (used_warm_start) warm_starts <<- warm_starts + 1L
        fixed <- solve_fixed(initial_solution)
        warm_failure <- if (is.null(fixed$solution) ||
                !isTRUE(fixed$solution$converged)) {
            fixed_failure(fixed)
        } else NULL
        # A warm start that fails, including one that ends at a saddle, is
        # retried from the solution of the best evaluation so far, then from
        # the default start.
        best_solution <- if (is.list(best_evaluation)) {
            best_evaluation$solution
        } else NULL
        if (used_warm_start && !is.null(best_solution) &&
                !identical(best_solution, initial_solution) &&
                (is.null(fixed$solution) || !isTRUE(fixed$solution$converged))) {
            best_restarts <<- best_restarts + 1L
            fixed <- solve_fixed(best_solution)
        } else if (used_warm_start && !is.null(best_solution) &&
                !identical(best_solution, initial_solution)) {
            # Inner minima depend on the start. When the warm start did not
            # come from the best evaluation, the inner solve also starts from
            # the best evaluation's solution, and the lower penalized
            # objective is kept. This keeps the criterion from changing
            # minima only because the previous evaluation reached another.
            best_comparisons <<- best_comparisons + 1L
            alternative <- solve_fixed(best_solution)
            if (!is.null(alternative$solution) &&
                    isTRUE(alternative$solution$converged) &&
                    alternative$solution$objective <
                        fixed$solution$objective -
                        sqrt(.Machine$double.eps) *
                            max(1, abs(fixed$solution$objective))) {
                best_switches <<- best_switches + 1L
                if (!is.null(reporter)) reporter$emit(
                    2L,
                    'outer inner minimum replaced',
                    evaluation=evaluations,
                    warm_objective=format(fixed$solution$objective, digits=10),
                    best_start_objective=format(
                        alternative$solution$objective, digits=10
                    )
                )
                fixed <- alternative
            }
        }
        if (used_warm_start && (is.null(fixed$solution) ||
                !isTRUE(fixed$solution$converged))) {
            cold_fallbacks <<- cold_fallbacks + 1L
            fixed <- solve_fixed(NULL)
        }
        solution <- fixed$solution
        if (is.null(solution)) {
            reason <- paste('inner solve failed:', fixed$error)
            if (!is.null(warm_failure)) {
                reason <- paste(reason, 'warm-start result:', warm_failure)
            }
            if (!is.null(reporter)) reporter$emit(
                1L,
                'outer inner solve rejected',
                evaluation=evaluations,
                warm_start=used_warm_start,
                reason=reason
            )
            return(invalid_evaluation(log_sp, reason))
        }
        if (!isTRUE(solution$converged)) {
            reason <- paste0(
                'inner solve did not converge after ', solution$iterations,
                ' iterations; maximum penalized score ',
                format(solution$gradient_norm, digits=5),
                '; termination ', solution$termination,
                '; proposed-step norm ',
                format(solution$step_norm, digits=5),
                '; directional derivative ',
                format(solution$directional_derivative, digits=5),
                '; best line-search change ',
                format(solution$best_line_search_change, digits=5),
                '; objective ', format(solution$objective, digits=10),
                '; step mode ', solution$step_mode,
                '; maximum damping ',
                format(solution$maximum_damping, digits=5)
            )
            if (!is.null(warm_failure)) {
                reason <- paste(reason, 'warm-start result:', warm_failure)
            }
            if (!is.null(reporter)) reporter$emit(
                1L,
                'outer inner solve rejected',
                evaluation=evaluations,
                warm_start=used_warm_start,
                reason=reason
            )
            return(invalid_evaluation(log_sp, reason))
        }
        warm_solution <<- solution
        inner_state <- .cdrgam_gaulss_solution_resume_state(solution)
        write_inflight(log_sp, 'criterion_ready', inner=inner_state)
        inner_seconds <- proc.time()[['elapsed']] - evaluation_started
        if (!is.null(reporter)) reporter$emit(
            1L,
            'outer inner solve complete',
            evaluation=evaluations,
            seconds=format(inner_seconds, digits=5),
            iterations=solution$iterations,
            moment_workers=solution$moment_workers,
            linear_iterations=solution$linear_iterations,
            linear_residual=format(solution$linear_residual, digits=5),
            warm_start=used_warm_start,
            cold_fallback=used_warm_start && !isTRUE(solution$warm_started)
        )
        criterion_evaluation <- if (qncv) {
            if (is.list(inflight) &&
                    is.list(inflight$criterion_result)) {
                inflight$criterion_result
            } else {
                criterion_checkpoint <- function(state) write_inflight(
                    log_sp, 'criterion', inner=inner_state,
                    criterion_qncv=state
                )
                result <- .cdrgam_gaulss_sparse_qncv(
                    assemblies,
                    solution,
                    gamma=control$gamma,
                    batch_size=control$qncv_batch_size,
                    workers=control$gradient_workers,
                    blas_threads=control$gradient_blas_threads,
                    resume=if (is.list(inflight)) {
                        inflight$criterion_qncv
                    } else NULL,
                    checkpoint=criterion_checkpoint
                )
                write_inflight(
                    log_sp, 'score_ready', inner=inner_state,
                    criterion_result=result,
                    score=if (is.list(inflight)) inflight$score else NULL
                )
                result
            }
        } else NULL
        if (qncv) {
            criterion <- criterion_evaluation$criterion
        } else {
            penalty_determinant <- 0
            offset <- 0L
            for (parameter in names(assemblies)) {
                count <- counts[[parameter]]
                indices <- offset + seq_len(count)
                penalty_determinant <- penalty_determinant +
                    .sparse_penalty_logdet(
                        assemblies[[parameter]]$blocks,
                        exp(log_sp[indices])
                    )$value
                offset <- offset + count
            }
            criterion <- 2 * solution$objective +
                .cdr_factor_logdet(.cdrgam_gaulss_laplace_factor(solution)) -
                    penalty_determinant
        }
        if (!is.finite(criterion)) {
            return(invalid_evaluation(
                log_sp,
                paste(control$criterion, 'criterion was not finite')
            ))
        }
        solution$criterion <- criterion
        solution$sp <- exp(log_sp)
        if (qncv) solution$qncv <- criterion_evaluation
        value <- list(
            criterion=criterion,
            score=NULL,
            solution=solution,
            inner_seconds=inner_seconds
        )
        remember(log_sp, value)
        if (is.null(best_evaluation) || is.null(best_evaluation$solution) ||
                criterion < best_evaluation$criterion) {
            best_parameters <<- as.numeric(log_sp)
            best_evaluation <<- value
        }
        if (need_score) score_evaluation(log_sp, value) else value
    }
    if (!length(initial_log_sp)) {
        evaluated <- evaluate(numeric())
        solution <- evaluated$solution
        optimization <- list(
            par=numeric(), value=solution$criterion,
            convergence=0L,
            counts=c(`function`=1L, gradient=NA_integer_)
        )
        write_checkpoint(
            numeric(), evaluated, phase='exact', stage='complete',
            optimization=optimization
        )
        return(list(
            optimization=optimization,
            solution=solution,
            evaluations=evaluations,
            score_evaluations=score_evaluations,
            stochastic_score_evaluations=stochastic_score_evaluations,
            warm_starts=warm_starts,
            cold_fallbacks=cold_fallbacks,
            best_restarts=best_restarts,
            best_comparisons=best_comparisons,
            best_switches=best_switches,
            score_plan=score_plan,
            stochastic_score_plan=stochastic_score_plan
        ))
    }
    objective <- function(parameters) evaluate(parameters)$criterion
    objective_validity <- function(parameters, criterion) {
        value <- evaluate(parameters)
        is.finite(criterion) && !is.null(value$solution)
    }
    score <- function(parameters) evaluate(parameters, need_score=TRUE)$score
    stochastic_score <- function(parameters) {
        value <- evaluate(parameters)
        if (is.null(value$solution)) return(value$score)
        stochastic_score_evaluations <<- stochastic_score_evaluations + 1L
        started <- proc.time()[['elapsed']]
        stochastic <- tryCatch(
            list(
                value=.cdrgam_gaulss_sparse_stochastic_score(
                    assemblies,
                    value$solution,
                    value$solution$sp,
                    family,
                    gradient_probes
                ),
                error=NULL
            ),
            error=function(error) list(
                value=NULL, error=conditionMessage(error)
            )
        )
        if (is.null(stochastic$value) || any(!is.finite(stochastic$value))) {
            reason <- if (is.null(stochastic$value)) {
                paste('stochastic outer score failed:', stochastic$error)
            } else 'stochastic outer score was not finite'
            return(invalid_evaluation(parameters, reason)$score)
        }
        stochastic_score_plan <<- attr(stochastic$value, 'score_plan')
        hybrid_reference_seconds <<- c(
            utils::tail(hybrid_reference_seconds, 8L),
            value$inner_seconds
        )
        hybrid_rejected_solves <<- 0L
        hybrid_rejected_seconds <<- 0
        write_checkpoint(parameters, value, phase='stochastic')
        if (!is.null(reporter)) reporter$emit(
            1L,
            'outer stochastic score complete',
            evaluation=evaluations,
            probes=stochastic_score_plan$probes,
            seconds=format(proc.time()[['elapsed']] - started, digits=5),
            criterion=format(value$criterion, digits=10),
            maximum_score=format(max(abs(stochastic$value)), digits=5)
        )
        as.numeric(stochastic$value)
    }
    parameters <- if (!is.null(checkpoint_state$best_log_sp)) {
        as.numeric(checkpoint_state$best_log_sp)
    } else if (!is.null(checkpoint_state$current_log_sp)) {
        as.numeric(checkpoint_state$current_log_sp)
    } else initial_log_sp
    total_counts <- checkpoint_state$optimizer_counts
    if (is.null(total_counts) || length(total_counts) != 2L) {
        total_counts <- c(`function`=0L, gradient=0L)
    }
    stochastic_warmup <- checkpoint_state$stochastic_warmup
    completed_optimization <- if (
        identical(checkpoint_state$stage, 'complete')
    ) checkpoint_state$optimization else NULL
    efs_warmup <- NULL
    run_efs <- !qncv && identical(control$warmup, 'efs') &&
        is.null(checkpoint_state$efs_warmup) &&
        (!resumed || !identical(checkpoint_state$phase, 'exact')) &&
        !identical(checkpoint_state$stage, 'complete')
    if (run_efs) {
        if (!is.null(reporter)) reporter$phase(
            'Fellner-Schall smoothing-parameter warm-up',
            maximum_iterations=control$efs_maxit
        )
        efs_warmup <- .cdrgam_efs_optimize(
            evaluate=function(log_sp) evaluate(log_sp),
            ratios=function(evaluation, log_sp) {
                .cdrgam_gaulss_efs_ratios(
                    assemblies, evaluation$solution, exp(log_sp),
                    workers=control$gradient_workers
                )
            },
            log_sp=parameters,
            lower=rep.int(-25, length(parameters)),
            upper=rep.int(25, length(parameters)),
            maxit=control$efs_maxit,
            reporter=reporter
        )
        parameters <- efs_warmup$log_sp
        # Smoothing parameters still moving toward a limit start the exact
        # phase on the search bound, where the projected trust region treats
        # them as inactive instead of repeatedly shrinking along them.
        if (length(efs_warmup$drifting)) {
            parameters[efs_warmup$drifting] <-
                25 * sign(parameters[efs_warmup$drifting])
        }
        frozen <- evaluate(parameters)
        if (is.null(frozen$solution) || !is.finite(frozen$criterion) ||
                frozen$criterion > efs_warmup$criterion +
                    1e-6 * max(1, abs(efs_warmup$criterion))) {
            parameters <- efs_warmup$log_sp
            efs_warmup$drifting <- integer()
        }
        if (!is.null(best_parameters)) {
            warm_solution <- evaluate(parameters)$solution
        }
        checkpoint_phase <- 'exact'
        checkpoint_state$efs_warmup <- efs_warmup[c(
            'status', 'iterations', 'drifting', 'criterion'
        )]
        write_checkpoint(parameters, evaluate(parameters), phase='exact')
        if (!is.null(reporter)) reporter$phase(
            'exact smoothing-parameter refinement',
            criterion=format(evaluate(parameters)$criterion, digits=10),
            transition=paste0(
                'Fellner-Schall warm-up ', efs_warmup$status, ' after ',
                efs_warmup$iterations, ' iterations; ',
                length(efs_warmup$drifting), ' parameter(s) set to a bound'
            )
        )
    }
    run_stochastic <- !qncv &&
        identical(control$gradient_method, 'hybrid') &&
        identical(control$warmup, 'stochastic') &&
        !identical(checkpoint_phase, 'exact') &&
        !identical(checkpoint_state$stage, 'complete')
    if (run_stochastic) {
        warmup_limit <- min(25L, control$optimizer_maxit)
        prior_warmup_scores <- stochastic_score_evaluations
        remaining_warmup <- max(0L, warmup_limit - prior_warmup_scores)
        if (!is.null(reporter)) reporter$phase(
            'stochastic smoothing-parameter warm-up',
            probes=control$gradient_probes,
            maximum_iterations=remaining_warmup
        )
        warmup_evaluations <- evaluations
        warmup_scores <- stochastic_score_evaluations
        hybrid_warmup_active <- remaining_warmup > 0L
        stochastic_warmup <- if (!remaining_warmup) {
            list(
                par=parameters,
                value=evaluate(parameters)$criterion,
                counts=c(`function`=0L, gradient=0L),
                convergence=1L,
                message='stochastic warm-up iteration budget was exhausted'
            )
        } else tryCatch(
            stats::optim(
                par=parameters,
                fn=objective,
                gr=stochastic_score,
                method='BFGS',
                control=list(
                    maxit=remaining_warmup,
                    reltol=1e-7
                )
            ),
            cdrgam_hybrid_transition=function(condition) list(
                par=best_parameters,
                value=best_evaluation$criterion,
                counts=c(
                    `function`=evaluations - warmup_evaluations,
                    gradient=stochastic_score_evaluations - warmup_scores
                ),
                convergence=1L,
                message=condition$message,
                transition=hybrid_transition
            ),
            finally={
                hybrid_warmup_active <- FALSE
            }
        )
        total_counts <- total_counts + stochastic_warmup$counts
        if (!is.null(best_parameters)) {
            parameters <- best_parameters
            warm_solution <- best_evaluation$solution
            cached_parameters <- best_parameters
            cached_evaluation <- best_evaluation
            best_evaluation <- score_evaluation(
                best_parameters, best_evaluation
            )
        }
        checkpoint_phase <- 'exact'
        checkpoint_state$stochastic_complete <- TRUE
        checkpoint_state$stochastic_warmup <- stochastic_warmup
        checkpoint_state$optimizer_counts <- total_counts
        write_checkpoint(parameters, best_evaluation, phase='exact')
        if (!is.null(reporter)) reporter$phase(
            'exact smoothing-parameter refinement',
            criterion=format(evaluate(parameters)$criterion, digits=10),
            transition=if (is.null(stochastic_warmup$transition)) {
                'stochastic warm-up completed'
            } else stochastic_warmup$transition$reason
        )
    }
    if (!identical(
            control$exact_inner_relative_tolerance,
            active_inner_relative_tolerance
        )) {
        active_inner_relative_tolerance <- control$exact_inner_relative_tolerance
        # Discard loosely solved evaluations so that the exact phase compares
        # only criteria solved to the same precision.
        cached_parameters <- NULL
        cached_evaluation <- NULL
        best_parameters <- NULL
        best_evaluation <- NULL
        if (length(parameters)) {
            refreshed <- evaluate(parameters)
            if (!is.null(refreshed$solution)) {
                warm_solution <- refreshed$solution
            }
        }
    }
    lower_bound <- rep.int(-25, length(parameters))
    upper_bound <- rep.int(25, length(parameters))
    exact_base_counts <- checkpoint_state$exact_base_counts
    if (is.null(exact_base_counts) || length(exact_base_counts) != 2L) {
        exact_base_counts <- total_counts
    }
    checkpoint_state$exact_base_counts <- exact_base_counts
    directional_diagnostic <- NULL
    optimizer_progress_callback <- function(record) {
        if (isTRUE(record$accepted)) {
            matching_cache <- !is.null(cached_parameters) && identical(
                as.numeric(record$parameters), cached_parameters
            ) && !is.null(cached_evaluation$solution)
            if (matching_cache) {
                accepted_parameters <<- cached_parameters
                accepted_evaluation <<- cached_evaluation
            } else if (!is.null(best_parameters) && identical(
                    as.numeric(record$parameters), best_parameters
                ) && !is.null(best_evaluation$solution)) {
                accepted_parameters <<- best_parameters
                accepted_evaluation <<- best_evaluation
            }
        } else if (identical(record$event, 'rejected') &&
                !is.null(accepted_evaluation$solution)) {
            warm_solution <<- accepted_evaluation$solution
        }
        optimizer_state <- record$optimizer_state
        record$optimizer_state <- NULL
        checkpoint_state$optimizer_state <<- optimizer_state
        checkpoint_state$optimizer_progress <<- record
        state_counts <- c(
            `function`=optimizer_state$function_evaluations,
            gradient=optimizer_state$gradient_evaluations
        )
        checkpoint_state$optimizer_counts <<- exact_base_counts + state_counts
        optimizer_history <- checkpoint_state$optimizer_history
        if (is.null(optimizer_history)) optimizer_history <- list()
        optimizer_history[[length(optimizer_history) + 1L]] <- record
        if (length(optimizer_history) > 1000L) {
            optimizer_history <- utils::tail(optimizer_history, 1000L)
        }
        checkpoint_state$optimizer_history <<- optimizer_history
        write_checkpoint(
            record$parameters,
            list(criterion=record$criterion),
            phase='exact'
        )
        if (!is.null(reporter)) reporter$emit(
            1L,
            paste('outer', record$event),
            iteration=record$iteration,
            criterion=format(record$criterion, digits=10),
            projected_gradient=format(
                record$projected_gradient_max,
                digits=5
            ),
            gradient_ratio=format(record$gradient_ratio, digits=5),
            step_max=format(record$step_max, digits=5),
            trust_radius=format(record$trust_radius, digits=5),
            actual_improvement=format(
                record$actual_improvement,
                digits=5
            ),
            acceptance_ratio=format(record$acceptance_ratio, digits=5),
            accepted=record$accepted,
            rejected=record$rejected_steps,
            consecutive_rejections=record$consecutive_rejections,
            step_type=record$step_type,
            curvature_resets=record$curvature_resets,
            curvature_reset=record$curvature_reset,
            recovery_resets=record$recovery_resets
        )
        invisible(record)
    }
    curvature_recovery_assessment <- function(
            log_sp,
            criterion,
            gradient,
            objective_noise=0
    ) {
        scale <- max(1, max(abs(gradient)))
        list(
            converged=FALSE,
            message='diagonal outer-curvature recovery requested',
            restart_hessian=diag(scale, length(gradient)),
            restart_radius=min(control$optimizer_trust_radius, 0.1),
            diagnostics=list(
                criterion=criterion,
                maximum_score=max(abs(gradient)),
                objective_noise=objective_noise
            )
        )
    }
    stagnation_diagnostic <- function(
            log_sp,
            criterion,
            gradient,
            objective_noise=0
    ) {
        diagnostic <- .outer_directional_derivative_check(
            log_sp,
            criterion,
            gradient,
            objective,
            lower_bound,
            upper_bound,
            objective_noise=objective_noise,
            objective_validity=objective_validity
        )
        directional_diagnostic <<- diagnostic
        if (!is.null(reporter)) reporter$emit(
            1L,
            'outer directional derivative check',
            criterion=format(criterion, digits=10),
            analytic=format(diagnostic$analytic, digits=5),
            finite_difference=format(
                diagnostic$finite_difference,
                digits=5
            ),
            discrepancy=format(diagnostic$discrepancy, digits=5),
            tolerance=format(diagnostic$tolerance, digits=5),
            consistent=diagnostic$consistent,
            step=diagnostic$step
        )
        diagnostic$message <- paste0(
            diagnostic$message,
            ' (analytic ', format(diagnostic$analytic, digits=5),
            ', finite difference ',
            format(diagnostic$finite_difference, digits=5), ')'
        )
        diagnostic
    }
    optimization <- completed_optimization
    if (!is.null(completed_optimization)) {
        parameters <- completed_optimization$par
        if (!is.null(reporter)) reporter$phase(
            'completed smoothing-parameter optimization recovered',
            criterion=format(completed_optimization$value, digits=10)
        )
    } else {
        saved_optimizer_state <- checkpoint_state$optimizer_state
        use_optimizer_state <- is.list(saved_optimizer_state) &&
            length(saved_optimizer_state$parameters) == length(parameters) &&
            all(is.finite(saved_optimizer_state$parameters)) &&
            length(checkpoint_state$best_criterion) == 1L &&
            is.finite(checkpoint_state$best_criterion)
        if (use_optimizer_state) {
            parameters <- as.numeric(saved_optimizer_state$parameters)
        } else {
            parameters <- .cdrgam_gaulss_recover_start(
                parameters, evaluate, upper_bound,
                best_parameters=best_parameters, reporter=reporter
            )
        }
        optimization <- .safeguarded_outer_bfgs(
            par=parameters,
            fn=objective,
            gr=score,
            lower=lower_bound,
            upper=upper_bound,
            maxit=control$optimizer_maxit,
            gradient_tolerance=control$optimizer_gradient_tolerance,
            relative_tolerance=control$optimizer_relative_tolerance,
            initial_radius=control$optimizer_trust_radius,
            progress=optimizer_progress_callback,
            state=if (use_optimizer_state) saved_optimizer_state else NULL,
            convergence_assessment=curvature_recovery_assessment,
            stagnation_diagnostic=stagnation_diagnostic,
            objective_validity=objective_validity
        )
        total_counts <- exact_base_counts + optimization$counts
        optimization$counts <- total_counts
        optimization$directional_diagnostic <- directional_diagnostic
        checkpoint_state$optimizer_counts <- total_counts
    }
    optimization$stochastic_warmup <- stochastic_warmup
    retained <- evaluate(optimization$par, need_score=TRUE)
    # Replace the endpoint only when an earlier evaluation is lower by more
    # than inner-solve noise; otherwise a point that met the gradient
    # tolerance would be exchanged for one that differs only by noise.
    replacement_tolerance <- if (is.null(retained$solution)) 0 else {
        1e-9 * (1 + abs(retained$criterion))
    }
    recovered <- is.null(retained$solution) ||
        (!is.null(best_evaluation) &&
            best_evaluation$criterion <
                retained$criterion - replacement_tolerance)
    if (recovered && !is.null(best_evaluation)) {
        best_evaluation <- score_evaluation(best_parameters, best_evaluation)
        retained <- best_evaluation
        optimization$par <- best_parameters
        optimization$value <- best_evaluation$criterion
        optimization$gradient <- best_evaluation$score
        optimization$convergence <- 1L
        optimization$message <- paste0(
            optimization$message,
            '; optimizer endpoint was replaced by its best valid evaluation'
        )
    }
    projected_gradient <- optimization$gradient
    at_lower <- optimization$par <= lower_bound + 1e-10
    at_upper <- optimization$par >= upper_bound - 1e-10
    projected_gradient[at_lower & projected_gradient > 0] <- 0
    projected_gradient[at_upper & projected_gradient < 0] <- 0
    optimization$projected_gradient <- projected_gradient
    gradient_tolerance <- if (is.null(
        control$optimizer_relative_tolerance
    )) control$optimizer_gradient_tolerance else {
        5 * control$optimizer_relative_tolerance * abs(optimization$value)
    }
    optimization$gradient_tolerance <- gradient_tolerance
    if (max(abs(projected_gradient)) > gradient_tolerance) {
        optimization$convergence <- 1L
        score_message <- paste0(
            'outer score ',
            format(max(abs(projected_gradient)), digits=5),
            ' exceeds tolerance ',
            format(gradient_tolerance, digits=5)
        )
        if (is.null(optimization$message) || !nzchar(optimization$message)) {
            optimization$message <- score_message
        } else if (!grepl(score_message, optimization$message, fixed=TRUE)) {
            optimization$message <- paste(
                optimization$message,
                score_message,
                sep='; '
            )
        }
    } else {
        optimization$convergence <- 0L
    }
    solution <- retained$solution
    if (is.null(solution)) {
        stop(
            'Sparse gaulss ', control$criterion,
            ' optimization ended at an invalid fit: ',
            retained$invalid_reason
        )
    }
    checkpoint_complete <- identical(optimization$convergence, 0L)
    if (!checkpoint_complete) {
        checkpoint_state$optimizer_state <- NULL
        checkpoint_state$optimization <- NULL
        checkpoint_state$optimizer_history <- list()
        checkpoint_state$optimizer_progress <- NULL
        checkpoint_state$exact_restart <-
            checkpoint_count('exact_restart') + 1L
    }
    write_checkpoint(
        optimization$par,
        retained,
        phase='exact',
        stage=if (checkpoint_complete) 'complete' else 'optimization',
        optimization=if (checkpoint_complete) optimization else NULL
    )
    list(
        optimization=optimization,
        solution=solution,
        evaluate=evaluate,
        bounds=list(lower=lower_bound, upper=upper_bound),
        finish_checkpoint=function(evaluation, optimization) {
            write_checkpoint(
                optimization$par, evaluation, phase='exact',
                stage=if (identical(optimization$convergence, 0L)) {
                    'complete'
                } else 'optimization',
                optimization=if (identical(optimization$convergence, 0L)) {
                    optimization
                }
            )
        },
        evaluations=evaluations,
        score_evaluations=score_evaluations,
        stochastic_score_evaluations=stochastic_score_evaluations,
        warm_starts=warm_starts,
        cold_fallbacks=cold_fallbacks,
        best_restarts=best_restarts,
        best_comparisons=best_comparisons,
        best_switches=best_switches,
        score_plan=score_plan,
        stochastic_score_plan=stochastic_score_plan,
        efs_warmup=if (is.null(efs_warmup)) NULL else efs_warmup[c(
            'status', 'iterations', 'drifting', 'criterion', 'history'
        )]
    )
}

.cdrgam_distributional_sparse_terms <- function(design, assemblies) {
    metadata <- list()
    labels <- character()
    parameter_terms <- vector('list', length(assemblies))
    names(parameter_terms) <- names(assemblies)
    offset <- 0L
    for (parameter in names(assemblies)) {
        terms <- design$parameters[[parameter]]$terms
        parameter_terms[[parameter]] <- integer(length(terms))
        local <- assemblies[[parameter]]$term_metadata
        for (term_index in seq_along(terms)) {
            info <- local[[term_index]]
            info$coefficient_index <- info$coefficient_index + offset
            metadata[[length(metadata) + 1L]] <- info
            labels[[length(labels) + 1L]] <- paste0(
                parameter, ':', terms[[term_index]]$name
            )
            parameter_terms[[parameter]][[term_index]] <- length(metadata)
        }
        offset <- offset + assemblies[[parameter]]$dimension
    }
    list(metadata=metadata, labels=labels, parameter_terms=parameter_terms)
}

.cdrgam_distributional_sparse_smooths <- function(assemblies) {
    output <- list()
    offset <- 0L
    for (parameter in names(assemblies)) {
        for (smooth in assemblies[[parameter]]$smooth) {
            smooth$first.para <- smooth$first.para + offset
            smooth$last.para <- smooth$last.para + offset
            smooth$label <- paste0(parameter, ':', smooth$label)
            output[[length(output) + 1L]] <- smooth
        }
        offset <- offset + assemblies[[parameter]]$dimension
    }
    output
}

.fit_distributional_sparse <- function(
        design, family, method=NULL, checkpoint=NULL, trace=FALSE,
        sparse_control=list(), gamma=1, ...
) {
    dots <- list(...)
    if (!is.null(dots$weights) && any(dots$weights != 1)) {
        stop(
            'gaulss does not support non-unit prior weights; mgcv accepts ',
            'but ignores them'
        )
    }
    if (!is.null(method) && !(method %in% c('REML', 'fREML', 'QNCV'))) {
        stop('The distributional sparse backend supports REML and QNCV')
    }
    criterion_method <- if (identical(method, 'QNCV')) 'QNCV' else 'REML'
    qncv <- identical(criterion_method, 'QNCV')
    if (length(gamma) != 1L || !is.numeric(gamma) ||
            !is.finite(gamma) || gamma <= 0) {
        stop('gamma must be one positive finite number')
    }
    if (qncv && !is.null(dots$nei)) {
        stop(
            'Sparse QNCV currently supports its default ',
            'leave-one-response-out neighborhoods only'
        )
    }
    allowed <- c(
        'crossprod_chunk_size', 'supernodal', 'optimizer_maxit',
        'optimizer_gradient_tolerance', 'optimizer_relative_tolerance',
        'optimizer_trust_radius',
        'inner_tolerance', 'inner_relative_tolerance', 'inner_maxit',
        'inner_adaptive_maxit',
        'inner_algorithm', 'inner_schur_rank',
        'cores', 'gradient',
        'gradient_probes', 'gradient_workers', 'score_batch_size',
        'qncv_batch_size', 'warmup', 'efs_maxit',
        'exact_inner_relative_tolerance', 'outer_hessian', 'laplace_hessian',
        'direction_endpoints'
    )
    unknown <- setdiff(names(sparse_control), allowed)
    if (length(unknown)) {
        stop(
            'Unsupported distributional sparse_control entries: ',
            paste(unknown, collapse=', ')
        )
    }
    control <- list(
        optimizer_maxit=if (is.null(sparse_control$optimizer_maxit)) {
            500L
        } else as.integer(sparse_control$optimizer_maxit),
        # By default the outer optimizer uses mgcv's relative convergence
        # test with mgcv's default conv.tol; an explicit absolute
        # optimizer_gradient_tolerance replaces it.
        optimizer_gradient_tolerance=
            sparse_control$optimizer_gradient_tolerance,
        optimizer_relative_tolerance=if (!is.null(
            sparse_control$optimizer_gradient_tolerance
        )) NULL else if (is.null(
            sparse_control$optimizer_relative_tolerance
        )) 1e-6 else sparse_control$optimizer_relative_tolerance,
        optimizer_trust_radius=if (is.null(
            sparse_control$optimizer_trust_radius
        )) 2 else sparse_control$optimizer_trust_radius,
        inner_tolerance=if (is.null(sparse_control$inner_tolerance)) {
            1e-5
        } else sparse_control$inner_tolerance,
        inner_relative_tolerance=if (is.null(
            sparse_control$inner_relative_tolerance
        )) 1e-8 else sparse_control$inner_relative_tolerance,
        exact_inner_relative_tolerance=if (is.null(
            sparse_control$exact_inner_relative_tolerance
        )) {
            min(1e-11, if (is.null(sparse_control$inner_relative_tolerance)) {
                1e-8
            } else sparse_control$inner_relative_tolerance)
        } else sparse_control$exact_inner_relative_tolerance,
        inner_maxit=if (is.null(sparse_control$inner_maxit)) {
            200L
        } else as.integer(sparse_control$inner_maxit),
        inner_adaptive_maxit=if (is.null(
            sparse_control$inner_adaptive_maxit
        )) {
            if (is.null(sparse_control$inner_maxit)) 600L else {
                as.integer(sparse_control$inner_maxit)
            }
        } else as.integer(sparse_control$inner_adaptive_maxit)
    )
    numeric_control <- unlist(control, use.names=FALSE)
    if (any(!is.finite(numeric_control)) || any(numeric_control <= 0)) {
        stop('Distributional sparse optimizer controls must be positive')
    }
    if (control$inner_adaptive_maxit < control$inner_maxit) {
        stop('inner_adaptive_maxit must be at least inner_maxit')
    }
    requested_inner_algorithm <- if (is.null(
        sparse_control$inner_algorithm
    )) {
        'auto'
    } else match.arg(
        sparse_control$inner_algorithm,
        c('auto', 'mixed', 'schur', 'alternating', 'joint')
    )
    control$inner_schur_rank <- if (is.null(
        sparse_control$inner_schur_rank
    )) 6L else .cdrgam_positive_integer(
        sparse_control$inner_schur_rank,
        'sparse_control$inner_schur_rank'
    )
    cores <- .cdrgam_available_cores(sparse_control$cores)
    gradient_requested <- if (is.null(sparse_control$gradient)) {
        'auto'
    } else {
        match.arg(sparse_control$gradient, c('auto', 'exact', 'hybrid'))
    }
    if (qncv && identical(gradient_requested, 'hybrid')) {
        stop('Sparse QNCV supports gradient="auto" or "exact"')
    }
    gradient_probes <- if (is.null(sparse_control$gradient_probes)) {
        64L
    } else {
        .cdrgam_positive_integer(
            sparse_control$gradient_probes,
            'sparse_control$gradient_probes'
        )
    }
    previous_blas_threads <- .cdrgam_blas_threads()
    on.exit(
        RhpcBLASctl::blas_set_num_threads(previous_blas_threads),
        add=TRUE
    )
    RhpcBLASctl::blas_set_num_threads(cores)
    reporter <- .new_solver_reporter(trace, 'distributional sparse')
    reporter$phase('parameter model and sparse-pattern setup')
    assemblies <- lapply(design$parameters, function(parameter_design) {
        do.call(
            .cdrgam_distributional_sparse_setup,
            c(
                list(design=parameter_design, sparse_control=sparse_control),
                dots
            )
        )
    })
    design_cache <- .cdrgam_distributional_cache_designs(assemblies)
    assemblies <- design_cache$assemblies
    reporter$emit(
        1L,
        'distributional design cache',
        enabled=design_cache$enabled,
        megabytes=format(design_cache$bytes / 1024^2, digits=5),
        projected_megabytes=format(
            design_cache$projected_bytes / 1024^2, digits=5
        ),
        memory_source=design_cache$memory_source,
        available_megabytes=format(
            design_cache$memory_available_bytes / 1024^2, digits=5
        )
    )
    y <- assemblies$location$setup$y
    if (!identical(y, assemblies$scale$setup$y)) {
        stop('Distributional parameter setups retained different responses')
    }
    score_tasks <- sum(vapply(
        assemblies,
        function(assembly) length(assembly$penalty_components),
        integer(1)
    ))
    dimension <- sum(vapply(assemblies, `[[`, integer(1), 'dimension'))
    joint_factor_bytes <- if (identical(requested_inner_algorithm, 'auto')) {
        .cdrgam_gaulss_joint_factor_bytes(assemblies)
    }
    control$inner_algorithm <- .cdrgam_gaulss_inner_algorithm(
        requested_inner_algorithm, dimension,
        factor_bytes=joint_factor_bytes,
        available_bytes=.cdrgam_memory_availability()$available_bytes
    )
    if (!is.null(joint_factor_bytes)) reporter$emit(
        1L,
        'inner algorithm selected',
        algorithm=control$inner_algorithm,
        joint_factor_megabytes=format(joint_factor_bytes / 1024^2, digits=5)
    )
    gradient_method <- if (qncv) {
        'exact'
    } else if (identical(gradient_requested, 'auto')) {
        if (dimension > max(512L, 4L * gradient_probes)) 'hybrid' else 'exact'
    } else gradient_requested
    gradient_plan <- .cdrgam_parallel_plan(
        cores,
        max(1L, score_tasks),
        sparse_control$gradient_workers
    )
    if (.Platform$OS.type == 'windows' &&
            !is.null(sparse_control$gradient_workers) &&
            sparse_control$gradient_workers > 1L) {
        warning(
            'Parallel exact distributional scores require fork support; ',
            'using one gradient worker on Windows',
            call.=FALSE
        )
    }
    control$cores <- cores
    control$inner_blas_threads <- cores
    control$gradient_method <- gradient_method
    # Expected information is the REML default because it keeps the Laplace
    # term well conditioned where the observed information is nearly
    # singular; "observed" reproduces mgcv. QNCV has no Laplace term.
    control$laplace_hessian <- if (is.null(sparse_control$laplace_hessian)) {
        if (qncv) 'observed' else 'expected'
    } else match.arg(
        sparse_control$laplace_hessian, c('observed', 'expected')
    )
    control$direction_endpoints <- if (
            is.null(sparse_control$direction_endpoints)) TRUE else {
        value <- sparse_control$direction_endpoints
        if (!is.logical(value) || length(value) != 1L || is.na(value)) {
            stop('sparse_control$direction_endpoints must be TRUE or FALSE',
                call.=FALSE)
        }
        value
    }
    if (qncv && identical(control$laplace_hessian, 'expected')) {
        stop('laplace_hessian="expected" applies to the REML criterion, not QNCV',
            call.=FALSE)
    }
    control$outer_hessian <- if (is.null(sparse_control$outer_hessian)) {
        'auto'
    } else match.arg(sparse_control$outer_hessian, c('auto', 'always', 'never'))
    warmup_requested <- if (is.null(sparse_control$warmup)) 'auto' else {
        match.arg(sparse_control$warmup, c('auto', 'efs', 'stochastic', 'none'))
    }
    # Large REML systems previously warmed up with stochastic scores; extended
    # Fellner-Schall updates need no line search and handle smoothing
    # parameters that drift toward either limit.
    control$warmup <- if (qncv) 'none' else if (identical(
            warmup_requested, 'auto'
        )) {
        if (identical(gradient_method, 'hybrid')) 'efs' else 'none'
    } else warmup_requested
    if (identical(control$warmup, 'stochastic') &&
            !identical(gradient_method, 'hybrid')) {
        stop('sparse_control$warmup = "stochastic" requires gradient = "hybrid"')
    }
    control$efs_maxit <- if (is.null(sparse_control$efs_maxit)) 30L else {
        .cdrgam_positive_integer(sparse_control$efs_maxit,
            'sparse_control$efs_maxit')
    }
    control$gradient_probes <- gradient_probes
    control$gradient_workers <- gradient_plan$workers
    control$gradient_blas_threads <- gradient_plan$blas_threads
    control$gradient_worker_source <- gradient_plan$worker_source
    control$score_batch_size <- if (is.null(sparse_control$score_batch_size)) {
        NULL
    } else {
        .cdrgam_positive_integer(
            sparse_control$score_batch_size,
            'sparse_control$score_batch_size'
        )
    }
    control$qncv_batch_size <- if (qncv) {
        memory <- .cdrgam_memory_availability()
        target_bytes <- if (is.finite(memory$available_bytes)) {
            min(256 * 1024^2, 0.05 * memory$available_bytes)
        } else 128 * 1024^2
        automatic <- max(1L, min(
            length(y),
            assemblies$location$crossprod_chunk_size,
            assemblies$scale$crossprod_chunk_size,
            floor(target_bytes / max(1, 32 * as.double(dimension)))
        ))
        if (is.null(sparse_control$qncv_batch_size)) {
            as.integer(automatic)
        } else min(
            length(y),
            .cdrgam_positive_integer(
                sparse_control$qncv_batch_size,
                'sparse_control$qncv_batch_size'
            )
        )
    } else NULL
    control$criterion <- criterion_method
    control$gamma <- gamma
    reporter$phase(
        'joint smoothing-parameter optimization',
        criterion=criterion_method,
        smoothing_parameters=score_tasks,
        requested_gradient=gradient_requested,
        gradient=control$gradient_method,
        gradient_probes=if (identical(
            control$gradient_method, 'hybrid'
        )) control$gradient_probes else 0L,
        cores=control$cores,
        inner_blas_threads=control$inner_blas_threads,
        gradient_workers=control$gradient_workers,
        gradient_blas_threads=control$gradient_blas_threads,
        exact_score_batching=if (qncv) {
            'memory-bounded Hessian directions and leave-out solves'
        } else 'memory-bounded shared traces',
        qncv_response_batch_size=if (qncv) {
            control$qncv_batch_size
        } else 0L,
        inner_schur_rank=if (identical(
            control$inner_algorithm, 'schur'
        )) control$inner_schur_rank else 0L,
        inner_solver=paste(
            'streamed sparse', control$inner_algorithm,
            .cdrgam_gaulss_inner_method(control$inner_algorithm)
        )
    )
    checkpoint_signature <- .cdrgam_distributional_checkpoint_signature(
        design, assemblies, family, control
    )
    result <- .cdrgam_with_blas_threads(
        control$inner_blas_threads,
        .cdrgam_gaulss_sparse_laml(
            assemblies, family, control, reporter=reporter,
            checkpoint=checkpoint,
            checkpoint_signature=checkpoint_signature
        )
    )
    if (qncv && !is.null(result$score_plan)) {
        control$gradient_workers_requested <-
            result$score_plan$requested_workers
        control$gradient_workers <- result$score_plan$workers
        control$gradient_blas_threads <- result$score_plan$blas_threads
        control$gradient_memory_limited <-
            result$score_plan$memory_limited
        control$gradient_memory_source <- result$score_plan$memory_source
        control$gradient_memory_available_bytes <-
            result$score_plan$memory_available_bytes
        control$gradient_memory_budget_bytes <-
            result$score_plan$memory_budget_bytes
        control$gradient_design_cache <- result$score_plan$design_cache
    }
    solution <- result$solution
    outer_curvature <- if (qncv) NULL else {
        .cdrgam_gaulss_outer_curvature(
            assemblies, solution, family, result$optimization, control,
            reporter=reporter
        )
    }
    if (!is.null(result$evaluate) &&
            identical(outer_curvature$status, 'computed')) {
        curvature_at <- function(log_sp) {
            evaluation <- result$evaluate(log_sp, need_score=TRUE)
            if (is.null(evaluation$solution)) return(NULL)
            local <- .cdrgam_gaulss_outer_curvature(
                assemblies, evaluation$solution, family,
                list(gradient=evaluation$score, value=evaluation$criterion),
                control, reporter=reporter
            )
            if (!identical(local$status, 'computed')) return(NULL)
            list(gradient=as.numeric(evaluation$score), hessian=unname(local$hessian),
                curvature=local, evaluation=evaluation)
        }
        polish <- .cdrgam_gaulss_newton_polish(
            result$evaluate, outer_curvature, result$optimization,
            result$bounds, control, curvature_at, reporter=reporter
        )
        if (isTRUE(polish$accepted)) {
            solution <- polish$evaluation$solution
            result$solution <- solution
            result$optimization <- polish$optimization
        }
        # Evaluations during the polish rewrite the checkpoint stage, so the
        # final state is written again.
        if (!polish$record$status %in% c(
                'not_applicable', 'already_polished')) {
            result$finish_checkpoint(
                if (isTRUE(polish$accepted)) polish$evaluation else
                    result$evaluate(result$optimization$par, need_score=TRUE),
                result$optimization
            )
        }
        if (!is.null(polish$curvature)) outer_curvature <- polish$curvature
        outer_curvature$newton_polish <- polish$record
        directions <- outer_curvature$negative_directions
        if (isTRUE(control$direction_endpoints) &&
                is.data.frame(directions) && any(directions$kind == 'single')) {
            outer_curvature$negative_directions <-
                .sparse_direction_endpoint_bounds(
                    directions, as.numeric(result$optimization$par),
                    rownames(outer_curvature$hessian),
                    result$bounds$lower, result$bounds$upper,
                    function(log_sp) result$evaluate(log_sp)$criterion,
                    result$optimization$value, reporter=reporter
                )
            # The endpoint solves replace the evaluator's cached state, so
            # the checkpoint is written again at the reported optimum.
            result$finish_checkpoint(
                result$evaluate(result$optimization$par, need_score=TRUE),
                result$optimization
            )
        }
    }
    result$evaluate <- NULL
    result$finish_checkpoint <- NULL
    dimensions <- vapply(assemblies, `[[`, integer(1), 'dimension')
    ranges <- split(seq_len(sum(dimensions)), rep(names(dimensions), dimensions))
    coefficient_names <- unlist(Map(function(parameter, assembly) {
        paste0(parameter, ':', assembly$coefficient_names)
    }, names(assemblies), assemblies), use.names=FALSE)
    coefficients <- stats::setNames(solution$coefficients, coefficient_names)
    likelihood_trace <- .sparse_logdet_score(
        solution$factor, solution$likelihood_hessian, chunk_size=256L
    )
    effective_df <- likelihood_trace
    term_info <- .cdrgam_distributional_sparse_terms(design, assemblies)
    smooths <- .cdrgam_distributional_sparse_smooths(assemblies)
    counts <- vapply(
        assemblies, function(assembly) length(assembly$penalty_components),
        integer(1)
    )
    sp_names <- unlist(Map(function(parameter, assembly) {
        paste0(parameter, ':', assembly$sp_names)
    }, names(assemblies), assemblies), use.names=FALSE)
    smoothing_parameters <- stats::setNames(solution$sp, sp_names)
    penalty_trace <- vapply(seq_along(solution$sp), function(i) {
        parameter <- if (i <= counts[['location']]) 'location' else 'scale'
        local_index <- if (identical(parameter, 'location')) {
            i
        } else i - counts[['location']]
        derivative <- Matrix::Matrix(
            0, sum(dimensions), sum(dimensions), sparse=TRUE
        )
        range <- ranges[[parameter]]
        derivative[range, range] <- solution$sp[[i]] *
            assemblies[[parameter]]$penalty_components[[local_index]]
        .sparse_logdet_score(solution$factor, derivative, chunk_size=256L)
    }, numeric(1))
    parameter_preparation <- lapply(
        design$parameters, .cdrgam_distributional_preparation
    )
    identifiability <- lapply(design$parameters, `[[`, 'identifiability')
    output <- list(
        coefficients=coefficients,
        fitted.values=solution$fitted_values,
        residuals=solution$residuals,
        linear.predictors=solution$linear_predictors,
        family=family,
        sp=smoothing_parameters,
        scale=1,
        sig2=1,
        method=criterion_method,
        smooth=smooths,
        converged=isTRUE(solution$converged) &&
            identical(result$optimization$convergence, 0L),
        edf=effective_df,
        df.residual=length(y) - effective_df,
        y=y,
        prior.weights=solution$prior_weights,
        deviance=sum(
            solution$prior_weights *
                (solution$residuals / solution$sigma)^2
        ),
        loglik=-sum(solution$prior_weights * (
            log(solution$sigma) +
                0.5 * (solution$residuals / solution$sigma)^2 +
                0.5 * log(2 * pi)
        )),
        reml=if (qncv) NULL else solution$criterion,
        gcv.ubre=if (qncv) stats::setNames(
            solution$criterion, 'QNCV'
        ) else NULL,
        qncv=if (qncv) solution$criterion else NULL,
        optimizer=result$optimization,
        distributional=list(
            sigma=solution$sigma,
            coefficient_ranges=ranges,
            inner_iterations=solution$iterations,
            inner_continuations=solution$continuations,
            inner_algorithm=solution$algorithm,
            inner_moment_workers=solution$moment_workers,
            gradient_norm=solution$gradient_norm,
            likelihood_hessian=solution$likelihood_hessian,
            evaluations=result$evaluations,
            score_evaluations=result$score_evaluations,
            stochastic_score_evaluations=
                result$stochastic_score_evaluations,
            warm_starts=result$warm_starts,
            cold_fallbacks=result$cold_fallbacks,
            best_restarts=result$best_restarts,
            best_comparisons=result$best_comparisons,
            best_switches=result$best_switches,
            score_plan=result$score_plan,
            stochastic_score_plan=result$stochastic_score_plan,
            efs_warmup=result$efs_warmup,
            outer_curvature=outer_curvature,
            qncv=if (qncv) list(
                minimum_determinant=solution$qncv$minimum_determinant,
                response_batch_size=solution$qncv$batch_size
            ) else NULL
        ),
        sparse=list(
            factor=solution$factor,
            dimension=sum(dimensions),
            effective_df=effective_df,
            penalty_trace=penalty_trace,
            control=c(
                control,
                list(
                    gradient=control$gradient_method,
                    crossprod_chunk_size=vapply(
                        assemblies, `[[`, integer(1),
                        'crossprod_chunk_size'
                    )
                )
            ),
            factor_class=class(solution$factor)[[1L]],
            factor_nonzeros=.cdr_factor_nonzeros(solution$factor),
            condition_indicator=.cdr_factor_condition_indicator(
                solution$factor,
                system=solution$system
            ),
            design_cache=design_cache[setdiff(
                names(design_cache), 'assemblies'
            )],
            crossprod_chunks=solution$chunks,
            observation_count=length(y)
        ),
        cdrgam=list(
            schema_version=1L,
            engine='sparse',
            backend='sparse',
            distributional=TRUE,
            parameter_names=names(assemblies),
            parameter_terms=term_info$parameter_terms,
            parametric_indices=unlist(Map(function(range, assembly) {
                range[seq_len(assembly$setup$nsdf)]
            }, ranges, assemblies), use.names=FALSE),
            formula=list(
                user=design$formula,
                normalized=design$normalized_formula,
                effective=design$effective_formula,
                mgcv=lapply(assemblies, function(assembly) {
                    assembly$setup$formula
                })
            ),
            preparation=list(parameters=parameter_preparation),
            scaling=NULL,
            identifiability=identifiability,
            term_labels=term_info$labels,
            terms=term_info$metadata,
            prediction=list(
                setups=lapply(assemblies, function(assembly) {
                    .cdr_prediction_setup(assembly$setup)
                }),
                random_effects=lapply(assemblies, `[[`, 'random_prediction'),
                coefficient_ranges=ranges
            ),
            rank=list(
                action='error', resolution='identified', regularization=0,
                tolerance=.rank_tolerance(NULL)
            ),
            solver=paste(
                if (qncv) {
                    'sparse Gaussian location-scale QNCV solver'
                } else 'sparse Gaussian location-scale LAML solver',
                if (qncv) {
                    paste(
                        '(streamed', control$inner_algorithm,
                        paste0(
                            .cdrgam_gaulss_inner_method(
                                control$inner_algorithm
                            ), ','
                        ),
                        'low-rank leave-out',
                        'updates, exact-score BFGS)'
                    )
                } else if (control$warmup %in% c('efs', 'stochastic')) {
                    paste(
                        '(streamed', control$inner_algorithm,
                        paste0(
                            .cdrgam_gaulss_inner_method(
                                control$inner_algorithm
                            ), ','
                        ),
                        if (identical(control$warmup, 'efs')) {
                            'extended Fellner-Schall'
                        } else 'matrix-free stochastic',
                        'warm-up, exact-score BFGS refinement)'
                    )
                } else {
                    paste(
                        '(streamed', control$inner_algorithm,
                        paste0(
                            .cdrgam_gaulss_inner_method(
                                control$inner_algorithm
                            ), ','
                        ),
                        'exact-score BFGS)'
                    )
                }
            )
        )
    )
    class(output) <- c(
        'cdrgam_distributional_sparse', 'cdrgam_sparse', 'cdrgam'
    )
    reporter$emit(
        1L,
        'fit complete',
        criterion=format(solution$criterion, digits=10),
        evaluations=result$evaluations,
        score_evaluations=result$score_evaluations,
        stochastic_score_evaluations=result$stochastic_score_evaluations,
        warm_starts=result$warm_starts,
        cold_fallbacks=result$cold_fallbacks,
        best_restarts=result$best_restarts,
        best_comparisons=result$best_comparisons,
        best_switches=result$best_switches,
        converged=output$converged
    )
    output
}

.cdrgam_distributional_sparse_lpmatrices <- function(
        object, impulses, responses, chunk_size
) {
    output <- list()
    for (parameter in object$cdrgam$parameter_names) {
        term_indices <- object$cdrgam$parameter_terms[[parameter]]
        range <- object$cdrgam$prediction$coefficient_ranges[[parameter]]
        shim <- object
        shim$coefficients <- object$coefficients[range]
        shim$cdrgam$preparation <-
            object$cdrgam$preparation$parameters[[parameter]]
        shim$cdrgam$scaling <- shim$cdrgam$preparation$scaling
        shim$cdrgam$terms <- object$cdrgam$terms[term_indices]
        shim$cdrgam$prediction <- list(
            setup=object$cdrgam$prediction$setups[[parameter]],
            random_effects=object$cdrgam$prediction$random_effects[[parameter]]
        )
        class(shim) <- c('cdrgam_sparse', 'cdrgam')
        X <- .predict_cdrgam_streams(
            shim,
            impulses=impulses,
            responses=responses,
            type='lpmatrix',
            chunk_size=chunk_size
        )
        ordinary <- .cdr_setup_lpmatrix(
            object$cdrgam$prediction$setups[[parameter]], responses
        )
        output[[parameter]] <- list(X=X, offset=ordinary$offset)
    }
    output
}

#' @param se_chunk_size Rows whose standard errors a sparse distributional fit
#'   solves together. Each block holds a dense solution with one column per
#'   row and one row per coefficient.
#' @rdname predict.cdrgam
#' @export
predict.cdrgam_distributional_sparse <- function(
        object,
        newdata=NULL,
        type=c('response', 'link', 'lpmatrix'),
        se.fit=FALSE,
        chunk_size=10000,
        unconditional=FALSE,
        se_chunk_size=2000L,
        ...
) {
    type <- match.arg(type)
    if (isTRUE(unconditional)) {
        stop('Smoothing-parameter covariance is unavailable')
    }
    if (is.null(newdata)) {
        if (identical(type, 'link')) return(object$linear.predictors)
        if (identical(type, 'response')) return(object$fitted.values)
        stop('Training lpmatrices are not retained by the sparse backend')
    }
    if (!is.list(newdata) ||
            !all(c('impulses', 'responses') %in% names(newdata))) {
        stop('newdata must contain impulse and response data frames')
    }
    matrices <- .cdrgam_distributional_sparse_lpmatrices(
        object, newdata$impulses, newdata$responses, chunk_size
    )
    if (identical(type, 'lpmatrix')) {
        return(lapply(matrices, `[[`, 'X'))
    }
    links <- matrix(
        NA_real_, nrow(newdata$responses), length(matrices),
        dimnames=list(NULL, names(matrices))
    )
    standard_errors <- links
    for (parameter in names(matrices)) {
        range <- object$cdrgam$prediction$coefficient_ranges[[parameter]]
        assembled <- matrices[[parameter]]
        X <- assembled$X
        links[, parameter] <- as.numeric(
            X %*% object$coefficients[range] + assembled$offset
        )
        if (isTRUE(se.fit)) {
            standard_errors[, parameter] <- .cdrgam_distributional_sparse_se(
                object$sparse$factor, X, range, length(object$coefficients),
                se_chunk_size
            )
        }
    }
    fit <- links
    if (identical(type, 'response')) {
        fit[, 'scale'] <- object$family$linfo[[2L]]$linkinv(links[, 'scale'])
        if (isTRUE(se.fit)) {
            standard_errors[, 'scale'] <- standard_errors[, 'scale'] *
                abs(object$family$linfo[[2L]]$mu.eta(links[, 'scale']))
        }
    }
    if (!isTRUE(se.fit)) return(fit)
    list(fit=fit, se.fit=standard_errors)
}

# Standard errors of one parameter's linear predictor, x' H^-1 x for each
# row x of X, whose columns are the coefficients in `range` of `total`. The
# rows are solved in blocks of `chunk_size`, so the dense solution never
# holds more than total x chunk_size values.
.cdrgam_distributional_sparse_se <- function(factor, X, range, total, chunk_size) {
    chunk_size <- max(1L, as.integer(chunk_size))
    output <- numeric(nrow(X))
    for (start in seq.int(1L, nrow(X), by=chunk_size)) {
        rows <- start:min(nrow(X), start + chunk_size - 1L)
        block <- X[rows, , drop=FALSE]
        rhs <- matrix(0, total, length(rows))
        rhs[range, ] <- as.matrix(Matrix::t(block))
        solved <- as.matrix(.cdr_factor_solve(factor, rhs))[range, , drop=FALSE]
        output[rows] <- sqrt(pmax(0, Matrix::rowSums(block * t(solved))))
    }
    output
}

#' @export
logLik.cdrgam_distributional_sparse <- function(object, ...) {
    value <- object$loglik
    attr(value, 'df') <- object$edf
    attr(value, 'nobs') <- length(object$y)
    class(value) <- 'logLik'
    value
}

# Whether summary() may form the dense p x p covariance of a sparse
# distributional fit. An explicit cdrgam.max_vcov_elements bounds p^2.
# Otherwise the summary holds about four dense p x p matrices, and they must
# fit in half of the available memory; without a memory reading, the bound
# is 2e8 elements.
.cdrgam_summary_vcov_allowed <- function(dimension) {
    limit <- getOption('cdrgam.max_vcov_elements')
    if (!is.null(limit)) return(dimension^2 <= limit)
    available <- .cdrgam_memory_availability()$available_bytes
    if (length(available) != 1L || !is.finite(available)) {
        return(dimension^2 <= 2e8)
    }
    4 * 8 * dimension^2 <= 0.5 * available
}

#' @export
summary.cdrgam_distributional_sparse <- function(
        object, dispersion=NULL, freq=FALSE, re.test=TRUE,
        all.coefficients=FALSE, ...
) {
    shim <- object
    dimension <- length(object$coefficients)
    if (!.cdrgam_summary_vcov_allowed(dimension)) {
        stop(
            'The summary covariance of ', dimension, ' coefficients needs ',
            'more memory than is available; set cdrgam.max_vcov_elements to ',
            'allow it or request selected inference with estimate_irf()'
        )
    }
    shim$Vp <- as.matrix(.cdr_factor_solve(
        object$sparse$factor, Matrix::Diagonal(dimension)
    ))
    shim$coefficient.edf <- diag(
        shim$Vp %*% as.matrix(object$distributional$likelihood_hessian)
    )
    class(shim) <- c('cdrgam_distributional_block', 'cdrgam_block', 'cdrgam')
    summary.cdrgam_distributional_block(
        shim,
        dispersion=dispersion,
        freq=freq,
        re.test=re.test,
        all.coefficients=all.coefficients,
        ...
    )
}

# Choose a starting point whose inner solve is accepted. When the first solve
# at `parameters` is rejected, try the best earlier accepted point, then
# heavier smoothing (larger log smoothing parameters), which strengthens the
# penalty and improves conditioning of the inner problem. Stop with every
# rejection reason when no candidate is accepted.
.cdrgam_gaulss_recover_start <- function(parameters, evaluate, upper,
        best_parameters=NULL, shifts=c(2, 4, 8), reporter=NULL) {
    accepted <- function(value) {
        !is.null(value$solution) && length(value$criterion) == 1L &&
            is.finite(value$criterion)
    }
    first <- evaluate(parameters)
    if (accepted(first)) return(parameters)
    reasons <- paste0('start: ', first$invalid_reason)
    candidates <- list()
    if (!is.null(best_parameters) &&
            length(best_parameters) == length(parameters) &&
            all(is.finite(best_parameters)) &&
            !identical(as.numeric(best_parameters), as.numeric(parameters))) {
        candidates[['best earlier point']] <- as.numeric(best_parameters)
    }
    for (shift in shifts) {
        candidates[[paste0('smoothing +', shift)]] <-
            pmin(parameters + shift, upper)
    }
    for (label in names(candidates)) {
        candidate <- candidates[[label]]
        value <- evaluate(candidate)
        ok <- accepted(value)
        if (!is.null(reporter)) reporter$emit(
            1L,
            'outer start recovery',
            candidate=label,
            accepted=ok
        )
        if (ok) return(candidate)
        reasons <- c(reasons, paste0(label, ': ', value$invalid_reason))
    }
    stop(
        'No starting smoothing parameters gave an accepted inner solve. ',
        paste(reasons, collapse=' | '),
        call.=FALSE
    )
}

# Returns tr(A^{-1} dH_k) for the gaulss likelihood Hessian directions without
# forming dH_k. Each dH_k has blocks X_l' diag(u_k) X_l, X_l' diag(v_k) X_s,
# and X_s' diag(w_k) X_s, so with Z = A^{-1}
#   tr(Z dH_k) = sum_i u_ki a_i + 2 v_ki c_i + w_ki s_i,
# where a_i = x_li' Z_ll x_li, c_i = x_li' Z_ls x_si, and s_i = x_si' Z_ss x_si.
# The row forms need Z only on each row chunk's column support. Columns used
# by several chunks are solved once and kept; the others are solved with
# their chunk, so the kernel needs about one solve per coefficient and one
# pass over the data for all directions. Returns NULL when the kept columns
# would exceed `cache_limit_bytes`.
.cdrgam_gaulss_likelihood_traces <- function(
        assemblies, solution, factor, coefficient_derivatives, b,
        cache_limit_bytes=NULL
) {
    dimensions <- vapply(assemblies, `[[`, integer(1), 'dimension')
    location_dimension <- dimensions[['location']]
    dimension <- sum(dimensions)
    coefficient_derivatives <- as.matrix(coefficient_derivatives)
    if (nrow(coefficient_derivatives) != dimension) {
        stop('Coefficient derivatives do not match the joint sparse system')
    }
    observation_count <- assemblies$location$observation_count
    chunk_size <- min(
        observation_count,
        assemblies$location$crossprod_chunk_size,
        assemblies$scale$crossprod_chunk_size
    )
    starts <- seq.int(1L, observation_count, by=chunk_size)
    chunk_rows <- function(start) {
        start:min(observation_count, start + chunk_size - 1L)
    }
    chunk_design <- function(rows) lapply(assemblies, function(assembly) {
        methods::as(
            .cdrgam_sparse_design_chunk(assembly, rows), 'CsparseMatrix'
        )
    })
    used_columns <- function(X) which(diff(X@p) > 0L)
    supports <- lapply(starts, function(start) {
        X <- chunk_design(chunk_rows(start))
        c(used_columns(X$location),
            location_dimension + used_columns(X$scale))
    })
    frequency <- tabulate(unlist(supports, use.names=FALSE), nbins=dimension)
    shared <- which(frequency > 1L)
    limit <- if (is.null(cache_limit_bytes)) {
        memory <- .cdrgam_memory_availability()
        if (is.finite(memory$available_bytes)) {
            0.25 * memory$available_bytes
        } else 2^31
    } else cache_limit_bytes
    if (8 * as.double(dimension) * length(shared) > limit) return(NULL)
    unit <- function(columns) Matrix::sparseMatrix(
        i=columns, j=seq_along(columns), x=1,
        dims=c(dimension, length(columns))
    )
    shared_inverse <- if (length(shared)) {
        as.matrix(.cdr_factor_solve(factor, unit(shared)))
    } else matrix(0, dimension, 0L)

    ranges <- list(
        location=seq_len(location_dimension),
        scale=location_dimension + seq_len(dimensions[['scale']])
    )
    location_directions <- coefficient_derivatives[
        ranges$location, , drop=FALSE
    ]
    scale_directions <- coefficient_derivatives[ranges$scale, , drop=FALSE]
    q <- exp(solution$linear_predictors[, 'scale'])
    sigma <- b + q
    residual <- solution$residuals
    weights <- solution$prior_weights
    traces <- numeric(ncol(coefficient_derivatives))
    for (index in seq_along(starts)) {
        rows <- chunk_rows(starts[[index]])
        support <- supports[[index]]
        if (!length(support)) next
        X <- chunk_design(rows)
        kept <- frequency[support] > 1L
        inverse <- matrix(0, length(support), length(support))
        if (any(kept)) {
            inverse[, kept] <- shared_inverse[
                support, match(support[kept], shared), drop=FALSE
            ]
        }
        if (any(!kept)) {
            inverse[, !kept] <- as.matrix(
                .cdr_factor_solve(factor, unit(support[!kept]))
            )[support, , drop=FALSE]
        }
        is_location <- support <= location_dimension
        X_location <- as.matrix(X$location[, support[is_location], drop=FALSE])
        X_scale <- as.matrix(X$scale[
            , support[!is_location] - location_dimension, drop=FALSE
        ])
        a <- rowSums(
            (X_location %*% inverse[is_location, is_location, drop=FALSE]) *
                X_location
        )
        c_form <- rowSums(
            (X_location %*% inverse[is_location, !is_location, drop=FALSE]) *
                X_scale
        )
        s <- rowSums(
            (X_scale %*% inverse[!is_location, !is_location, drop=FALSE]) *
                X_scale
        )
        d_location <- as.matrix(X$location %*% location_directions)
        d_scale <- as.matrix(X$scale %*% scale_directions)
        q_rows <- q[rows]
        sigma_rows <- sigma[rows]
        residual_rows <- residual[rows]
        weight_rows <- weights[rows]
        hessian_weights <- .cdrgam_gaulss_hessian_weights(
            residual_rows, q_rows, sigma_rows, weight_rows, .cdrgam_gaulss_laplace_form(solution)
        )
        location_scale_weight <- hessian_weights$location_scale
        cross_location_weight <- hessian_weights$cross_location
        cross_scale_weight <- hessian_weights$cross_scale
        scale_residual_weight <- hessian_weights$scale_residual
        scale_q_weight <- hessian_weights$scale_q
        # Per-row weights of the three blocks for every direction; a vector
        # times a matrix recycles down each column.
        location_weight <- location_scale_weight * d_scale
        cross_weight <- cross_location_weight * d_location +
            cross_scale_weight * d_scale
        scale_weight <- -scale_residual_weight * d_location +
            scale_q_weight * q_rows * d_scale
        traces <- traces + as.numeric(
            crossprod(a, location_weight) +
                2 * crossprod(c_form, cross_weight) +
                crossprod(s, scale_weight)
        )
    }
    attr(traces, 'kept_columns') <- length(shared)
    traces
}

# Names the inner coefficient method of a sparse gaulss algorithm for solver
# labels. The joint algorithm follows Fisher scoring with direct Newton steps
# on the observed Hessian; the others use Fisher scoring only.
.cdrgam_gaulss_inner_method <- function(algorithm) {
    if (identical(algorithm, 'joint')) {
        'Fisher scoring with Newton steps'
    } else 'Fisher scoring'
}

# The gaulss Laplace approximation of the REML criterion uses the penalized
# Hessian H = L + S of the negative log-likelihood at the inner mode. With
# `laplace_hessian = "observed"`, L is the observed information, as in mgcv.
# With "expected", L is the expected (Fisher) information
#   L_F = X_l' diag(w / sigma^2) X_l + X_s' diag(2 w q^2 / sigma^2) X_s,
# whose location-by-scale block is zero. L_F is positive semidefinite for
# every coefficient vector, so H_F is positive definite whenever the
# penalty covers the directions the data do not determine. The observed
# information is not: in such directions its residual-dependent terms can
# be negative, and the observed Laplace Hessian becomes indefinite.
#
# The inner mode is the same under both forms. Only log|H| in the criterion
# and the traces in its derivatives use H_F. The mode's sensitivity to the
# smoothing parameters, d beta / d rho_k = -H^-1 D_k beta, is an implicit
# derivative of the inner optimality condition, so it keeps the observed H.
.cdrgam_gaulss_laplace_form <- function(solution) {
    if (identical(solution$laplace_hessian, 'expected')) 'expected' else 'observed'
}

# The factor whose log-determinant and inverse enter the Laplace
# approximation: the expected-information factor when the solution has one,
# and otherwise the factor of the observed penalized Hessian.
.cdrgam_gaulss_laplace_factor <- function(solution) {
    if (!is.null(solution$laplace_factor)) solution$laplace_factor else {
        solution$factor
    }
}

# Adds the expected-information Laplace Hessian to an inner solution:
# `laplace_hessian`, `laplace_likelihood_hessian` (L_F), and
# `laplace_factor` (the factor of L_F + S). The observed `hessian` and
# `factor` are kept for the mode's sensitivities and for reporting.
.cdrgam_gaulss_laplace_expected <- function(
        assemblies, solution, b, workers=1L
) {
    q <- exp(solution$linear_predictors[, 'scale'])
    sigma <- b + q
    weights <- solution$prior_weights
    if (is.null(weights)) weights <- rep(1, length(q))
    moments <- .cdrgam_gaulss_sparse_moments(
        assemblies, solution$parameter_coefficients, sigma, q,
        solution$residuals, weights, include_observed=FALSE,
        workers=workers, blas_threads=1L
    )
    likelihood <- Matrix::bdiag(
        moments$information$location, moments$information$scale
    )
    hessian <- Matrix::forceSymmetric(likelihood + solution$penalty, uplo='U')
    factorization <- .cdrgam_gaulss_step_factor(
        hessian,
        assemblies$location$supernodal || assemblies$scale$supernodal
    )
    solution$laplace_hessian <- 'expected'
    solution$laplace_likelihood_hessian <- likelihood
    solution$laplace_factor <- factorization$factor
    solution$laplace_damping <- factorization$damping
    solution
}

# Per-row derivatives, with respect to the linear predictors, of the weights
# of the likelihood Hessian used by the Laplace approximation. With h_ab the
# weight of block (a, b) and subscripts l and s for location and scale:
#   location_scale = dh_ll/ds, cross_location = dh_ls/dl,
#   cross_scale = dh_ls/ds, scale_residual = -dh_ss/dl,
#   scale_q = (dh_ss/ds) / q;
# dh_ll/dl is zero in both forms. A coefficient change with predictor
# changes (d_l, d_s) changes the block weights by
#   ll: location_scale * d_s,
#   ls: cross_location * d_l + cross_scale * d_s,
#   ss: -scale_residual * d_l + scale_q * q * d_s.
# For the expected information h_ll = w / sigma^2, h_ls = 0, and
# h_ss = 2 w q^2 / sigma^2, which depend only on the scale predictor.
.cdrgam_gaulss_hessian_weights <- function(
        residual, q, sigma, weights, form='observed'
) {
    location_scale <- -2 * weights * q / sigma^3
    if (identical(form, 'expected')) {
        zero <- numeric(length(q))
        return(list(
            location_scale=location_scale,
            cross_location=zero,
            cross_scale=zero,
            scale_residual=zero,
            scale_q=4 * weights * (sigma - q) * q / sigma^3
        ))
    }
    list(
        location_scale=location_scale,
        cross_location=location_scale,
        cross_scale=2 * weights * (
            q * residual / sigma^3 - 3 * q^2 * residual / sigma^4
        ),
        scale_residual=weights * (
            -2 * q * residual / sigma^3 + 6 * q^2 * residual / sigma^4
        ),
        scale_q=weights * (
            1 / sigma - 3 * q / sigma^2 - residual^2 / sigma^3 +
                2 * q^2 / sigma^3 + 9 * q * residual^2 / sigma^4 -
                12 * q^2 * residual^2 / sigma^5
        )
    )
}

# Partial derivatives of the Laplace likelihood Hessian weight h_ab with
# respect to the predictors in `with`, for the block (a, b) named by
# `block`; labels are "location" and "scale". The observed weights are
# partial derivatives of the negative log-likelihood (see
# `.cdrgam_gaulss_row_derivative()`). The expected weights depend only on
# the scale predictor, through sigma = b + q:
#   d^n/ds^n (w / sigma^2) = w * sum_k S(n, k) (sigma^-2)^(k) q^k,
#   d/ds (2 w q^2 / sigma^2) = 4 w b q^2 / sigma^3,
#   d^2/ds^2 (2 w q^2 / sigma^2) = 8 w b q^2 / sigma^3 - 12 w b q^3 / sigma^4.
.cdrgam_gaulss_laplace_row_derivative <- function(
        block, with, residual, q, b, weights, form='observed'
) {
    labels <- c(block, with)
    if (!identical(form, 'expected')) {
        return(.cdrgam_gaulss_row_derivative(
            sum(labels == 'location'), sum(labels == 'scale'),
            residual, q, b, weights
        ))
    }
    zero <- numeric(length(q))
    if (any(with == 'location')) return(zero)
    n <- length(with)
    if (all(block == 'location')) {
        return(.cdrgam_gaulss_row_derivative(2L, n, residual, q, b, weights))
    }
    if (!all(block == 'scale')) return(zero)
    sigma <- b + q
    switch(as.character(n),
        '0'=2 * weights * q^2 / sigma^2,
        '1'=4 * weights * b * q^2 / sigma^3,
        '2'=8 * weights * b * q^2 / sigma^3 - 12 * weights * b * q^3 / sigma^4,
        stop('Expected-information weight derivatives are implemented to ',
            'second order')
    )
}

# Partial derivatives of the gaulss negative log-likelihood per observation,
#   f(mu, eta) = w * (log(sigma) + r^2 / (2 * sigma^2)),
#   r = y - mu, sigma = b + exp(eta),
# with `m` derivatives in mu and `n` in eta. Every eta derivative of sigma is
# q = exp(eta), so the eta derivatives of h(sigma) are
#   sum_k S(n, k) h^(k)(sigma) q^k
# with S the Stirling numbers of the second kind. The mu derivatives of
# r^2 / 2 are -r, 1, and then 0.
.cdrgam_gaulss_row_derivative <- function(m, n, residual, q, b, weights) {
    sigma <- b + q
    stirling <- list(1, c(1, 1), c(1, 3, 1), c(1, 7, 6, 1))
    composed <- function(derivative) {
        if (n == 0L) return(derivative(0L))
        Reduce(`+`, lapply(seq_len(n), function(k) {
            stirling[[n]][[k]] * derivative(k) * q^k
        }))
    }
    log_sigma <- function(k) {
        if (k == 0L) log(sigma) else (-1)^(k - 1L) * factorial(k - 1L) / sigma^k
    }
    inverse_square <- function(k) {
        (-1)^k * factorial(k + 1L) / sigma^(k + 2L)
    }
    residual_factor <- switch(
        as.character(m), '0'=residual^2 / 2, '1'=-residual, '2'=1, 0
    )
    value <- residual_factor * composed(inverse_square)
    if (m == 0L) value <- value + composed(log_sigma)
    weights * value
}

# The exact Hessian of the -2 LAML criterion
#   V(rho) = -2 l(beta) + beta' S beta + log|H| - log|S|_+
# with respect to log smoothing parameters rho, for a gaulss solution at
# smoothing parameters `sp`. This dense reference forms full design and
# inverse matrices, so it is for small problems and tests. With
# D_k = lambda_k S_k, Z = H^-1, beta_k = -Z D_k beta, and L(v) the change of
# the likelihood Hessian along a coefficient change v,
#   dH_k = D_k + L(beta_k),
#   beta_jk = -Z (dH_j beta_k + D_k beta_j + delta_jk D_k beta),
#   d2H_jk = delta_jk D_k + L(beta_jk) + L2(beta_j, beta_k),
#   V_jk = delta_jk beta' D_k beta + 2 beta_j' D_k beta
#        + tr(Z d2H_jk) - tr(Z dH_j Z dH_k) - P_jk,
# where L2 is the second-order change of the likelihood Hessian and P the
# Hessian of log|S|_+.
.cdrgam_gaulss_outer_hessian_reference <- function(
        assemblies, solution, sp, family
) {
    b <- .cdrgam_gaulss_b(family)
    dimensions <- vapply(assemblies, `[[`, integer(1), 'dimension')
    ranges <- split(seq_len(sum(dimensions)), rep(names(dimensions), dimensions))
    rows <- seq_len(assemblies$location$observation_count)
    designs <- lapply(assemblies, function(assembly) {
        as.matrix(.cdrgam_sparse_design_chunk(assembly, rows))
    })
    residual <- solution$residuals
    q <- exp(solution$linear_predictors[, 'scale'])
    weights <- solution$prior_weights
    derivative <- function(m, n) {
        .cdrgam_gaulss_row_derivative(m, n, residual, q, b, weights)
    }
    parameters <- c('location', 'scale')
    # Row weights of a likelihood Hessian whose (a, b) block has per-row
    # weight `weight(a, b)`, assembled as a dense joint matrix.
    assemble <- function(weight) {
        blocks <- lapply(parameters, function(a) lapply(parameters, function(c) {
            crossprod(designs[[a]], weight(a, c) * designs[[c]])
        }))
        rbind(
            cbind(blocks[[1L]][[1L]], blocks[[1L]][[2L]]),
            cbind(blocks[[2L]][[1L]], blocks[[2L]][[2L]])
        )
    }
    order <- function(...) {
        labels <- c(...)
        c(sum(labels == 'location'), sum(labels == 'scale'))
    }
    row_derivative <- function(...) {
        counts <- order(...)
        derivative(counts[[1L]], counts[[2L]])
    }
    predictor_change <- function(v) lapply(stats::setNames(parameters,
        parameters), function(a) as.numeric(designs[[a]] %*% v[ranges[[a]]]))
    first_change <- function(v) {
        change <- predictor_change(v)
        assemble(function(a, c) {
            row_derivative(a, c, 'location') * change$location +
                row_derivative(a, c, 'scale') * change$scale
        })
    }
    second_change <- function(u, v) {
        left <- predictor_change(u)
        right <- predictor_change(v)
        assemble(function(a, c) {
            total <- 0
            for (d in parameters) for (e in parameters) {
                total <- total + row_derivative(a, c, d, e) *
                    left[[d]] * right[[e]]
            }
            total
        })
    }
    counts <- vapply(assemblies, function(assembly) {
        length(assembly$penalty_components)
    }, integer(1))
    tasks <- unlist(lapply(names(assemblies), function(parameter) {
        lapply(seq_len(counts[[parameter]]), function(index) {
            list(parameter=parameter, index=index)
        })
    }), recursive=FALSE)
    count <- length(tasks)
    penalties <- lapply(seq_len(count), function(k) {
        as.matrix(.cdrgam_distributional_global_penalty(
            assemblies, ranges, tasks[[k]]$parameter, tasks[[k]]$index, sp[[k]]
        ))
    })
    likelihood <- assemble(function(a, c) row_derivative(a, c))
    hessian <- likelihood + Reduce(`+`, penalties)
    inverse <- solve(hessian)
    beta <- solution$coefficients
    betas <- lapply(penalties, function(D) -as.numeric(inverse %*% (D %*% beta)))
    first <- lapply(seq_len(count), function(k) {
        penalties[[k]] + first_change(betas[[k]])
    })
    products <- lapply(first, function(dH) inverse %*% dH)
    penalty_hessian <- matrix(0, count, count)
    offset <- 0L
    for (parameter in names(assemblies)) {
        indices <- offset + seq_len(counts[[parameter]])
        penalty_hessian[indices, indices] <- .sparse_penalty_logdet_derivatives(
            assemblies[[parameter]]$blocks, sp[indices], counts[[parameter]]
        )$hessian
        offset <- offset + counts[[parameter]]
    }
    output <- matrix(0, count, count)
    for (j in seq_len(count)) for (k in seq_len(j)) {
        diagonal <- j == k
        beta_jk <- -as.numeric(inverse %*% (
            first[[j]] %*% betas[[k]] + penalties[[k]] %*% betas[[j]] +
                (if (diagonal) penalties[[k]] %*% beta else 0)
        ))
        second <- first_change(beta_jk) + second_change(betas[[j]], betas[[k]])
        if (diagonal) second <- second + penalties[[k]]
        value <- (if (diagonal) sum(beta * (penalties[[k]] %*% beta)) else 0) +
            2 * sum(betas[[j]] * (penalties[[k]] %*% beta)) +
            sum(inverse * second) - sum(products[[j]] * t(products[[k]])) -
            penalty_hessian[j, k]
        output[j, k] <- output[k, j] <- value
    }
    output
}

# Returns the p x K matrix whose column j is L(v_j) u, the change of the
# observed gaulss likelihood Hessian along the coefficient change v_j (column
# j of `coefficient_directions`) applied to the vector u, without forming
# L(v_j). One pass over the data serves all K directions.
.cdrgam_gaulss_observed_direction_products <- function(
        assemblies, solution, coefficient_directions, vector, b
) {
    coefficient_directions <- as.matrix(coefficient_directions)
    dimensions <- vapply(assemblies, `[[`, integer(1), 'dimension')
    ranges <- split(seq_len(sum(dimensions)), rep(names(dimensions), dimensions))
    q <- exp(solution$linear_predictors[, 'scale'])
    sigma <- b + q
    residual <- solution$residuals
    weights <- solution$prior_weights
    if (is.null(weights)) weights <- rep(1, length(q))
    output <- matrix(0, sum(dimensions), ncol(coefficient_directions))
    chunk_size <- min(
        assemblies$location$crossprod_chunk_size,
        assemblies$scale$crossprod_chunk_size
    )
    for (start in seq.int(1L, length(residual), by=chunk_size)) {
        rows <- start:min(length(residual), start + chunk_size - 1L)
        X_location <- .cdrgam_sparse_design_chunk(assemblies$location, rows)
        X_scale <- .cdrgam_sparse_design_chunk(assemblies$scale, rows)
        d_location <- as.matrix(X_location %*%
            coefficient_directions[ranges$location, , drop=FALSE])
        d_scale <- as.matrix(X_scale %*%
            coefficient_directions[ranges$scale, , drop=FALSE])
        u_location <- as.numeric(X_location %*% vector[ranges$location])
        u_scale <- as.numeric(X_scale %*% vector[ranges$scale])
        w <- .cdrgam_gaulss_hessian_weights(
            residual[rows], q[rows], sigma[rows], weights[rows], 'observed'
        )
        location_weight <- w$location_scale * d_scale
        cross_weight <- w$cross_location * d_location +
            w$cross_scale * d_scale
        scale_weight <- -w$scale_residual * d_location +
            w$scale_q * q[rows] * d_scale
        output[ranges$location, ] <- output[ranges$location, ] +
            as.matrix(Matrix::crossprod(
                X_location, location_weight * u_location + cross_weight * u_scale
            ))
        output[ranges$scale, ] <- output[ranges$scale, ] +
            as.matrix(Matrix::crossprod(
                X_scale, cross_weight * u_location + scale_weight * u_scale
            ))
    }
    output
}

# The exact Hessian of the -2 LAML criterion of a gaulss solution, as
# `.cdrgam_gaulss_outer_hessian_reference()` defines it, without dense
# designs. It forms the dense inverse Z = H^-1, which needs 8 p^2 bytes.
#   - The third- and fourth-order terms tr(Z L(v)) and tr(Z L2(u, v)) are
#     sums over rows of the likelihood derivatives times the row leverages
#     x_a' Z_ab x_b, so each costs O(n) once the leverages are known.
#   - tr(Z L(beta_jk)) needs no second coefficient derivatives:
#     it is t' beta_jk = -(Z t)' (dH_j beta_k + D_k beta_j + delta_jk D_k beta)
#     for the fixed vector t with t' v = tr(Z L(v)).
#   - tr(Z dH_j Z dH_k) = sum((Z dH_j) * t(Z dH_k)) is accumulated over row
#     blocks R as sum((Z[R, ] dH_j) * (dH_k[R, ] Z)), so no dense p x p
#     product is stored. Blocks are spread over `workers` forked processes.
.cdrgam_gaulss_outer_hessian <- function(
        assemblies, solution, sp, family, workers=1L, block_rows=128L,
        row_chunk=2048L, trace_method=c('auto', 'dense', 'blocked'),
        memory_bytes=NULL, blas_threads=workers, device=NULL
) {
    b <- .cdrgam_gaulss_b(family)
    dimensions <- vapply(assemblies, `[[`, integer(1), 'dimension')
    p <- sum(dimensions)
    ranges <- split(seq_len(p), rep(names(dimensions), dimensions))
    parameters <- c('location', 'scale')
    observations <- assemblies$location$observation_count
    counts <- vapply(assemblies, function(assembly) {
        length(assembly$penalty_components)
    }, integer(1))
    tasks <- unlist(lapply(names(assemblies), function(parameter) {
        lapply(seq_len(counts[[parameter]]), function(index) {
            list(parameter=parameter, index=index)
        })
    }), recursive=FALSE)
    count <- length(tasks)
    penalties <- lapply(seq_len(count), function(k) {
        methods::as(.cdrgam_distributional_global_penalty(
            assemblies, ranges, tasks[[k]]$parameter, tasks[[k]]$index,
            sp[[k]]
        ), 'generalMatrix')
    })
    beta <- solution$coefficients
    clock <- proc.time()[['elapsed']]
    timings <- numeric()
    lap <- function(stage) {
        now <- proc.time()[['elapsed']]
        timings[[stage]] <<- now - clock
        clock <<- now
    }
    inverse <- as.matrix(Matrix::solve(solution$factor, Matrix::Diagonal(p)))
    inverse <- (inverse + t(inverse)) / 2
    # With expected information, the traces use Z_F = H_F^-1 and the mode's
    # sensitivities keep Z = H^-1 of the observed Hessian (see
    # `.cdrgam_gaulss_laplace_expected()`); otherwise both are Z.
    form <- .cdrgam_gaulss_laplace_form(solution)
    laplace_inverse <- if (identical(form, 'expected')) {
        value <- as.matrix(Matrix::solve(
            .cdrgam_gaulss_laplace_factor(solution), Matrix::Diagonal(p)
        ))
        (value + t(value)) / 2
    } else inverse
    penalty_beta <- sapply(penalties, function(D) as.numeric(D %*% beta))
    betas <- -inverse %*% penalty_beta
    lap('inverse')
    residual <- solution$residuals
    q <- exp(solution$linear_predictors[, 'scale'])
    weights <- solution$prior_weights
    derivative <- function(rows, ...) {
        labels <- c(...)
        .cdrgam_gaulss_laplace_row_derivative(
            labels[1:2], labels[-(1:2)],
            residual[rows], q[rows], b, weights[rows], form
        )
    }
    pairs <- list(c('location', 'location'), c('location', 'scale'),
        c('scale', 'scale'))
    multiplicity <- c(1, 2, 1)
    # Per row: g_c = sum_ab m_ab lev_ab f_abc and g_cd likewise, so that
    # tr(Z L(v)) = sum_i sum_c g_c dEta_c(v) and
    # tr(Z L2(u, v)) = sum_i sum_cd g_cd dEta_c(u) dEta_d(v).
    chunk_terms <- function(rows) {
        X <- lapply(stats::setNames(parameters, parameters), function(a) {
            .cdrgam_sparse_design_chunk(assemblies[[a]], rows)
        })
        changes <- lapply(X, function(design) NULL)
        for (a in parameters) {
            changes[[a]] <- as.matrix(X[[a]] %*% betas[ranges[[a]], ,
                drop=FALSE])
        }
        first <- list(location=0, scale=0)
        second <- list(ll=0, ls=0, ss=0)
        for (index in seq_along(pairs)) {
            pair <- pairs[[index]]
            left <- as.matrix(X[[pair[[1L]]]] %*%
                laplace_inverse[ranges[[pair[[1L]]]], ranges[[pair[[2L]]]]])
            scaled <- multiplicity[[index]] *
                rowSums(left * as.matrix(X[[pair[[2L]]]]))
            for (c in parameters) {
                first[[c]] <- first[[c]] + scaled * derivative(rows, pair, c)
            }
            second$ll <- second$ll +
                scaled * derivative(rows, pair, 'location', 'location')
            second$ls <- second$ls +
                scaled * derivative(rows, pair, 'location', 'scale')
            second$ss <- second$ss +
                scaled * derivative(rows, pair, 'scale', 'scale')
        }
        trace <- numeric(p)
        for (a in parameters) {
            trace[ranges[[a]]] <- as.numeric(Matrix::crossprod(X[[a]], first[[a]]))
        }
        list(rows=rows, changes=changes, second=second, trace=trace)
    }
    chunks <- split(seq_len(observations),
        ceiling(seq_len(observations) / row_chunk))
    chunk_workers <- max(1L, min(as.integer(workers), length(chunks)))
    results <- if (chunk_workers > 1L && .Platform$OS.type != 'windows') {
        parallel::mclapply(chunks, function(rows) {
            .cdrgam_with_blas_threads(1L, chunk_terms(rows))
        }, mc.cores=chunk_workers)
    } else lapply(chunks, chunk_terms)
    failed <- vapply(results, function(result) !is.list(result), logical(1))
    if (any(failed)) {
        stop('Outer Hessian row chunk failed: ',
            paste(as.character(results[failed][[1L]]), collapse=' '))
    }
    second_weight <- lapply(c(ll='ll', ls='ls', ss='ss'), function(name) {
        unlist(lapply(results, function(result) result$second[[name]]),
            use.names=FALSE)
    })
    changes <- lapply(stats::setNames(parameters, parameters), function(a) {
        do.call(rbind, lapply(results, function(result) result$changes[[a]]))
    })
    trace_vector <- Reduce(`+`, lapply(results, `[[`, 'trace'))
    rm(results)
    lap('row_terms')
    adjoint <- as.numeric(inverse %*% trace_vector)
    likelihood <- .cdrgam_gaulss_sparse_hessian_directions(
        assemblies, solution, betas, b, workers=workers
    )
    first <- lapply(seq_len(count), function(k) {
        Matrix::forceSymmetric(penalties[[k]] + likelihood[[k]], uplo='U')
    })
    rm(likelihood)
    lap('likelihood_directions')
    # tr(Z_F L_F(beta_jk)) needs dH_j adjoint with the observed dH_j, which
    # under expected information is D_j adjoint plus a matrix-free product.
    first_adjoint <- if (identical(form, 'expected')) {
        sapply(penalties, function(D) as.numeric(D %*% adjoint)) +
            .cdrgam_gaulss_observed_direction_products(
                assemblies, solution, betas, adjoint, b
            )
    } else sapply(first, function(dH) as.numeric(dH %*% adjoint))
    penalty_adjoint <- sapply(penalties, function(D) as.numeric(D %*% adjoint))
    # tr(Z dH_j Z dH_k). The dense path forms every G_j = Z dH_j with BLAS
    # and takes the traces as products of the vectorized G_j with a few
    # transposed G_k' at a time, formed from the stored G_k; it needs
    # 8 p^2 (K + chunk + 2) bytes beyond its inputs. Storing every G_k' as
    # well doubled this: on a 5,042-coefficient system with 192 smoothing
    # parameters the Hessian then peaked at 145 GB. The blocked path
    # accumulates sum((Z[R, ] dH_j) * (dH_k[R, ] Z)) over row blocks R in
    # less memory. Availability is measured here, after the likelihood
    # directions are held, unless `memory_bytes` is given.
    trace_method <- match.arg(trace_method, c('auto', 'dense', 'blocked'))
    trace_chunk <- min(count, 8L)
    dense_bytes <- 8 * p^2 * (count + trace_chunk + 2)
    if (identical(trace_method, 'auto')) {
        if (is.null(memory_bytes)) {
            memory_bytes <- .cdrgam_memory_availability()$available_bytes
        }
        trace_method <- if (is.finite(memory_bytes) &&
                dense_bytes <= 0.5 * memory_bytes) 'dense' else 'blocked'
    }
    # The dense CPU path is faster than the CUDA kernel whenever it fits in
    # memory: at 7,002 coefficients and 24 smoothing parameters the dense
    # traces took 93 s on 8 cores and the CUDA traces about 450 s on an
    # A100. CUDA replaces only the blocked path, unless requested
    # explicitly. On CUDA the traces cost about 4 nnz(dH) p per matrix for
    # the blocks and 2 K^2 p^2 for their Gram, and need Z and one block pair
    # on the device.
    requested_device <- if (is.null(device)) .cdr_device_option() else device
    if (identical(trace_method, 'blocked') ||
            identical(requested_device, 'cuda')) {
        nonzeros <- sum(vapply(first, function(dH) {
            length(methods::as(methods::as(dH, 'generalMatrix'),
                'CsparseMatrix')@x)
        }, numeric(1)))
        trace_flops <- 4 * nonzeros * p + 2 * count^2 * p^2
        trace_device <- .cdr_device_select(
            trace_flops, 8 * p^2 + 2 * count * 16 * p * 8 +
                .cdr_torch_sparse_bytes(max(nonzeros / count)),
            device=device, stage='outer_hessian_traces'
        )
        if (identical(trace_device, 'cuda')) trace_method <- 'cuda'
    }
    pair_traces <- if (identical(trace_method, 'cuda')) {
        free <- .cdr_cuda_free_bytes()
        if (!is.finite(free)) free <- 0
        .cdr_pair_traces_cuda(
            laplace_inverse, first, budget_bytes=0.85 * free
        )$traces
    } else if (identical(trace_method, 'dense')) {
        .cdrgam_with_blas_threads(blas_threads, {
            products <- matrix(0, p * p, count)
            for (k in seq_len(count)) {
                products[, k] <- laplace_inverse %*% as.matrix(first[[k]])
            }
            traces <- matrix(0, count, count)
            for (columns in split(seq_len(count),
                    ceiling(seq_len(count) / trace_chunk))) {
                transposed <- vapply(columns, function(k) {
                    as.numeric(t(matrix(products[, k], p, p)))
                }, numeric(p * p))
                traces[, columns] <- crossprod(products, transposed)
            }
            rm(products, transposed)
            (traces + t(traces)) / 2
        })
    } else {
        first <- lapply(first, function(dH) methods::as(dH, 'generalMatrix'))
        blocks <- split(seq_len(p), ceiling(seq_len(p) / block_rows))
        block_gram <- function(block) {
            left <- lapply(first, function(dH) {
                as.matrix(laplace_inverse[block, , drop=FALSE] %*% dH)
            })
            right <- lapply(first, function(dH) {
                as.matrix(dH[block, , drop=FALSE] %*% laplace_inverse)
            })
            crossprod(
                sapply(left, as.numeric), sapply(right, as.numeric)
            )
        }
        # Each block holds 2 K dense block_rows x p products and their
        # vectorized copies. On a 2,522-coefficient system with 96 smoothing
        # parameters, 8 workers raised the job's memory by 22 GB against the
        # 3 GB those blocks need, so the workers are planned from measured
        # memory like the likelihood directions.
        trace_plan <- .cdrgam_memory_parallel_plan(
            workers, length(blocks), workers=workers,
            per_worker_bytes=4 * 8 * as.double(count) * block_rows * p,
            fork_fraction=0.25, label='gaulss_hessian_traces'
        )
        trace_workers <- trace_plan$workers
        groups <- split(seq_along(blocks), rep_len(seq_len(trace_workers),
            length(blocks)))
        run_group <- function(group) {
            .cdrgam_with_blas_threads(
                1L, Reduce(`+`, lapply(blocks[group], block_gram))
            )
        }
        parts <- if (trace_workers > 1L && .Platform$OS.type != 'windows') {
            .cdrgam_forked_lapply(groups, run_group, mc.cores=trace_workers,
                mc.preschedule=FALSE, label='gaulss_hessian_traces')
        } else lapply(groups, run_group)
        failed <- vapply(parts, function(part) !is.matrix(part), logical(1))
        if (any(failed)) {
            stop('Outer Hessian trace block failed: ',
                paste(vapply(parts[failed], function(part) {
                    paste(as.character(part), collapse=' ')
                }, character(1)), collapse='; '))
        }
        traces <- Reduce(`+`, parts)
        (traces + t(traces)) / 2
    }
    lap('pair_traces')
    penalty_hessian <- matrix(0, count, count)
    offset <- 0L
    for (parameter in names(assemblies)) {
        indices <- offset + seq_len(counts[[parameter]])
        penalty_hessian[indices, indices] <-
            .sparse_penalty_logdet_derivatives(
                assemblies[[parameter]]$blocks, sp[indices],
                counts[[parameter]]
            )$hessian
        offset <- offset + counts[[parameter]]
    }
    # tr(Z D) from the nonzeros of D, without a sparse-by-dense product.
    penalty_traces <- vapply(penalties, function(D) {
        D <- methods::as(D, 'CsparseMatrix')
        columns <- rep.int(seq_len(ncol(D)), diff(D@p))
        sum(D@x * laplace_inverse[cbind(D@i + 1L, columns)])
    }, numeric(1))
    penalty_quadratic <- colSums(penalty_beta * beta)
    cross_quadratic <- crossprod(betas, penalty_beta)
    output <- matrix(0, count, count)
    for (j in seq_len(count)) for (k in seq_len(j)) {
        diagonal <- j == k
        coupled <- -(sum(first_adjoint[, j] * betas[, k]) +
            sum(penalty_adjoint[, k] * betas[, j]) +
            (if (diagonal) sum(penalty_adjoint[, k] * beta) else 0))
        second_order <- sum(
            second_weight$ll * changes$location[, j] * changes$location[, k] +
                second_weight$ls * (changes$location[, j] * changes$scale[, k] +
                    changes$scale[, j] * changes$location[, k]) +
                second_weight$ss * changes$scale[, j] * changes$scale[, k]
        )
        value <- (if (diagonal) penalty_quadratic[[k]] + penalty_traces[[k]]
                else 0) +
            2 * cross_quadratic[j, k] + coupled + second_order -
            pair_traces[j, k] - penalty_hessian[j, k]
        output[j, k] <- output[k, j] <- value
    }
    lap('assembly')
    attr(output, 'trace_method') <- trace_method
    attr(output, 'timings') <- timings
    output
}

# Continues the smoothing-parameter optimization from the BFGS endpoint with
# safeguarded Newton steps on the exact outer Hessian, so a fit that met the
# relative gradient rule in a flat valley or near a saddle still reaches an
# optimum. `curvature_at(log_sp)` evaluates the fit at `log_sp` and returns
# its exact `gradient`, `hessian`, `evaluation`, and curvature summary, or
# NULL; the endpoint `curvature` is reused for the first step. Each step
# uses the Hessian with eigenvalues replaced by their absolute values, so
# negative curvature still gives a descent direction, and follows the most
# negative eigenvector when the gradient is negligible. Parameters on a
# boundary or with negligible curvature stay fixed. The refinement stops
# when the predicted decrease is below the threshold at which the fit
# diagnostics report a stopped optimizer, max(0.1, relative tolerance times
# the criterion), and the free Hessian is positive definite, or after
# `max_steps` steps. The returned curvature is computed at the final point.
.cdrgam_gaulss_newton_polish <- function(
        evaluate, curvature, optimization, bounds, control, curvature_at,
        reporter=NULL, max_steps=10L
) {
    if (isTRUE(optimization$newton_polished)) {
        return(list(accepted=FALSE, record=list(status='already_polished')))
    }
    log_sp <- as.numeric(optimization$par)
    gradient <- as.numeric(optimization$gradient)
    if (!length(log_sp) || length(gradient) != length(log_sp) ||
            is.null(curvature$hessian)) {
        return(list(accepted=FALSE, record=list(status='not_applicable')))
    }
    rtol <- control$optimizer_relative_tolerance
    tolerance <- if (is.null(rtol)) 0.1 else {
        max(0.1, rtol * abs(optimization$value))
    }
    lower <- rep_len(as.numeric(bounds$lower), length(log_sp))
    upper <- rep_len(as.numeric(bounds$upper), length(log_sp))
    # The latest curvature, keyed by its log smoothing parameters, so the
    # endpoint Hessian and the Hessian at the final point are not recomputed.
    latest <- list(
        log_sp=log_sp,
        value=list(gradient=gradient, hessian=unname(curvature$hessian),
            curvature=curvature, evaluation=NULL)
    )
    local_curvature <- function(parameters) {
        if (!identical(as.numeric(parameters), latest$log_sp)) {
            computed <- curvature_at(parameters)
            if (is.null(computed)) return(NULL)
            latest <<- list(log_sp=as.numeric(parameters), value=computed)
        }
        latest$value
    }
    refinement <- .sparse_newton_refinement(
        objective=function(parameters) evaluate(parameters)$criterion,
        curvature=local_curvature,
        log_sp=log_sp,
        value=optimization$value,
        lower=lower,
        upper=upper,
        boundary=function(hessian, log_sp) .sparse_outer_hessian_boundary(
            hessian, log_sp, curvature_tolerance=0.05, log_sp_threshold=8
        ),
        max_steps=max_steps,
        tolerance=tolerance,
        reporter=reporter
    )
    record <- list(
        status=refinement$status,
        improved=refinement$improved,
        steps=length(refinement$steps),
        tolerance=tolerance,
        criterion_before=optimization$value,
        criterion_after=refinement$value,
        hessian_point='final'
    )
    if (!refinement$improved) return(list(accepted=FALSE, record=record))
    final <- local_curvature(refinement$log_sp)
    evaluation <- if (is.null(final)) NULL else final$evaluation
    if (is.null(evaluation) || is.null(evaluation$solution) ||
            !(evaluation$criterion < optimization$value)) {
        record$status <- 'rejected_on_reevaluation'
        return(list(accepted=FALSE, record=record))
    }
    updated <- optimization
    updated$newton_polished <- TRUE
    updated$par <- refinement$log_sp
    updated$value <- evaluation$criterion
    updated$gradient <- as.numeric(evaluation$score)
    projected <- updated$gradient
    projected[updated$par <= lower + 1e-10 & projected > 0] <- 0
    projected[updated$par >= upper - 1e-10 & projected < 0] <- 0
    updated$projected_gradient <- projected
    if (is.numeric(updated$gradient_tolerance) &&
            max(abs(projected)) <= updated$gradient_tolerance &&
            !identical(updated$convergence, 0L)) {
        updated$convergence <- 0L
        updated$message <- paste0(
            updated$message, '; Newton refinement reached the outer tolerance'
        )
    }
    record$criterion_after <- evaluation$criterion
    record$step_max <- max(abs(updated$par - log_sp))
    if (!is.null(reporter)) reporter$emit(
        1L, event='Newton refinement finished',
        status=refinement$status,
        steps=length(refinement$steps),
        decrease=format(optimization$value - evaluation$criterion, digits=5),
        predicted_decrease=format(final$curvature$predicted_decrease, digits=5)
    )
    list(accepted=TRUE, evaluation=evaluation, optimization=updated,
        curvature=final$curvature, record=record)
}

# The exact outer Hessian at the reported REML optimum of a sparse gaulss
# fit, with the curvature summary that Gaussian sparse fits record:
# positive definiteness over the smoothing parameters not at a boundary, the
# Newton step's predicted decrease of the -2 REML criterion, and directions
# of negative curvature. `control$outer_hessian` is `auto`, which skips the
# Hessian when its dense inverse and trace blocks would need more than half
# of the available memory, `always`, or `never`.
.cdrgam_gaulss_outer_curvature <- function(
        assemblies, solution, family, optimization, control, reporter=NULL,
        memory_bytes=NULL, block_rows=128L
) {
    requested <- control$outer_hessian
    if (is.null(requested)) requested <- 'auto'
    if (identical(requested, 'never')) return(list(status='not_requested'))
    p <- sum(vapply(assemblies, `[[`, integer(1), 'dimension'))
    count <- sum(vapply(assemblies, function(assembly) {
        length(assembly$penalty_components)
    }, integer(1)))
    workers <- max(1L, as.integer(control$cores))
    # The least memory the Hessian needs: two dense inverses, the K
    # likelihood-direction matrices it holds (up to 6 p^2 bytes each), and
    # one blocked-trace worker's blocks. The dense traces and more workers
    # are used only when more memory is available. The
    # earlier estimate counted one inverse and the working blocks alone,
    # 15 GB on a 5,042-coefficient system with 192 smoothing parameters
    # whose Hessian took 145 GB.
    required_bytes <- 2 * 8 * p^2 + 6 * p^2 * count +
        4 * 8 * count * block_rows * p
    if (is.null(memory_bytes)) {
        memory_bytes <- .cdrgam_memory_availability()$available_bytes
    }
    if (identical(requested, 'auto') && length(memory_bytes) == 1L &&
            is.finite(memory_bytes) && required_bytes > 0.75 * memory_bytes) {
        return(list(status='skipped_memory', required_bytes=required_bytes,
            available_bytes=memory_bytes))
    }
    if (!is.null(reporter)) reporter$phase(
        'exact outer Hessian', smoothing_parameters=count, dimension=p,
        required_megabytes=format(required_bytes / 2^20, digits=4)
    )
    started <- proc.time()[['elapsed']]
    hessian <- tryCatch(
        .cdrgam_gaulss_outer_hessian(
            assemblies, solution, solution$sp, family, workers=workers,
            block_rows=block_rows
        ),
        error=function(error) error
    )
    seconds <- proc.time()[['elapsed']] - started
    if (inherits(hessian, 'error')) {
        return(list(status='failed', message=conditionMessage(hessian),
            seconds=seconds))
    }
    log_sp <- log(solution$sp)
    boundary <- .sparse_outer_hessian_boundary(
        hessian, log_sp, curvature_tolerance=0.05, log_sp_threshold=8
    )
    interior <- setdiff(seq_len(count), boundary)
    eigenvalues <- if (length(interior)) eigen(
        hessian[interior, interior, drop=FALSE], symmetric=TRUE,
        only.values=TRUE
    )$values else numeric()
    positive_definite <- if (!length(eigenvalues)) NA else {
        all(is.finite(eigenvalues)) &&
            min(eigenvalues) > sqrt(.Machine$double.eps)
    }
    gradient <- as.numeric(optimization$gradient)
    newton <- if (length(interior) && length(gradient) == count) {
        .sparse_newton_summary(
            hessian[interior, interior, drop=FALSE], gradient[interior],
            optimization$value
        )
    } else list(predicted_decrease=NA_real_, newton_step_max=NA_real_)
    sp_names <- unlist(lapply(names(assemblies), function(parameter) {
        paste0(parameter, ':', assemblies[[parameter]]$sp_names)
    }), use.names=FALSE)
    dimnames(hessian) <- list(sp_names, sp_names)
    if (!is.null(reporter)) reporter$emit(
        1L, event='exact outer Hessian complete',
        seconds=format(seconds, digits=5),
        trace_method=attr(hessian, 'trace_method'),
        stage_seconds=paste(names(attr(hessian, 'timings')),
            format(attr(hessian, 'timings'), digits=4, trim=TRUE),
            sep='=', collapse=','),
        positive_definite=positive_definite,
        minimum_eigenvalue=if (length(eigenvalues)) {
            format(min(eigenvalues), digits=5)
        } else 'none',
        predicted_decrease=format(newton$predicted_decrease, digits=5)
    )
    list(
        status='computed',
        hessian=hessian,
        boundary=sp_names[boundary],
        eigenvalues=eigenvalues,
        positive_definite=positive_definite,
        predicted_decrease=newton$predicted_decrease,
        newton_step_max=newton$newton_step_max,
        gradient=if (length(gradient) == count) {
            stats::setNames(gradient, sp_names)
        },
        # With the outer gradient, each direction gets an improvement bound,
        # so that diagnostics can report flat directions as notes.
        negative_directions=if (identical(positive_definite, FALSE)) {
            .sparse_negative_curvature_directions(
                hessian, interior, sp_names, log_sp,
                gradient=if (length(gradient) == count) gradient
            )
        },
        seconds=seconds,
        trace_method=attr(hessian, 'trace_method'),
        timings=attr(hessian, 'timings')
    )
}
