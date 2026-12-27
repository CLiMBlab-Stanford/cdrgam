# Splits a design chunk into its dense and sparse active columns for
# `.sparse_chunk_crossprod()`. Columns that are nonzero in at least
# `dense_fraction` of the rows, such as population IRF terms that every
# response's history touches, form a base matrix for BLAS products; a general
# sparse product spends many times longer on such columns. With fewer than
# `minimum_dense` such columns the split keeps only the sparse chunk. A split
# can be built once for a cached design and reused across products with
# different row weights.
.sparse_column_split <- function(
        X, dense_fraction=0.3, minimum_dense=32L, row_groups=FALSE
) {
    X <- methods::as(methods::as(X, 'CsparseMatrix'), 'generalMatrix')
    counts <- diff(X@p)
    dense <- which(counts >= dense_fraction * nrow(X))
    output <- if (length(dense) < minimum_dense) {
        list(X=X, dense=integer(), sparse=integer(), dense_block=NULL,
            sparse_block=NULL)
    } else {
        sparse <- setdiff(which(counts > 0L), dense)
        list(
            X=NULL, dense=dense, sparse=sparse,
            dense_block=as.matrix(X[, dense, drop=FALSE]),
            sparse_block=if (length(sparse)) X[, sparse, drop=FALSE]
        )
    }
    output$rows <- nrow(X)
    output$columns <- ncol(X)
    if (isTRUE(row_groups) && !is.null(output$sparse_block)) {
        output$groups <- .sparse_row_groups(output$sparse_block)
    }
    class(output) <- 'cdrgam_column_split'
    output
}

# Groups the rows of a sparse block by their exact column pattern and stores
# each group's columns as a dense matrix. In grouped designs, such as
# by-subject IRF terms, every row of one subject touches the same columns, so
# the block is a set of small dense blocks that BLAS multiplies far faster
# than a general sparse product. Returns NULL when there would be more than
# `rows / minimum_rows` groups. `row_group` numbers groups in order of first
# appearance, so two blocks with the same row partition have identical
# `row_group` vectors.
.sparse_row_groups <- function(block, minimum_rows=32L) {
    block <- methods::as(methods::as(block, 'CsparseMatrix'), 'generalMatrix')
    rows <- nrow(block)
    if (!rows) return(NULL)
    by_row <- methods::as(block, 'RsparseMatrix')
    counts <- diff(by_row@p)
    key <- vapply(seq_len(rows), function(row) {
        if (!counts[[row]]) return('')
        paste(by_row@j[(by_row@p[[row]] + 1L):by_row@p[[row + 1L]]],
            collapse=',')
    }, character(1))
    row_group <- match(key, unique(key))
    count <- max(row_group)
    if (count > rows / minimum_rows) return(NULL)
    members <- split(seq_len(rows), row_group)
    columns <- lapply(members, function(member) {
        row <- member[[1L]]
        if (!counts[[row]]) integer() else
            by_row@j[(by_row@p[[row]] + 1L):by_row@p[[row + 1L]]] + 1L
    })
    blocks <- Map(function(member, column) {
        as.matrix(block[member, column, drop=FALSE])
    }, members, columns)
    list(
        row_group=row_group,
        position=unlist(lapply(members, seq_along), use.names=FALSE)[
            order(unlist(members, use.names=FALSE))
        ],
        columns=unname(columns),
        blocks=unname(blocks),
        local=unname(members)
    )
}

# Returns crossprod(X, v) for the design behind a column split.
.sparse_split_vector_crossprod <- function(split, v) {
    if (!is.null(split$X)) return(as.numeric(Matrix::crossprod(split$X, v)))
    output <- numeric(split$columns)
    output[split$dense] <- as.numeric(crossprod(split$dense_block, v))
    if (length(split$sparse)) {
        output[split$sparse] <- as.numeric(
            Matrix::crossprod(split$sparse_block, v)
        )
    }
    output
}

# Restricts row groups to a subset of rows. Each present group keeps the rows
# of its dense block that fall in `rows`, in the order of `rows`, and records
# their positions within the subset.
.sparse_row_groups_rows <- function(groups, rows) {
    if (is.null(groups)) return(NULL)
    ids <- groups$row_group[rows]
    present <- unique(ids)
    local <- split(seq_along(rows), factor(ids, levels=present))
    list(
        row_group=match(ids, present),
        position=NULL,
        columns=groups$columns[present],
        blocks=Map(function(group, positions) {
            groups$blocks[[group]][
                groups$position[rows[positions]], , drop=FALSE
            ]
        }, present, local),
        local=unname(local)
    )
}

# Returns the triplets of sum_g crossprod(A_g, w_g * B_g) over row groups
# shared by two grouped blocks, where A_g and B_g are the groups' dense
# blocks. Column indices are those of the blocks.
.sparse_grouped_product <- function(left, right, weights=NULL) {
    rows <- integer(); columns <- integer(); values <- numeric()
    pieces <- lapply(seq_along(left$blocks), function(g) {
        local <- left$local[[g]]
        right_block <- right$blocks[[g]]
        if (!is.null(weights)) right_block <- weights[local] * right_block
        product <- crossprod(left$blocks[[g]], right_block)
        list(
            i=rep(left$columns[[g]], times=ncol(product)),
            j=rep(right$columns[[g]], each=nrow(product)),
            x=as.vector(product)
        )
    })
    list(
        i=unlist(lapply(pieces, `[[`, 'i'), use.names=FALSE),
        j=unlist(lapply(pieces, `[[`, 'j'), use.names=FALSE),
        x=unlist(lapply(pieces, `[[`, 'x'), use.names=FALSE)
    )
}

# Returns crossprod(B, D) for a grouped sparse block B and a dense matrix D
# over the same rows, as a dense matrix with one row per column of B.
.sparse_grouped_dense_product <- function(groups, dense, column_count) {
    output <- matrix(0, column_count, ncol(dense))
    for (g in seq_along(groups$blocks)) {
        local <- groups$local[[g]]
        output[groups$columns[[g]], ] <- output[groups$columns[[g]], ] +
            crossprod(groups$blocks[[g]], dense[local, , drop=FALSE])
    }
    output
}

# Restricts a column split to a subset of its rows.
.sparse_column_split_rows <- function(split, rows) {
    take <- function(block) if (!is.null(block)) block[rows, , drop=FALSE]
    split$X <- take(split$X)
    split$dense_block <- take(split$dense_block)
    split$sparse_block <- take(split$sparse_block)
    split$groups <- .sparse_row_groups_rows(split$groups, rows)
    split$rows <- length(rows)
    split
}

# Returns crossprod(X), or crossprod(X, weights * X) when row `weights` are
# supplied, for one chunk of design rows as a symmetric sparse matrix. Weights
# may be negative, as for observed-information terms. `X` is a design chunk or
# a split from `.sparse_column_split()`. The dense columns are multiplied with
# BLAS, and the remaining active columns contribute their sparse-by-dense and
# sparse-by-sparse blocks.
.sparse_chunk_crossprod <- function(
        X, weights=NULL, dense_fraction=0.3, minimum_dense=32L
) {
    split <- if (inherits(X, 'cdrgam_column_split')) X else {
        .sparse_column_split(X, dense_fraction, minimum_dense)
    }
    if (!is.null(weights) && length(weights) != split$rows) {
        stop('Cross-product weights must have one value per design row')
    }
    weighted <- function(block) {
        if (is.null(weights)) block
        else if (is.matrix(block)) weights * block
        else Matrix::Diagonal(x=weights) %*% block
    }
    if (!length(split$dense)) {
        return(Matrix::forceSymmetric(
            Matrix::crossprod(split$X, weighted(split$X)), uplo='U'
        ))
    }
    dense <- split$dense
    sparse <- split$sparse
    dense_block <- split$dense_block
    weighted_dense <- weighted(dense_block)
    dense_product <- crossprod(dense_block, weighted_dense)
    rows <- rep(dense, times=length(dense))
    columns <- rep(dense, each=length(dense))
    values <- as.vector(dense_product)
    if (length(sparse)) {
        sparse_block <- split$sparse_block
        groups <- split$groups
        cross <- if (is.null(groups)) {
            as.matrix(Matrix::crossprod(sparse_block, weighted_dense))
        } else {
            .sparse_grouped_dense_product(
                groups, weighted_dense, length(sparse)
            )
        }
        rows <- c(rows, rep(sparse, times=length(dense)),
            rep(dense, each=length(sparse)))
        columns <- c(columns, rep(dense, each=length(sparse)),
            rep(sparse, times=length(dense)))
        values <- c(values, as.vector(cross), as.vector(cross))
        if (is.null(groups)) {
            sparse_product <- methods::as(
                Matrix::crossprod(sparse_block, weighted(sparse_block)),
                'TsparseMatrix'
            )
            sparse_product <- methods::as(sparse_product, 'generalMatrix')
            rows <- c(rows, sparse[sparse_product@i + 1L])
            columns <- c(columns, sparse[sparse_product@j + 1L])
            values <- c(values, sparse_product@x)
        } else {
            grouped <- .sparse_grouped_product(groups, groups, weights)
            rows <- c(rows, sparse[grouped$i])
            columns <- c(columns, sparse[grouped$j])
            values <- c(values, grouped$x)
        }
    }
    # The dense blocks hold exact zeros wherever two columns share no row,
    # such as coefficients of different subjects within one chunk. Storing
    # them would enlarge the pattern and couple blocks that are separate.
    upper <- rows <= columns & values != 0
    Matrix::sparseMatrix(
        i=rows[upper], j=columns[upper], x=values[upper],
        dims=c(split$columns, split$columns), symmetric=TRUE
    )
}

# Returns crossprod(A, weights * B) as a sparse matrix for two splits from
# `.sparse_column_split()` over the same rows, such as the location and scale
# designs of a distributional model. Dense-by-dense blocks use BLAS.
.sparse_split_crossprod_pair <- function(A, B, weights=NULL) {
    if (A$rows != B$rows) stop('Paired splits must have the same rows')
    if (!is.null(weights) && length(weights) != A$rows) {
        stop('Cross-product weights must have one value per design row')
    }
    parts <- function(split) {
        if (!is.null(split$X)) {
            return(list(list(index=seq_len(split$columns), block=split$X)))
        }
        output <- list(list(index=split$dense, block=split$dense_block))
        if (length(split$sparse)) output[[2L]] <- list(
            index=split$sparse, block=split$sparse_block
        )
        output
    }
    weighted <- function(block) {
        if (is.null(weights)) block
        else if (is.matrix(block)) weights * block
        else Matrix::Diagonal(x=weights) %*% block
    }
    rows <- integer(); columns <- integer(); values <- numeric()
    # With a shared row partition the sparse blocks multiply group by group,
    # and each sparse-by-dense product does too.
    grouped <- !is.null(A$groups) && !is.null(B$groups) &&
        identical(A$groups$row_group, B$groups$row_group)
    for (left in parts(A)) for (right in parts(B)) {
        left_sparse <- !is.matrix(left$block) && !is.null(A$groups) &&
            identical(left$index, A$sparse)
        right_sparse <- !is.matrix(right$block) && !is.null(B$groups) &&
            identical(right$index, B$sparse)
        if (grouped && left_sparse && right_sparse) {
            product <- .sparse_grouped_product(A$groups, B$groups, weights)
            keep <- product$x != 0
            rows <- c(rows, left$index[product$i[keep]])
            columns <- c(columns, right$index[product$j[keep]])
            values <- c(values, product$x[keep])
            next
        }
        if (left_sparse && is.matrix(right$block)) {
            product <- .sparse_grouped_dense_product(
                A$groups, weighted(right$block), length(left$index)
            )
            keep <- which(product != 0, arr.ind=TRUE)
            rows <- c(rows, left$index[keep[, 1L]])
            columns <- c(columns, right$index[keep[, 2L]])
            values <- c(values, product[keep])
            next
        }
        if (right_sparse && is.matrix(left$block)) {
            product <- t(.sparse_grouped_dense_product(
                B$groups,
                if (is.null(weights)) left$block else weights * left$block,
                length(right$index)
            ))
            keep <- which(product != 0, arr.ind=TRUE)
            rows <- c(rows, left$index[keep[, 1L]])
            columns <- c(columns, right$index[keep[, 2L]])
            values <- c(values, product[keep])
            next
        }
        product <- if (is.matrix(left$block) && is.matrix(right$block)) {
            crossprod(left$block, weighted(right$block))
        } else Matrix::crossprod(left$block, weighted(right$block))
        if (is.matrix(product)) {
            keep <- which(product != 0, arr.ind=TRUE)
            rows <- c(rows, left$index[keep[, 1L]])
            columns <- c(columns, right$index[keep[, 2L]])
            values <- c(values, product[keep])
        } else {
            product <- methods::as(
                methods::as(product, 'generalMatrix'), 'TsparseMatrix'
            )
            keep <- product@x != 0
            rows <- c(rows, left$index[product@i[keep] + 1L])
            columns <- c(columns, right$index[product@j[keep] + 1L])
            values <- c(values, product@x[keep])
        }
    }
    Matrix::sparseMatrix(
        i=rows, j=columns, x=values, dims=c(A$columns, B$columns)
    )
}

# Accumulates a sum of sparse matrices pairwise, like a binary counter: slot k
# holds a sum of 2^(k - 1) terms, and adding a term merges equal-sized partial
# sums. Each entry is then copied about log2(n) times instead of once per
# added term, which matters when the running total is much larger than each
# term, as for chunked cross products. `add()` takes one term and `result()`
# returns the sum, or NULL when nothing was added.
.sparse_pairwise_sum <- function() {
    slots <- list()
    add <- function(value) {
        level <- 1L
        repeat {
            if (length(slots) < level || is.null(slots[[level]])) {
                slots[level] <<- list(value)
                return(invisible(NULL))
            }
            value <- slots[[level]] + value
            slots[level] <<- list(NULL)
            level <- level + 1L
        }
    }
    result <- function() {
        present <- slots[!vapply(slots, is.null, logical(1))]
        if (!length(present)) NULL else Reduce(`+`, present)
    }
    list(add=add, result=result)
}

.sparse_global_penalty <- function(local, indices, dimension) {
    # Symmetric Matrix classes store only one triangle. Coerce to a general
    # sparse matrix before extracting triplets so the embedded global penalty
    # contains both off-diagonal halves.
    triplet <- methods::as(
        methods::as(Matrix::Matrix(local, sparse=TRUE), 'generalMatrix'),
        'TsparseMatrix'
    )
    embedded <- Matrix::sparseMatrix(
        i=indices[methods::slot(triplet, 'i') + 1L],
        j=indices[methods::slot(triplet, 'j') + 1L],
        x=methods::slot(triplet, 'x'),
        dims=c(dimension, dimension)
    )
    Matrix::forceSymmetric(embedded, uplo='U')
}

.sparse_grouped_component <- function(term) {
    structure(list(
        base=term$X,
        group_index=term$group_index,
        group_count=length(term$group_levels),
        base_dimension=term$base_dimension
    ), class='cdrgam_sparse_grouped_component')
}

.sparse_component_nrow <- function(component) {
    if (inherits(component, 'cdrgam_sparse_grouped_component')) {
        nrow(component$base)
    } else {
        nrow(component)
    }
}

.sparse_component_ncol <- function(component) {
    if (inherits(component, 'cdrgam_sparse_grouped_component')) {
        component$group_count * component$base_dimension
    } else {
        ncol(component)
    }
}

.sparse_component_nnzero <- function(component) {
    if (inherits(component, 'cdrgam_sparse_grouped_component')) {
        sum(component$base != 0)
    } else {
        Matrix::nnzero(component)
    }
}

# Prepares a component for repeated row extraction. A column-compressed
# matrix stores no row index, so `X[rows, ]` scans every stored entry and
# extracting all chunks costs chunks times the whole matrix, which grows
# quadratically with the data. The transpose is stored once instead; its
# columns are the original rows, and selecting them touches only the
# entries of those rows.
.sparse_component_row_source <- function(component) {
    # Grouped components keep a dense base, whose rows are cheap to select.
    if (!inherits(component, 'sparseMatrix')) return(component)
    structure(
        list(transposed=Matrix::t(methods::as(
            methods::as(component, 'CsparseMatrix'), 'generalMatrix'
        ))),
        class='cdrgam_sparse_row_source'
    )
}

# Nonzero entries of rows start:end of one component as chunk-relative row
# and component-relative column indices, both one-based. A transposed
# source is sliced through its column pointers, so the cost is that of the
# entries returned.
.sparse_component_triplets <- function(component, start, end) {
    if (inherits(component, 'cdrgam_sparse_row_source')) {
        transposed <- component$transposed
        pointers <- methods::slot(transposed, 'p')
        first <- pointers[[start]]
        last <- pointers[[end + 1L]]
        if (last <= first) return(NULL)
        positions <- seq.int(first + 1L, last)
        return(list(
            i=rep.int(seq_len(end - start + 1L), diff(pointers[start:(end + 1L)])),
            j=methods::slot(transposed, 'i')[positions] + 1L,
            x=methods::slot(transposed, 'x')[positions]
        ))
    }
    rows <- start:end
    if (inherits(component, 'cdrgam_sparse_grouped_component')) {
        base <- component$base[rows, , drop=FALSE]
        k <- component$base_dimension
        i <- rep(seq_along(rows), each=k)
        j <- rep((component$group_index[rows] - 1L) * k, each=k) +
            rep.int(seq_len(k), times=length(rows))
        x <- as.vector(t(base))
    } else {
        block <- methods::as(
            methods::as(
                methods::as(component[rows, , drop=FALSE], 'CsparseMatrix'),
                'generalMatrix'
            ),
            'TsparseMatrix'
        )
        i <- methods::slot(block, 'i') + 1L
        j <- methods::slot(block, 'j') + 1L
        x <- methods::slot(block, 'x')
    }
    keep <- x != 0
    if (!any(keep)) return(NULL)
    list(i=i[keep], j=j[keep], x=x[keep])
}

# Assembles weighted rows start:end of the design over their nonempty
# columns. Returns the compact matrix and the global index of each of its
# columns, in increasing order, or NULL when the rows are empty.
.sparse_compact_chunk <- function(sources, column_offsets, start, end,
        root_weights) {
    pieces <- lapply(seq_along(sources), function(index) {
        triplets <- .sparse_component_triplets(sources[[index]], start, end)
        if (is.null(triplets)) return(NULL)
        triplets$j <- triplets$j + column_offsets[[index]]
        triplets
    })
    pieces <- pieces[!vapply(pieces, is.null, logical(1))]
    if (!length(pieces)) return(NULL)
    i <- unlist(lapply(pieces, `[[`, 'i'), use.names=FALSE)
    global <- unlist(lapply(pieces, `[[`, 'j'), use.names=FALSE)
    x <- unlist(lapply(pieces, `[[`, 'x'), use.names=FALSE)
    columns <- sort(unique(global))
    list(
        X=Matrix::sparseMatrix(
            i=i,
            j=match(global, columns),
            x=x * root_weights[i],
            dims=c(end - start + 1L, length(columns))
        ),
        columns=columns
    )
}

# Places a symmetric matrix over increasing global indices `columns` into
# a dimension-by-dimension symmetric matrix. The map is increasing, so the
# stored upper triangle stays upper.
.sparse_expand_symmetric <- function(compact, columns, dimension) {
    triplet <- methods::as(compact, 'TsparseMatrix')
    Matrix::sparseMatrix(
        i=columns[methods::slot(triplet, 'i') + 1L],
        j=columns[methods::slot(triplet, 'j') + 1L],
        x=methods::slot(triplet, 'x'),
        dims=c(dimension, dimension),
        symmetric=TRUE
    )
}

.sparse_component_rows <- function(component, rows) {
    if (inherits(component, 'cdrgam_sparse_row_source')) {
        return(Matrix::t(component$transposed[, rows, drop=FALSE]))
    }
    if (!inherits(component, 'cdrgam_sparse_grouped_component')) {
        return(component[rows, , drop=FALSE])
    }
    base <- component$base[rows, , drop=FALSE]
    k <- component$base_dimension
    output <- Matrix::sparseMatrix(
        i=rep(seq_along(rows), each=k),
        j=rep(
            (component$group_index[rows] - 1L) * k,
            each=k
        ) + rep.int(seq_len(k), times=length(rows)),
        x=as.vector(t(base)),
        dims=c(length(rows), component$group_count * k)
    )
    Matrix::drop0(output)
}

.sparse_component_fitted <- function(component, coefficients) {
    if (!inherits(component, 'cdrgam_sparse_grouped_component')) {
        return(drop(component %*% coefficients))
    }
    coefficient_matrix <- matrix(
        coefficients,
        nrow=component$base_dimension,
        ncol=component$group_count
    )
    rowSums(component$base * t(coefficient_matrix[
        , component$group_index, drop=FALSE
    ]))
}

.cdr_factor_solve <- function(factor, rhs) {
    if (!inherits(factor, 'cdrgam_schur_factor')) {
        return(Matrix::solve(factor, rhs))
    }
    rhs <- as.matrix(rhs)
    storage.mode(rhs) <- 'double'
    if (is.null(factor$transfer)) {
        return(.Call(
            'cdrgam_schur_solve',
            as.integer(factor$core),
            lapply(factor$blocks, as.integer),
            factor$cross,
            factor$block_cholesky,
            factor$core_cholesky,
            rhs,
            PACKAGE='cdrgam'
        ))
    }
    .Call(
        'cdrgam_schur_solve_batched',
        as.integer(factor$core),
        lapply(factor$blocks, as.integer),
        factor$transfer,
        factor$block_cholesky,
        factor$core_cholesky,
        rhs,
        PACKAGE='cdrgam'
    )
}

# The Schur transfer T = H_cb H_bb^{-1}, one column per block coefficient.
# Factors saved before the transfer was stored hold H_cb as `cross`.
.cdr_schur_transfer <- function(factor) {
    if (!is.null(factor$transfer)) return(factor$transfer)
    if (is.null(factor$cross)) return(NULL)
    do.call(cbind, Map(function(cross, cholesky) {
        cholesky <- as.matrix(cholesky)
        cholesky[lower.tri(cholesky)] <- 0
        as.matrix(cross) %*% chol2inv(cholesky)
    }, factor$cross, factor$block_cholesky))
}

# Columns `indices` of the factored system H, as a dense matrix with one row
# per coefficient. A CHOLMOD factor gives H = P' L L' P. A Schur factor
# stores, for each block b, the upper Cholesky factor R_b of H_bb and the
# transfer T_b = H_cb H_bb^{-1}, and the Cholesky factor U of the core's
# Schur complement, so H_cb = T_b R_b' R_b and
# H_cc = U'U + sum_b T_b H_bb T_b'.
.cdr_factor_system_columns <- function(factor, indices) {
    if (!inherits(factor, 'cdrgam_schur_factor')) {
        dimension <- nrow(factor)
        selector <- Matrix::sparseMatrix(
            i=indices, j=seq_along(indices), x=1,
            dims=c(dimension, length(indices))
        )
        expanded <- Matrix::expand(factor)
        return(as.matrix(Matrix::t(expanded$P) %*% (expanded$L %*%
            (Matrix::t(expanded$L) %*% (expanded$P %*% selector)))))
    }
    transfer_all <- .cdr_schur_transfer(factor)
    upper <- function(cholesky) {
        cholesky <- as.matrix(cholesky)
        cholesky[lower.tri(cholesky)] <- 0
        cholesky
    }
    core <- factor$core
    output <- matrix(0, factor$dimension, length(indices))
    core_columns <- match(indices, core)
    core_root <- upper(factor$core_cholesky)
    core_system <- crossprod(core_root)
    offset <- 0L
    blocks <- vector('list', length(factor$blocks))
    for (b in seq_along(factor$blocks)) {
        block <- factor$blocks[[b]]
        root <- upper(factor$block_cholesky[[b]])
        system <- crossprod(root)
        transfer <- transfer_all[, offset + seq_along(block), drop=FALSE]
        offset <- offset + length(block)
        between <- transfer %*% system
        core_system <- core_system + between %*% t(transfer)
        blocks[[b]] <- list(index=block, system=system, between=between)
    }
    in_core <- !is.na(core_columns)
    if (any(in_core)) {
        output[core, in_core] <- core_system[, core_columns[in_core], drop=FALSE]
    }
    for (block in blocks) {
        if (any(in_core)) {
            output[block$index, in_core] <- t(block$between[
                core_columns[in_core], , drop=FALSE
            ])
        }
        local <- match(indices, block$index)
        here <- !is.na(local)
        if (any(here)) {
            output[block$index, here] <- block$system[, local[here], drop=FALSE]
            output[core, here] <- block$between[, local[here], drop=FALSE]
        }
    }
    output
}

# The factored system H as a sparse matrix, by the same identities as
# .cdr_factor_system_columns().
.cdr_factor_system <- function(factor) {
    if (!inherits(factor, 'cdrgam_schur_factor')) {
        expanded <- Matrix::expand(factor)
        lower <- Matrix::t(expanded$P) %*% expanded$L
        return(methods::as(Matrix::tcrossprod(lower), 'generalMatrix'))
    }
    transfer_all <- .cdr_schur_transfer(factor)
    upper <- function(cholesky) {
        cholesky <- as.matrix(cholesky)
        cholesky[lower.tri(cholesky)] <- 0
        cholesky
    }
    triplets <- function(value) Matrix::summary(methods::as(
        Matrix::Matrix(value, sparse=TRUE), 'generalMatrix'
    ))
    core <- factor$core
    core_system <- crossprod(upper(factor$core_cholesky))
    rows <- list()
    offset <- 0L
    for (b in seq_along(factor$blocks)) {
        block <- factor$blocks[[b]]
        system <- crossprod(upper(factor$block_cholesky[[b]]))
        transfer <- transfer_all[, offset + seq_along(block), drop=FALSE]
        offset <- offset + length(block)
        between <- transfer %*% system
        core_system <- core_system + between %*% t(transfer)
        rows[[length(rows) + 1L]] <- triplets(system)
        rows[[length(rows)]]$i <- block[rows[[length(rows)]]$i]
        rows[[length(rows)]]$j <- block[rows[[length(rows)]]$j]
        coupling <- triplets(between)
        rows[[length(rows) + 1L]] <- data.frame(
            i=core[coupling$i], j=block[coupling$j], x=coupling$x
        )
        rows[[length(rows) + 1L]] <- data.frame(
            i=block[coupling$j], j=core[coupling$i], x=coupling$x
        )
    }
    entries <- triplets(core_system)
    rows[[length(rows) + 1L]] <- data.frame(
        i=core[entries$i], j=core[entries$j], x=entries$x
    )
    entries <- do.call(rbind, lapply(rows, function(value) {
        data.frame(i=value$i, j=value$j, x=value$x)
    }))
    Matrix::sparseMatrix(
        i=entries$i, j=entries$j, x=entries$x,
        dims=c(factor$dimension, factor$dimension)
    )
}

.cdr_factor_logdet <- function(factor) {
    if (!inherits(factor, 'cdrgam_schur_factor')) {
        return(as.numeric(Matrix::determinant(
            factor,
            logarithm=TRUE,
            sqrt=FALSE
        )$modulus))
    }
    factor$core_logdet + sum(vapply(
        factor$block_cholesky,
        function(cholesky) 2 * sum(log(diag(cholesky))),
        numeric(1)
    ))
}

.cdr_factor_nonzeros <- function(factor) {
    if (!inherits(factor, 'cdrgam_schur_factor')) {
        if (inherits(factor, 'CHMfactor')) {
            return(Matrix::nnzero(Matrix::expand(factor)$L))
        }
        return(sum(methods::slot(factor, 'x') != 0))
    }
    sum(factor$core_cholesky != 0) +
        sum(vapply(
            factor$block_cholesky,
            function(cholesky) sum(cholesky != 0),
            numeric(1)
        ))
}

# Returns min_i L_ii^2 / A_ii over the Cholesky pivots of the penalized system
# A. Each ratio is one minus the squared multiple correlation of coefficient i
# with the coefficients eliminated before it, in the metric of A, so the
# indicator is near zero only when some coefficient is nearly a combination
# of others. Unlike a ratio of extreme pivots, it does not shrink when one
# penalty is very large. When `system` is NULL, A_ii is recovered from the
# factor, which is exact within each Cholesky block but, for a Schur factor,
# ignores dependence between the core and the blocks. `exclude` drops
# coefficients from the minimum. A very large rank-deficient penalty, such as
# one at its upper boundary, makes its own coefficients nearly dependent in
# the metric of A, so fits exclude the coefficients of boundary penalties.
.cdr_factor_condition_indicator <- function(
        factor,
        system=NULL,
        exclude=integer()
) {
    if (inherits(factor, 'cdrgam_schur_factor')) {
        choleskys <- c(list(factor$core_cholesky), factor$block_cholesky)
        indices <- c(list(factor$core), factor$blocks)
        pivots <- unlist(lapply(choleskys, diag), use.names=FALSE)
        positions <- unlist(indices, use.names=FALSE)
        # LAPACK stores the upper factor R with A = R'R and leaves the lower
        # triangle untouched.
        implied <- unlist(lapply(choleskys, function(cholesky) {
            upper <- as.matrix(cholesky)
            upper[lower.tri(upper)] <- 0
            colSums(upper^2)
        }), use.names=FALSE)
        if (length(positions) != length(pivots)) positions <- NULL
    } else {
        expanded <- Matrix::expand(factor)
        lower <- expanded$L
        pivots <- Matrix::diag(lower)
        positions <- as.integer(expanded$P %*% seq_len(nrow(lower)))
        implied <- Matrix::rowSums(lower^2)
    }
    diagonal <- if (!is.null(system) && !is.null(positions)) {
        Matrix::diag(system)[positions]
    } else implied
    ratios <- pivots^2 / diagonal
    if (length(exclude) && !is.null(positions)) {
        ratios <- ratios[!(positions %in% exclude)]
    }
    if (!length(ratios) || any(!is.finite(ratios))) return(NA_real_)
    min(ratios)
}

# Retries a factorization that failed because the penalized system is not
# numerically positive definite, adding `ridge` times its diagonal for each
# relative ridge in turn. `factor_values` maps stored system values to a list
# with `system` and `factor`, whose factor is NULL on failure. Returns the
# first successful attempt with its ridge in `stabilization`, or NULL.
.sparse_ridged_factor <- function(system_values, diagonal_positions,
        factor_values, ridges) {
    diagonal <- system_values[diagonal_positions]
    for (ridge in ridges) {
        ridged <- system_values
        ridged[diagonal_positions] <- diagonal * (1 + ridge)
        attempt <- factor_values(ridged)
        if (!is.null(attempt$factor)) {
            attempt$stabilization <- ridge
            return(attempt)
        }
    }
    NULL
}

# Wraps a gradient function for L-BFGS-B. A repeated request at the same
# point is served from memory. A request at a point whose objective failed,
# as reported by `failed(key)`, returns the last valid gradient without
# further evaluations: the line search has already rejected that point
# through its objective value, so the gradient there only needs to be
# finite, and a finite-difference gradient would repeat the failure once per
# coordinate.
.sparse_guarded_gradient <- function(gradient, key, failed,
        on_skip=function() NULL) {
    force(gradient)
    memory_key <- NULL
    memory_value <- NULL
    last_valid <- NULL
    function(log_sp) {
        point <- key(log_sp)
        if (identical(point, memory_key)) return(memory_value)
        if (failed(point)) {
            on_skip()
            return(if (is.null(last_valid)) {
                numeric(length(log_sp))
            } else last_valid)
        }
        value <- gradient(log_sp)
        memory_key <<- point
        memory_value <<- value
        if (all(is.finite(value))) last_valid <<- value
        value
    }
}

.factor_schur_system <- function(system, layout, supernodal,
        on_error=NULL) {
    core <- layout$core
    blocks <- layout$blocks
    factor <- tryCatch(
        .Call(
            'cdrgam_schur_factor_sparse',
            system,
            as.integer(core),
            lapply(blocks, as.integer),
            PACKAGE='cdrgam'
        ),
        error=function(e) {
            if (is.function(on_error)) on_error(e)
            NULL
        }
    )
    if (is.null(factor)) return(NULL)
    core_cholesky <- factor[[1L]]
    block_cholesky <- factor[[2L]]
    out <- list(
        core=core,
        blocks=blocks,
        transfer=factor[[3L]],
        block_connections=factor[[4L]],
        block_cholesky=block_cholesky,
        core_cholesky=core_cholesky,
        core_logdet=2 * sum(log(diag(core_cholesky))),
        dimension=nrow(system)
    )
    class(out) <- 'cdrgam_schur_factor'
    out
}

# Factors one penalty block S(lambda) = sum_j lambda_j S_j on its range so that
# log|S|_+ and its derivatives stay accurate when the lambda_j differ by many
# orders of magnitude. Following Wood (2011, JRSS-B, appendix B), penalties
# within a factor `dominance` of the largest scaled norm are grouped. The
# range of their unit-normalized sum, which does not depend on lambda, is
# split off, and the remaining penalties are carried into its null space and
# grouped again. Each penalty is transformed separately and set to exactly
# zero outside the subspaces its group can reach, so rounding residue from a
# large penalty cannot swamp a small one. The transformed total T is graded
# from large to small and is well conditioned after diagonal scaling, which
# gives log det T and T^-1 by a Cholesky factorization.
#
# Returns the log pseudo-determinant `value`, the structural `rank`, the
# inverse of T, and each lambda_j S_j in the reduced coordinates.
.sparse_stable_penalty_block <- function(
        penalties,
        sp,
        dominance=.Machine$double.eps^(1 / 3)
) {
    dimension <- nrow(penalties[[1L]])
    count <- length(penalties)
    norms <- vapply(penalties, function(penalty) {
        sqrt(sum(penalty^2))
    }, numeric(1))
    basis <- diag(dimension)
    current <- lapply(penalties, function(penalty) (penalty + t(penalty)) / 2)
    remaining <- which(norms > 0 & sp > 0)
    range_columns <- list()
    reach <- rep.int(0L, count)
    level_offset <- 0L
    while (length(remaining) && ncol(basis)) {
        scaled <- sp[remaining] * norms[remaining]
        dominant <- remaining[scaled >= dominance * max(scaled)]
        unit_sum <- Reduce(`+`, lapply(dominant, function(j) {
            current[[j]] / norms[[j]]
        }))
        decomposition <- eigen(
            (unit_sum + t(unit_sum)) / 2,
            symmetric=TRUE
        )
        tolerance <- max(1, max(abs(decomposition$values))) *
            .Machine$double.eps * max(100, nrow(unit_sum))
        positive <- decomposition$values > tolerance
        if (!any(positive)) {
            remaining <- setdiff(remaining, dominant)
            next
        }
        range_vectors <- decomposition$vectors[, positive, drop=FALSE]
        null_vectors <- decomposition$vectors[, !positive, drop=FALSE]
        range_columns[[length(range_columns) + 1L]] <- basis %*% range_vectors
        level_offset <- level_offset + ncol(range_vectors)
        reach[dominant] <- level_offset
        remaining <- setdiff(remaining, dominant)
        basis <- basis %*% null_vectors
        current <- lapply(seq_len(count), function(j) {
            if (j %in% remaining) {
                crossprod(null_vectors, current[[j]] %*% null_vectors)
            } else current[[j]]
        })
    }
    rank <- level_offset
    if (!rank) {
        return(list(
            value=0,
            rank=0L,
            inverse=matrix(0, 0, 0),
            derivatives=lapply(seq_len(count), function(j) matrix(0, 0, 0))
        ))
    }
    range_basis <- do.call(cbind, range_columns)
    # A penalty grouped at a given level is zero on every later null space, so
    # its reduced matrix is supported on the leading `reach` coordinates.
    derivatives <- lapply(seq_len(count), function(j) {
        if (!(norms[[j]] > 0 && sp[[j]] > 0)) return(matrix(0, rank, rank))
        reduced <- crossprod(range_basis, penalties[[j]] %*% range_basis)
        reduced <- (reduced + t(reduced)) / 2
        if (reach[[j]] > 0L && reach[[j]] < rank) {
            outside <- seq.int(reach[[j]] + 1L, rank)
            reduced[outside, ] <- 0
            reduced[, outside] <- 0
        }
        sp[[j]] * reduced
    })
    total <- Reduce(`+`, derivatives)
    diagonal <- diag(total)
    if (any(!is.finite(diagonal)) || any(diagonal <= 0)) {
        stop('A penalty block lost positive curvature on its range')
    }
    scale <- 1 / sqrt(diagonal)
    scaled_total <- scale * t(scale * total)
    cholesky <- chol((scaled_total + t(scaled_total)) / 2)
    value <- sum(log(diagonal)) + 2 * sum(log(diag(cholesky)))
    inverse <- scale * t(scale * chol2inv(cholesky))
    list(
        value=value,
        rank=as.integer(rank),
        inverse=(inverse + t(inverse)) / 2,
        derivatives=derivatives
    )
}

.sparse_penalty_block_factor <- function(block, sp) {
    if (!length(block$S)) {
        return(list(
            value=0,
            rank=0L,
            inverse=matrix(0, 0, 0),
            derivatives=list()
        ))
    }
    .sparse_stable_penalty_block(
        block$S,
        vapply(block$sp_index, function(index) sp[[index]], numeric(1))
    )
}

.sparse_penalty_logdet <- function(blocks, sp) {
    value <- 0
    rank <- 0L
    for (block in blocks) {
        if (isTRUE(block$identity)) {
            value <- value + block$dimension *
                log(sp[[block$sp_index[[1L]]]])
            rank <- rank + block$dimension
            next
        }
        factored <- .sparse_penalty_block_factor(block, sp)
        value <- value + block$repetitions * factored$value
        rank <- rank + block$repetitions * factored$rank
    }
    list(value=value, rank=rank)
}

.sparse_penalty_logdet_score <- function(blocks, sp, penalty_count) {
    .sparse_penalty_logdet_derivatives(
        blocks, sp, penalty_count, hessian=FALSE
    )$score
}

# Returns the first and, unless `hessian = FALSE`, second derivatives of the
# penalty log pseudo-determinant with respect to log smoothing parameters.
# With P_j = T^-1 lambda_j S_j in the reduced coordinates of each block,
# d/drho_j = tr(P_j) and d2/drho_j drho_k = delta_jk tr(P_j) - tr(P_j P_k).
.sparse_penalty_logdet_derivatives <- function(
        blocks,
        sp,
        penalty_count,
        hessian=TRUE
) {
    score <- numeric(penalty_count)
    second <- if (hessian) matrix(0, penalty_count, penalty_count) else NULL
    for (block in blocks) {
        if (isTRUE(block$identity)) {
            index <- block$sp_index[[1L]]
            score[[index]] <- score[[index]] + block$dimension
            next
        }
        factored <- .sparse_penalty_block_factor(block, sp)
        if (!factored$rank) next
        products <- lapply(factored$derivatives, function(derivative) {
            factored$inverse %*% derivative
        })
        local_score <- vapply(products, function(value) {
            sum(diag(value))
        }, numeric(1))
        for (a in seq_along(block$sp_index)) {
            index_a <- block$sp_index[[a]]
            score[[index_a]] <- score[[index_a]] +
                block$repetitions * local_score[[a]]
            if (!hessian) next
            for (b in seq_len(a)) {
                index_b <- block$sp_index[[b]]
                cross <- sum(products[[b]] * t(products[[a]]))
                value <- block$repetitions * (
                    (if (a == b) local_score[[a]] else 0) - cross
                )
                second[index_a, index_b] <- second[index_a, index_b] + value
                if (index_a != index_b) {
                    second[index_b, index_a] <-
                        second[index_b, index_a] + value
                }
            }
        }
    }
    list(score=score, hessian=second)
}

# Refines a smoothing-parameter optimum with safeguarded Newton steps on the
# -2 REML criterion. `curvature(log_sp)` returns its exact `gradient` and
# `hessian`, and `objective(log_sp)` its value. Parameters returned by
# `boundary(hessian, log_sp)` and those pressed against a box bound stay
# fixed. Each step uses the Hessian with eigenvalues replaced by their
# absolute values, so negative curvature still gives a descent direction, is
# capped at `radius` in each coordinate, and is accepted only under an Armijo
# decrease, halving otherwise. When the gradient is negligible but curvature
# is negative, the step follows the most negative eigenvector instead. The
# phase stops when the predicted decrease is below `tolerance` and the free
# Hessian is positive definite.
.sparse_newton_refinement <- function(
        objective,
        curvature,
        log_sp,
        value,
        lower,
        upper,
        boundary=function(hessian, log_sp) integer(),
        max_steps=5L,
        radius=2,
        tolerance=1e-3,
        reporter=NULL,
        criterion_scale=function(value) max(1, abs(value))
) {
    steps <- list()
    status <- 'max_steps'
    improved <- FALSE
    definite_tolerance <- sqrt(.Machine$double.eps)
    for (iteration in seq_len(max_steps)) {
        local <- curvature(log_sp)
        if (is.null(local)) {
            status <- 'curvature_failed'
            break
        }
        gradient <- as.numeric(local$gradient)
        hessian <- (local$hessian + t(local$hessian)) / 2
        frozen <- boundary(hessian, log_sp)
        pressed <- which(
            (log_sp <= lower + 1e-8 & gradient > 0) |
                (log_sp >= upper - 1e-8 & gradient < 0)
        )
        free <- setdiff(seq_along(log_sp), c(frozen, pressed))
        if (!length(free)) {
            status <- 'no_free_parameters'
            break
        }
        decomposition <- eigen(hessian[free, free, drop=FALSE], symmetric=TRUE)
        eigenvalues <- decomposition$values
        floor <- max(1e-8, 1e-8 * max(abs(eigenvalues)))
        rotated <- drop(crossprod(decomposition$vectors, gradient[free]))
        magnitudes <- pmax(abs(eigenvalues), floor)
        predicted <- 0.5 * sum(rotated^2 / magnitudes)
        definite <- min(eigenvalues) > definite_tolerance
        record <- data.frame(
            iteration=iteration,
            criterion=value,
            max_gradient=max(abs(gradient[free])),
            predicted_decrease=predicted,
            min_eigenvalue=min(eigenvalues),
            free=length(free),
            frozen=length(frozen) + length(pressed),
            step='none',
            stringsAsFactors=FALSE
        )
        if (predicted < tolerance && definite) {
            steps[[length(steps) + 1L]] <- record
            status <- 'converged'
            break
        }
        directions <- if (predicted >= tolerance) {
            step <- -drop(decomposition$vectors %*% (rotated / magnitudes))
            list(list(step=step, kind='newton'))
        } else {
            negative <- decomposition$vectors[, which.min(eigenvalues)]
            list(
                list(step=negative, kind='negative_curvature'),
                list(step=-negative, kind='negative_curvature')
            )
        }
        accepted <- NULL
        for (direction in directions) {
            step <- direction$step
            largest <- max(abs(step))
            if (largest > radius) step <- step * radius / largest
            length_scale <- 1
            for (halving in 0:10) {
                trial <- log_sp
                trial[free] <- pmin(upper[free], pmax(
                    lower[free],
                    log_sp[free] + length_scale * step
                ))
                change <- trial - log_sp
                trial_value <- objective(trial)
                required <- if (identical(direction$kind, 'newton')) {
                    value + 1e-4 * sum(gradient * change)
                } else value - 1e-8 * criterion_scale(value)
                if (is.finite(trial_value) && trial_value < required) {
                    accepted <- list(
                        log_sp=trial,
                        value=trial_value,
                        kind=direction$kind
                    )
                    break
                }
                length_scale <- length_scale / 2
            }
            if (!is.null(accepted)) break
        }
        if (is.null(accepted)) {
            steps[[length(steps) + 1L]] <- record
            status <- 'no_improvement'
            break
        }
        record$step <- accepted$kind
        steps[[length(steps) + 1L]] <- record
        if (!is.null(reporter)) {
            reporter$emit(
                1L,
                'Newton step',
                iteration=iteration,
                step=accepted$kind,
                criterion=format(accepted$value, digits=12),
                decrease=format(value - accepted$value, digits=4),
                max_gradient=format(record$max_gradient, digits=4),
                min_eigenvalue=format(record$min_eigenvalue, digits=4)
            )
        }
        log_sp <- accepted$log_sp
        value <- accepted$value
        improved <- TRUE
    }
    list(
        log_sp=log_sp,
        value=value,
        improved=improved,
        status=status,
        steps=if (length(steps)) do.call(rbind, steps) else NULL
    )
}

.sparse_matrix_keys <- function(row, column, dimension) {
    # Matrix indices are 32-bit integers, but their column-major linear key
    # can exceed .Machine$integer.max for quite ordinary mixed models. IEEE
    # doubles represent every integer exactly up to 2^53, far beyond Matrix's
    # current dimensional limits.
    as.double(row) + as.double(dimension) * as.double(column)
}


.sparse_logdet_score <- function(factor, derivative, chunk_size=64L) {
    columns <- which(Matrix::colSums(abs(derivative)) != 0)
    if (!length(columns)) return(0)
    total <- 0
    for (start in seq.int(1L, length(columns), by=chunk_size)) {
        end <- min(length(columns), start + chunk_size - 1L)
        selected <- columns[start:end]
        solved <- .cdr_factor_solve(
            factor,
            derivative[, selected, drop=FALSE]
        )
        diagonal_block <- as.matrix(solved[selected, , drop=FALSE])
        total <- total + sum(diag(diagonal_block))
    }
    total
}

.sparse_penalty_supports <- function(components) {
    lapply(components, function(component) {
        which(Matrix::colSums(abs(component)) != 0)
    })
}

.cdrgam_memory_number <- function(value, default_multiplier=1) {
    if (!length(value) || is.na(value[[1L]])) return(NA_real_)
    value <- trimws(as.character(value[[1L]]))
    if (!nzchar(value) || value %in% c('max', 'unlimited')) return(Inf)
    matched <- regexec(
        '^([0-9]+(?:\\.[0-9]+)?)[[:space:]]*([KMGTPE]?)B?$',
        value,
        ignore.case=TRUE
    )
    pieces <- regmatches(value, matched)[[1L]]
    if (!length(pieces)) return(NA_real_)
    units <- c(K=1, M=2, G=3, T=4, P=5, E=6)
    suffix <- toupper(pieces[[3L]])
    multiplier <- if (nzchar(suffix)) 1024^units[[suffix]] else {
        default_multiplier
    }
    as.numeric(pieces[[2L]]) * multiplier
}

.cdrgam_read_memory_value <- function(path, default_multiplier=1) {
    if (!file.exists(path)) return(NA_real_)
    value <- tryCatch(readLines(path, n=1L, warn=FALSE), error=function(e) '')
    .cdrgam_memory_number(value, default_multiplier=default_multiplier)
}

.cdrgam_proc_memory <- function(field) {
    lines <- tryCatch(
        suppressWarnings(readLines('/proc/self/status', warn=FALSE)),
        error=function(e) character()
    )
    line <- grep(paste0('^', field, ':'), lines, value=TRUE)
    if (!length(line)) return(NA_real_)
    .cdrgam_memory_number(
        sub(paste0('^', field, ':[[:space:]]*'), '', line[[1L]]),
        default_multiplier=1024
    )
}

# Evaluates `expr` and reports how far resident memory rose above its
# starting level while it ran. Linux resets the peak-resident counter when
# "5" is written to /proc/self/clear_refs; where that fails, `bytes` is NA.
.cdrgam_measure_peak_growth <- function(expr) {
    reset <- tryCatch({
        writeLines('5', '/proc/self/clear_refs')
        TRUE
    }, error=function(e) FALSE, warning=function(w) FALSE)
    baseline <- .cdrgam_proc_memory('VmRSS')
    value <- expr
    peak <- .cdrgam_proc_memory('VmHWM')
    bytes <- if (reset && is.finite(baseline) && is.finite(peak)) {
        max(0, peak - baseline)
    } else NA_real_
    list(value=value, bytes=bytes)
}

.cdrgam_r_memory <- function() {
    usage <- tryCatch(gc(), error=function(error) NULL)
    if (is.null(usage) || ncol(usage) < 2L) return(NA_real_)
    bytes <- sum(usage[, 2L]) * 1024^2
    if (is.finite(bytes) && bytes >= 0) bytes else NA_real_
}

.cdrgam_cgroup_memory_directories <- function() {
    directories <- '/sys/fs/cgroup'
    entries <- tryCatch(
        suppressWarnings(readLines('/proc/self/cgroup', warn=FALSE)),
        error=function(e) character()
    )
    for (entry in entries) {
        fields <- strsplit(entry, ':', fixed=TRUE)[[1L]]
        if (length(fields) != 3L) next
        relative <- sub('^/+', '', fields[[3L]])
        if (!nzchar(fields[[2L]])) {
            directories <- c(
                directories,
                file.path('/sys/fs/cgroup', relative)
            )
        } else if ('memory' %in% strsplit(fields[[2L]], ',', fixed=TRUE)[[1L]]) {
            directories <- c(
                directories,
                file.path('/sys/fs/cgroup/memory', relative)
            )
        }
    }
    unique(normalizePath(directories, mustWork=FALSE))
}

.cdrgam_memory_availability <- function() {
    candidates <- list()
    add_candidate <- function(source, limit, used, available=NULL) {
        if (is.null(available)) available <- limit - used
        if (!is.finite(available)) return(invisible(NULL))
        available <- max(0, available)
        candidates[[length(candidates) + 1L]] <<- list(
            source=source,
            limit_bytes=limit,
            used_bytes=used,
            available_bytes=available
        )
        invisible(NULL)
    }

    process_rss <- .cdrgam_proc_memory('VmRSS')
    process_memory <- if (is.finite(process_rss)) {
        process_rss
    } else {
        .cdrgam_r_memory()
    }
    override <- getOption('cdrgam.memory_limit_bytes', NA_real_)
    if (is.numeric(override) && length(override) == 1L &&
            is.finite(override) && override > 0 && is.finite(process_memory)) {
        add_candidate('option', as.numeric(override), process_memory)
    }

    for (directory in .cdrgam_cgroup_memory_directories()) {
        current <- directory
        root <- normalizePath('/sys/fs/cgroup', mustWork=FALSE)
        repeat {
            v2_limit <- .cdrgam_read_memory_value(file.path(current, 'memory.max'))
            v2_used <- .cdrgam_read_memory_value(file.path(current, 'memory.current'))
            if (is.finite(v2_limit) && is.finite(v2_used)) {
                add_candidate('cgroup-v2', v2_limit, v2_used)
            }
            v1_limit <- .cdrgam_read_memory_value(
                file.path(current, 'memory.limit_in_bytes')
            )
            v1_used <- .cdrgam_read_memory_value(
                file.path(current, 'memory.usage_in_bytes')
            )
            if (is.finite(v1_limit) && is.finite(v1_used)) {
                add_candidate('cgroup-v1', v1_limit, v1_used)
            }
            parent <- dirname(current)
            if (identical(current, root) || identical(parent, current) ||
                    !startsWith(parent, root)) break
            current <- parent
        }
    }

    slurm_limit <- .cdrgam_memory_number(
        Sys.getenv('SLURM_MEM_PER_NODE'),
        default_multiplier=1024^2
    )
    if (!is.finite(slurm_limit)) {
        per_cpu <- .cdrgam_memory_number(
            Sys.getenv('SLURM_MEM_PER_CPU'),
            default_multiplier=1024^2
        )
        cpus <- suppressWarnings(as.numeric(Sys.getenv('SLURM_CPUS_ON_NODE')))
        if (is.finite(per_cpu) && is.finite(cpus) && cpus > 0) {
            slurm_limit <- per_cpu * cpus
        }
    }
    if (is.finite(slurm_limit) && is.finite(process_rss)) {
        add_candidate('slurm', slurm_limit, process_rss)
    }

    meminfo <- tryCatch(
        suppressWarnings(readLines('/proc/meminfo', warn=FALSE)),
        error=function(e) character()
    )
    available_line <- grep('^MemAvailable:', meminfo, value=TRUE)
    total_line <- grep('^MemTotal:', meminfo, value=TRUE)
    if (length(available_line)) {
        available <- .cdrgam_memory_number(
            sub('^MemAvailable:[[:space:]]*', '', available_line[[1L]]),
            default_multiplier=1024
        )
        total <- if (length(total_line)) {
            .cdrgam_memory_number(
                sub('^MemTotal:[[:space:]]*', '', total_line[[1L]]),
                default_multiplier=1024
            )
        } else {
            NA_real_
        }
        if (is.finite(available)) {
            add_candidate(
                'system',
                total,
                if (is.finite(total)) total - available else NA_real_,
                available=available
            )
        }
    }

    if (!length(candidates)) {
        return(list(
            source='unknown',
            limit_bytes=NA_real_,
            used_bytes=NA_real_,
            available_bytes=NA_real_
        ))
    }
    candidates[[which.min(vapply(
        candidates,
        `[[`,
        numeric(1),
        'available_bytes'
    ))]]
}

# Estimates the memory that .sparse_selected_inverse_traces() allocates on top
# of the factor and penalty components that are already resident. U is the
# union of penalty supports, w the widest column batch, m the widest support,
# n the coefficient dimension, and P the number of penalties. Held across all
# batches: the local penalty blocks, P derivative directions on U, and one U x
# w block of inverse columns. Transient, whichever is largest: the n x P
# right-hand side and its solution, the dense n x w unit solve and its copy,
# or the per-penalty U x w and m x w products inside a batch.
.sparse_analytic_hessian_memory <- function(
        supports,
        dimension,
        chunk_size,
        components=NULL
) {
    union_count <- as.double(length(unique(unlist(supports, use.names=FALSE))))
    penalty_count <- as.double(length(supports))
    widest_support <- if (length(supports)) {
        as.double(max(lengths(supports)))
    } else {
        0
    }
    dimension <- as.double(dimension)
    if (is.null(components)) {
        width <- widest_support
        component_nonzeros <- sum(as.double(lengths(supports))^2)
    } else {
        width <- as.double(.sparse_trace_batch_width(
            .sparse_trace_batches(components, supports, chunk_size)
        ))
        component_nonzeros <- sum(vapply(components, function(component) {
            as.double(Matrix::nnzero(component))
        }, numeric(1)))
    }
    retained_elements <- union_count * width
    retained_bytes <- 8 * (retained_elements + penalty_count * union_count) +
        12 * component_nonzeros
    transient_bytes <- 8 * max(
        3 * dimension * penalty_count,
        2 * dimension * width + retained_elements,
        retained_elements + 5 * widest_support * width
    )
    list(
        retained_elements=retained_elements,
        retained_bytes=retained_bytes,
        transient_bytes=transient_bytes,
        estimated_peak_bytes=retained_bytes + transient_bytes
    )
}

.sparse_select_hessian_method <- function(
        requested,
        supports,
        dimension,
        chunk_size,
        memory=.cdrgam_memory_availability(),
        components=NULL
) {
    estimate <- .sparse_analytic_hessian_memory(
        supports,
        dimension,
        chunk_size,
        components=components
    )
    available <- memory$available_bytes
    # The estimate counts every array the streamed traces allocate, so the
    # budget only leaves room for R copies and CHOLMOD workspace.
    reserve <- 1024^3
    budget <- if (is.finite(available)) {
        max(0, min(0.75 * available, available - reserve))
    } else {
        NA_real_
    }
    if (!identical(requested, 'auto')) {
        method <- requested
        reason <- 'explicit Hessian method'
    } else if (!is.finite(budget)) {
        method <- 'gradient'
        reason <- 'available memory could not be determined'
    } else if (estimate$estimated_peak_bytes <= budget) {
        method <- 'analytic'
        reason <- 'analytic Hessian fits the automatic memory budget'
    } else {
        method <- 'gradient'
        reason <- 'analytic Hessian exceeds the automatic memory budget'
    }
    c(
        list(
            policy_version=2L,
            requested=requested,
            method=method,
            reason=reason,
            memory_source=memory$source,
            memory_limit_bytes=memory$limit_bytes,
            memory_used_bytes=memory$used_bytes,
            memory_available_bytes=available,
            memory_budget_bytes=budget
        ),
        estimate
    )
}

.sparse_analytic_hessian_element_limit <- function(requested, selection) {
    if (identical(requested, 'auto') &&
            identical(selection$method, 'analytic')) {
        max(1, selection$retained_elements)
    } else {
        getOption('cdrgam.max_analytic_hessian_elements', 2e8)
    }
}

.sparse_trace_rhs_count <- function(supports) {
    if (!length(supports)) return(0L)
    unique_supports <- list()
    for (support in supports) {
        if (!any(vapply(
            unique_supports,
            identical,
            logical(1),
            y=support
        ))) {
            unique_supports[[length(unique_supports) + 1L]] <- support
        }
    }
    sum(lengths(unique_supports))
}

.sparse_schur_trace_plan <- function(layout, components) {
    dimension <- nrow(components[[1L]])
    block_count <- length(layout$blocks)
    block_label <- integer(dimension)
    block_position <- integer(dimension)
    core_position <- integer(dimension)
    core_position[layout$core] <- seq_along(layout$core)
    for (g in seq_len(block_count)) {
        indices <- layout$blocks[[g]]
        block_label[indices] <- g
        block_position[indices] <- seq_along(indices)
    }
    core <- vector('list', length(components))
    blocks <- vector('list', block_count)
    for (component_index in seq_along(components)) {
        triplet <- methods::as(
            methods::as(components[[component_index]], 'generalMatrix'),
            'TsparseMatrix'
        )
        rows <- methods::slot(triplet, 'i') + 1L
        columns <- methods::slot(triplet, 'j') + 1L
        values <- methods::slot(triplet, 'x')
        row_blocks <- block_label[rows]
        column_blocks <- block_label[columns]
        if (any(row_blocks != column_blocks & values != 0)) return(NULL)
        core_entries <- row_blocks == 0L
        core[[component_index]] <- list(
            i=core_position[rows[core_entries]],
            j=core_position[columns[core_entries]],
            x=values[core_entries]
        )
        block_entries <- which(row_blocks > 0L & values != 0)
        if (!length(block_entries)) next
        by_block <- split(block_entries, row_blocks[block_entries])
        for (block_name in names(by_block)) {
            selected <- by_block[[block_name]]
            g <- as.integer(block_name)
            blocks[[g]][[length(blocks[[g]]) + 1L]] <- list(
                component=component_index,
                i=block_position[rows[selected]],
                j=block_position[columns[selected]],
                x=values[selected]
            )
        }
    }
    list(core=core, blocks=blocks)
}

.sparse_schur_logdet_scores <- function(factor, plan, sp) {
    core_inverse <- chol2inv(factor$core_cholesky)
    scores <- numeric(length(plan$core))
    for (i in seq_along(plan$core)) {
        entries <- plan$core[[i]]
        if (length(entries$x)) {
            scores[[i]] <- sum(
                core_inverse[cbind(entries$i, entries$j)] * entries$x
            )
        }
    }
    batched_option <- getOption('cdrgam.batched_schur_trace')
    blas <- unname(extSoftVersion()[['BLAS']])
    accelerated_blas <- length(blas) == 1L && !is.na(blas) && grepl(
        'openblas|mkl|blis|accelerate|atlas',
        tolower(blas)
    )
    batched <- !is.null(factor$transfer) && if (is.null(batched_option)) {
        accelerated_blas
    } else {
        isTRUE(batched_option)
    }
    transformed <- if (batched) core_inverse %*% factor$transfer else NULL
    offset <- 0L
    for (g in seq_along(factor$blocks)) {
        entries <- plan$blocks[[g]]
        dimension <- length(factor$blocks[[g]])
        columns <- offset + seq_len(dimension)
        offset <- offset + dimension
        if (!length(entries)) next
        block_inverse <- chol2inv(factor$block_cholesky[[g]])
        if (batched) {
            local_transfer <- factor$transfer[, columns, drop=FALSE]
            block_inverse <- block_inverse + crossprod(
                local_transfer,
                transformed[, columns, drop=FALSE]
            )
        } else if (!is.null(factor$transfer)) {
            local_transfer <- t(factor$transfer[, columns, drop=FALSE])
            support <- which(colSums(abs(local_transfer)) != 0)
            if (length(support)) {
                local_transfer <- local_transfer[, support, drop=FALSE]
                block_inverse <- block_inverse + local_transfer %*%
                    core_inverse[support, support, drop=FALSE] %*%
                    t(local_transfer)
            }
        } else {
            local_transfer <- block_inverse %*% t(factor$cross[[g]])
            support <- which(colSums(abs(local_transfer)) != 0)
            if (length(support)) {
                local_transfer <- local_transfer[, support, drop=FALSE]
                block_inverse <- block_inverse + local_transfer %*%
                    core_inverse[support, support, drop=FALSE] %*%
                    t(local_transfer)
            }
        }
        for (record in entries) {
            scores[[record$component]] <- scores[[record$component]] + sum(
                block_inverse[cbind(record$i, record$j)] * record$x
            )
        }
    }
    sp * scores
}

.sparse_optimizer_selection <- function(
        gradient_requested,
        outer_optimizer_requested,
        trace_method,
        factor,
        objective_seconds,
        exact_trace_rhs,
        penalty_count,
        gradient_workers,
        dimension,
        saved=NULL,
        measured_objective_seconds=NULL,
        measured_exact_seconds=NULL
) {
    # Measured times replace the structural estimates below. The first
    # objective evaluation includes one-time setup and is several times
    # slower than later ones, and the Schur cost ratio assumes an evaluation
    # costs about one core factorization, which does not hold when many
    # blocks surround a small core.
    if (length(measured_objective_seconds) == 1L &&
            is.finite(measured_objective_seconds)) {
        objective_seconds <- measured_objective_seconds
    }
    finite_evaluations <- 2 * penalty_count
    predicted_finite_seconds <- objective_seconds * finite_evaluations /
        max(1L, gradient_workers)
    schur_trace <- identical(trace_method, 'schur_inverse') &&
        inherits(factor, 'cdrgam_schur_factor')
    core_dimension <- if (schur_trace) length(factor$core) else NA_integer_
    block_count <- if (schur_trace) length(factor$blocks) else 0L
    block_dimensions <- if (schur_trace) lengths(factor$blocks) else integer()
    block_connections <- if (schur_trace) {
        if (!is.null(factor$block_connections)) {
            factor$block_connections
        } else {
            vapply(factor$cross, function(cross) {
                sum(rowSums(abs(cross)) != 0)
            }, integer(1))
        }
    } else {
        integer()
    }
    block_work <- if (schur_trace) sum(
        block_dimensions * block_connections^2 +
            block_dimensions^2 * block_connections + block_dimensions^3
    ) else 0
    core_factor_work <- if (schur_trace) {
        max(as.double(core_dimension)^3 / 3, 1)
    } else {
        NA_real_
    }
    exact_cost_ratio <- if (schur_trace) {
        max(1, 2 + block_work / core_factor_work)
    } else {
        max(1, exact_trace_rhs / 64)
    }
    predicted_exact_seconds <- objective_seconds * exact_cost_ratio
    if (length(measured_exact_seconds) &&
            all(is.finite(measured_exact_seconds))) {
        predicted_exact_seconds <- stats::median(measured_exact_seconds)
    }
    exact_core_bytes <- if (schur_trace) {
        8 * as.double(core_dimension)^2
    } else {
        0
    }
    exact_memory_limit <- 4 * 1024^3
    exact_memory_ok <- exact_core_bytes <= exact_memory_limit
    compact_exact_trace <- exact_trace_rhs <= max(512L, 64L * penalty_count)

    saved_gradient <- if (is.list(saved) && identical(
        saved$policy_version, 1L
    )) saved$gradient else NULL
    saved_exact_seconds <- if (is.list(saved)) {
        saved$measured_exact_seconds
    } else {
        NULL
    }
    saved_exact_seconds <- c(saved_exact_seconds, measured_exact_seconds)
    reuse_saved <- identical(gradient_requested, 'auto') &&
        length(saved_gradient) == 1L &&
        saved_gradient %in% c('exact', 'finite')
    if (reuse_saved) {
        gradient <- saved_gradient
        reason <- 'checkpoint resolution reused'
    } else if (!identical(gradient_requested, 'auto')) {
        gradient <- gradient_requested
        reason <- 'explicit gradient'
    } else if (identical(outer_optimizer_requested, 'bfgs_trust')) {
        gradient <- 'exact'
        reason <- 'explicit trust optimizer requires exact gradients'
    } else if (!exact_memory_ok) {
        gradient <- 'finite'
        reason <- 'predicted exact-gradient memory exceeds automatic limit'
    } else if (compact_exact_trace) {
        gradient <- 'exact'
        reason <- 'exact trace has compact penalty support'
    } else if (predicted_exact_seconds <= predicted_finite_seconds) {
        gradient <- 'exact'
        reason <- 'predicted exact gradient is no slower than finite differences'
    } else {
        gradient <- 'finite'
        reason <- 'predicted finite differences are faster'
    }
    outer_optimizer <- if (identical(outer_optimizer_requested, 'auto')) {
        if (identical(gradient, 'exact')) 'bfgs_trust' else 'lbfgsb'
    } else {
        outer_optimizer_requested
    }
    if (identical(outer_optimizer, 'bfgs_trust') &&
            !identical(gradient, 'exact')) {
        stop('Internal optimizer selection produced an invalid trust gradient')
    }
    list(
        policy_version=1L,
        gradient=gradient,
        outer_optimizer=outer_optimizer,
        reason=reason,
        objective_seconds=objective_seconds,
        predicted_exact_seconds=predicted_exact_seconds,
        predicted_finite_seconds=predicted_finite_seconds,
        exact_cost_ratio=exact_cost_ratio,
        exact_core_bytes=exact_core_bytes,
        exact_memory_limit=exact_memory_limit,
        exact_memory_ok=exact_memory_ok,
        exact_trace_rhs=exact_trace_rhs,
        compact_exact_trace=compact_exact_trace,
        system_dimension=dimension,
        finite_difference_evaluations=finite_evaluations,
        schur_trace=schur_trace,
        schur_core_dimension=core_dimension,
        schur_block_count=block_count,
        schur_block_dimension_max=if (block_count) {
            max(block_dimensions)
        } else {
            0L
        },
        schur_block_connection_mean=if (block_count) {
            mean(block_connections)
        } else {
            NA_real_
        },
        schur_block_connection_max=if (block_count) {
            max(block_connections)
        } else {
            NA_integer_
        },
        measured_exact_seconds=saved_exact_seconds,
        median_exact_seconds=if (length(saved_exact_seconds)) {
            stats::median(saved_exact_seconds)
        } else {
            NA_real_
        }
    )
}

.sparse_logdet_scores <- function(
        factor,
        components,
        sp,
        supports=.sparse_penalty_supports(components),
        chunk_size=64L,
        schur_plan=NULL,
        workers=1L
) {
    count <- length(components)
    if (!count) return(numeric())
    if (!is.null(schur_plan) && inherits(factor, 'cdrgam_schur_factor')) {
        return(.sparse_schur_logdet_scores(factor, schur_plan, sp))
    }
    scores <- numeric(count)
    groups <- list()
    for (i in seq_len(count)) {
        match_index <- which(vapply(
            groups,
            function(group) identical(supports[[group[[1L]]]], supports[[i]]),
            logical(1)
        ))
        if (length(match_index)) {
            groups[[match_index[[1L]]]] <- c(groups[[match_index[[1L]]]], i)
        } else {
            groups[[length(groups) + 1L]] <- i
        }
    }

    dimension <- nrow(components[[1L]])
    workers <- min(
        .cdrgam_positive_integer(workers, 'trace worker count'),
        ceiling(dimension / chunk_size)
    )
    for (group in groups) {
        support <- supports[[group[[1L]]]]
        if (!length(support)) next
        if (length(group) == 1L && workers == 1L) {
            i <- group[[1L]]
            scores[[i]] <- sp[[i]] * .sparse_logdet_score(
                factor,
                components[[i]],
                chunk_size=chunk_size
            )
            next
        }
        starts <- seq.int(1L, length(support), by=chunk_size)
        worker_count <- min(workers, length(starts))
        assignments <- split(
            seq_along(starts),
            rep(seq_len(worker_count), length.out=length(starts))
        )
        evaluate <- function(indices) {
            partial <- numeric(length(group))
            for (start_index in indices) {
                start <- starts[[start_index]]
                end <- min(length(support), start + chunk_size - 1L)
                selected <- support[start:end]
                selector <- Matrix::sparseMatrix(
                    i=selected,
                    j=seq_along(selected),
                    x=1,
                    dims=c(dimension, length(selected))
                )
                solved <- .cdr_factor_solve(factor, selector)
                inverse_columns <- as.matrix(solved[support, , drop=FALSE])
                for (position in seq_along(group)) {
                    i <- group[[position]]
                    derivative_columns <- as.matrix(
                        components[[i]][support, selected, drop=FALSE]
                    )
                    partial[[position]] <- partial[[position]] + sp[[i]] *
                        sum(inverse_columns * derivative_columns)
                }
            }
            partial
        }
        partials <- if (worker_count > 1L &&
                .Platform$OS.type != 'windows') {
            parallel::mclapply(
                assignments, evaluate, mc.cores=worker_count,
                mc.preschedule=FALSE
            )
        } else lapply(assignments, evaluate)
        missing <- which(!vapply(
            partials,
            function(value) is.numeric(value) &&
                length(value) == length(group) && all(is.finite(value)),
            logical(1)
        ))
        if (length(missing)) {
            stop(
                'Exact trace worker ', missing[[1L]],
                ' did not return a finite result; it may have exceeded ',
                'its memory limit'
            )
        }
        totals <- Reduce(`+`, partials)
        for (position in seq_along(group)) {
            scores[[group[[position]]]] <- totals[[position]]
        }
    }
    scores
}

.cdrgam_sparse_exact_score_batch <- function(
        factor,
        coefficients,
        penalty_derivatives,
        penalty_scores,
        likelihood_derivatives,
        quadratic_scale=1,
        trace_workers=1L,
        likelihood_traces=NULL,
        trace_factor=factor
) {
    # `factor` gives the coefficient derivatives -A^-1 D_k beta and
    # `trace_factor` the traces of the log-determinant. They differ when a
    # Laplace approximation uses a Hessian other than the one that defines
    # the inner optimality condition, such as gaulss expected information.
    if (!length(penalty_derivatives) ||
            length(penalty_derivatives) != length(penalty_scores)) {
        stop('Exact-score batches require matching penalty derivatives and scores')
    }
    started <- proc.time()[['elapsed']]
    right_hand_sides <- do.call(cbind, lapply(penalty_derivatives, function(x) {
        as.numeric(x %*% coefficients)
    }))
    rhs_seconds <- proc.time()[['elapsed']] - started
    started <- proc.time()[['elapsed']]
    coefficient_derivatives <- -as.matrix(.cdr_factor_solve(
        factor,
        right_hand_sides
    ))
    solve_seconds <- proc.time()[['elapsed']] - started
    dimension <- nrow(penalty_derivatives[[1L]])
    trace_chunk_size <- .cdrgam_sparse_trace_chunk_size(
        dimension, trace_workers
    )
    # A trace kernel gives tr(A^{-1} dH_k) directly; the selected-inverse
    # pass then needs only the sparse penalty derivatives.
    started <- proc.time()[['elapsed']]
    traced <- if (is.null(likelihood_traces)) NULL else {
        likelihood_traces(coefficient_derivatives)
    }
    if (!is.null(traced)) {
        likelihood_seconds <- proc.time()[['elapsed']] - started
        if (length(traced) != length(penalty_derivatives)) {
            stop('The likelihood trace kernel returned the wrong batch size')
        }
        started <- proc.time()[['elapsed']]
        determinant_scores <- as.numeric(traced) + .sparse_logdet_scores(
            trace_factor,
            penalty_derivatives,
            rep.int(1, length(penalty_derivatives)),
            chunk_size=trace_chunk_size,
            workers=trace_workers
        )
        trace_seconds <- proc.time()[['elapsed']] - started
        direction_workers <- 1
        design_cache_bytes <- 0
    } else {
        started <- proc.time()[['elapsed']]
        likelihood <- likelihood_derivatives(coefficient_derivatives)
        likelihood_seconds <- proc.time()[['elapsed']] - started
        direction_workers <- attr(likelihood, 'direction_workers', exact=TRUE)
        design_cache_bytes <- attr(likelihood, 'design_cache_bytes', exact=TRUE)
        if (length(likelihood) != length(penalty_derivatives)) {
            stop('The likelihood derivative kernel returned the wrong batch size')
        }
        system_derivatives <- Map(function(likelihood_part, penalty_part) {
            Matrix::forceSymmetric(
                likelihood_part + penalty_part,
                uplo='U'
            )
        }, likelihood, penalty_derivatives)
        started <- proc.time()[['elapsed']]
        determinant_scores <- .sparse_logdet_scores(
            trace_factor,
            system_derivatives,
            rep.int(1, length(system_derivatives)),
            supports=rep(list(seq_len(dimension)), length(system_derivatives)),
            chunk_size=trace_chunk_size,
            workers=trace_workers
        )
        trace_seconds <- proc.time()[['elapsed']] - started
    }
    started <- proc.time()[['elapsed']]
    output <- vapply(seq_along(penalty_derivatives), function(index) {
        as.numeric(Matrix::crossprod(
            coefficients,
            penalty_derivatives[[index]] %*% coefficients
        )) * quadratic_scale + determinant_scores[[index]] -
            penalty_scores[[index]]
    }, numeric(1))
    attr(output, 'timing') <- c(
        rhs=rhs_seconds,
        coefficient_solve=solve_seconds,
        likelihood_derivatives=likelihood_seconds,
        likelihood_direction_workers=if (is.null(direction_workers)) {
            1
        } else direction_workers,
        likelihood_design_cache_mb=if (is.null(design_cache_bytes)) {
            0
        } else design_cache_bytes / 1024^2,
        selected_inverse_trace=trace_seconds,
        trace_chunk_size=trace_chunk_size,
        quadratic=proc.time()[['elapsed']] - started
    )
    output
}

# Groups penalties that share a support and splits each support into column
# batches. A batch is a union of connected components of the combined sparsity
# pattern of every penalty on that support, so each penalty maps the batch's
# columns into the batch's rows. Components are packed up to `chunk_size`
# columns; a larger component forms its own batch.
.sparse_trace_batches <- function(components, supports, chunk_size) {
    chunk_size <- max(1L, as.integer(chunk_size))
    keys <- vapply(supports, function(support) {
        paste(support, collapse=',')
    }, character(1))
    groups <- list()
    for (key in unique(keys[lengths(supports) > 0L])) {
        penalties <- which(keys == key)
        support <- supports[[penalties[[1L]]]]
        size <- length(support)
        labels <- seq_len(size)
        if (!is.null(components)) {
            rows <- integer()
            columns <- integer()
            for (j in penalties) {
                local <- methods::as(
                    components[[j]][support, support, drop=FALSE],
                    'TsparseMatrix'
                )
                nonzero <- local@x != 0
                rows <- c(rows, local@i[nonzero] + 1L)
                columns <- c(columns, local@j[nonzero] + 1L)
            }
            off_diagonal <- rows != columns
            rows <- rows[off_diagonal]
            columns <- columns[off_diagonal]
            nodes <- c(rows, columns)
            repeat {
                if (!length(nodes)) break
                minimum <- pmin(labels[rows], labels[columns])
                values <- c(minimum, minimum)
                order_index <- order(nodes, values)
                first <- !duplicated(nodes[order_index])
                updated <- labels
                touched <- nodes[order_index][first]
                updated[touched] <- pmin(
                    updated[touched],
                    values[order_index][first]
                )
                repeat {
                    jumped <- updated[updated]
                    if (identical(jumped, updated)) break
                    updated <- jumped
                }
                if (identical(updated, labels)) break
                labels <- updated
            }
        } else {
            labels <- rep.int(1L, size)
        }
        members <- split(seq_len(size), labels)
        batches <- list()
        current <- integer()
        for (member in members) {
            if (length(current) &&
                    length(current) + length(member) > chunk_size) {
                batches[[length(batches) + 1L]] <- support[current]
                current <- integer()
            }
            current <- c(current, member)
        }
        if (length(current)) {
            batches[[length(batches) + 1L]] <- support[current]
        }
        groups[[length(groups) + 1L]] <- list(
            penalties=penalties,
            batches=batches
        )
    }
    groups
}

.sparse_trace_batch_width <- function(groups) {
    widths <- unlist(lapply(groups, function(group) {
        lengths(group$batches)
    }), use.names=FALSE)
    if (length(widths)) max(widths) else 0L
}

# Computes the selected-inverse quantities shared by the analytic profiled
# Hessian and the exact GCV gradient. With A the penalized system, D_j =
# sp_j * S_j, and Z = A^{-1}, it returns tr(A^{-1} D_j), the symmetric matrix
# tr(A^{-1} D_i A^{-1} D_j), and A^{-1} D_j beta on the union of supports.
#
# The traces are accumulated from column batches Z[, c] of one support at a
# time, using tr(A^{-1} D_i A^{-1} D_j) = sum((D_i Z[s_i, s_j] D_j) * Z[s_i,
# s_j]). Only one batch is held at once, so memory scales with the union size
# times the batch width.
.sparse_selected_inverse_traces <- function(
        factor,
        sp,
        components,
        supports,
        coefficients,
        chunk_size,
        element_limit,
        limit_message
) {
    penalty_count <- length(components)
    union_support <- sort(unique(unlist(supports, use.names=FALSE)))
    union_count <- length(union_support)
    support_positions <- lapply(supports, match, table=union_support)
    groups <- .sparse_trace_batches(components, supports, chunk_size)
    working_elements <- as.double(union_count) *
        .sparse_trace_batch_width(groups)
    if (!is.numeric(element_limit) || length(element_limit) != 1L ||
            !is.finite(element_limit) || element_limit < 1) {
        stop(limit_message$invalid)
    }
    if (working_elements > element_limit) {
        stop(
            limit_message$prefix,
            format(working_elements, scientific=FALSE, big.mark=','),
            ' selected-inverse elements at once; the current limit is ',
            format(element_limit, scientific=FALSE, big.mark=','),
            '. ', limit_message$fallback, ' or raise option ',
            'cdrgam.max_analytic_hessian_elements explicitly.'
        )
    }
    dimension <- length(coefficients)
    local_derivatives <- lapply(seq_len(penalty_count), function(i) {
        support <- supports[[i]]
        sp[[i]] * components[[i]][support, support, drop=FALSE]
    })
    local_rhs <- lapply(seq_len(penalty_count), function(i) {
        as.numeric(local_derivatives[[i]] %*% coefficients[supports[[i]]])
    })
    coefficient_derivatives <- lapply(
        seq_len(penalty_count),
        function(i) numeric(union_count)
    )
    active <- which(lengths(supports) > 0L)
    if (length(active)) {
        rhs <- matrix(0, dimension, length(active))
        for (k in seq_along(active)) {
            rhs[supports[[active[[k]]]], k] <- local_rhs[[active[[k]]]]
        }
        solved <- as.matrix(.cdr_factor_solve(factor, rhs))
        for (k in seq_along(active)) {
            coefficient_derivatives[[active[[k]]]] <-
                as.numeric(solved[union_support, k])
        }
    }
    system_scores <- numeric(penalty_count)
    trace_cross <- matrix(0, penalty_count, penalty_count)
    for (group in groups) {
        for (columns in group$batches) {
            width <- length(columns)
            unit <- Matrix::sparseMatrix(
                i=columns,
                j=seq_len(width),
                x=1,
                dims=c(dimension, width)
            )
            inverse_columns <- as.matrix(
                .cdr_factor_solve(factor, unit)[union_support, , drop=FALSE]
            )
            column_positions <- match(columns, union_support)
            for (j in group$penalties) {
                batch_positions <- match(columns, supports[[j]])
                batch_derivative <- as.matrix(
                    local_derivatives[[j]][
                        batch_positions,
                        batch_positions,
                        drop=FALSE
                    ]
                )
                system_scores[[j]] <- system_scores[[j]] + sum(
                    inverse_columns[column_positions, , drop=FALSE] *
                        batch_derivative
                )
                inverse_derivative <- inverse_columns %*% batch_derivative
                for (i in seq_len(penalty_count)) {
                    if (i < j || !length(supports[[i]])) next
                    positions_i <- support_positions[[i]]
                    left <- as.matrix(
                        local_derivatives[[i]] %*%
                            inverse_derivative[positions_i, , drop=FALSE]
                    )
                    trace_cross[i, j] <- trace_cross[i, j] + sum(
                        left * inverse_columns[positions_i, , drop=FALSE]
                    )
                }
            }
        }
    }
    trace_cross[upper.tri(trace_cross)] <-
        t(trace_cross)[upper.tri(trace_cross)]
    list(
        union_support=union_support,
        support_positions=support_positions,
        local_rhs=local_rhs,
        coefficient_derivatives=coefficient_derivatives,
        system_scores=system_scores,
        trace_cross=trace_cross,
        working_elements=working_elements
    )
}

.sparse_analytic_profiled_hessian <- function(
        factor,
        blocks,
        sp,
        components,
        supports,
        coefficients,
        penalized_rss,
        reml_df,
        chunk_size=64L,
        element_limit=getOption('cdrgam.max_analytic_hessian_elements', 2e8)
) {
    penalty_count <- length(components)
    traces <- .sparse_selected_inverse_traces(
        factor,
        sp,
        components,
        supports,
        coefficients,
        chunk_size,
        element_limit,
        limit_message=list(
            invalid='The analytic Hessian element limit must be positive',
            prefix='The analytic outer Hessian would hold ',
            fallback='Use hessian="gradient"'
        )
    )
    rss_scores <- vapply(seq_len(penalty_count), function(i) {
        sum(coefficients[supports[[i]]] * traces$local_rhs[[i]])
    }, numeric(1))
    rss_hessian <- matrix(0, penalty_count, penalty_count)
    for (i in seq_len(penalty_count)) {
        positions_i <- traces$support_positions[[i]]
        for (j in seq_len(i)) {
            rss_cross <- sum(
                traces$local_rhs[[i]] *
                    traces$coefficient_derivatives[[j]][positions_i]
            )
            second_rss <- if (i == j) rss_scores[[i]] else 0
            second_rss <- second_rss - 2 * rss_cross
            rss_hessian[i, j] <- rss_hessian[j, i] <- reml_df * (
                second_rss / penalized_rss -
                    rss_scores[[i]] * rss_scores[[j]] / penalized_rss^2
            )
        }
    }
    system_hessian <- diag(traces$system_scores, penalty_count) -
        traces$trace_cross
    penalty <- .sparse_penalty_logdet_derivatives(
        blocks,
        sp,
        penalty_count
    )
    hessian <- rss_hessian + system_hessian - penalty$hessian
    hessian <- (hessian + t(hessian)) / 2
    list(
        hessian=hessian,
        rhs=sum(lengths(supports)),
        retained_elements=traces$working_elements,
        rss_scores=rss_scores,
        system_scores=traces$system_scores,
        penalty_scores=penalty$score
    )
}

.sparse_exact_gcv_gradient <- function(
        factor,
        sp,
        components,
        supports,
        coefficients,
        residual_rss,
        effective_df,
        observation_count,
        gamma=1,
        chunk_size=64L,
        element_limit=getOption('cdrgam.max_analytic_hessian_elements', 2e8)
) {
    penalty_count <- length(components)
    traces <- .sparse_selected_inverse_traces(
        factor,
        sp,
        components,
        supports,
        coefficients,
        chunk_size,
        element_limit,
        limit_message=list(
            invalid='The exact GCV-gradient element limit must be positive',
            prefix='The exact GCV gradient would hold ',
            fallback='Use gradient="finite"'
        )
    )
    penalty_times_coefficients <- numeric(length(coefficients))
    for (i in seq_len(penalty_count)) {
        support <- supports[[i]]
        penalty_times_coefficients[support] <-
            penalty_times_coefficients[support] + traces$local_rhs[[i]]
    }
    edf_gradient <- -(traces$system_scores - rowSums(traces$trace_cross))
    penalized_response <- penalty_times_coefficients[traces$union_support]
    rss_gradient <- 2 * vapply(
        traces$coefficient_derivatives,
        function(direction) sum(direction * penalized_response),
        numeric(1)
    )
    denominator <- observation_count - gamma * effective_df
    gradient <- observation_count * (
        rss_gradient / denominator^2 +
            2 * gamma * residual_rss * edf_gradient / denominator^3
    )
    attr(gradient, 'retained_elements') <- traces$working_elements
    gradient
}

.sparse_factor_smooth_matrix <- function(base, group, group_count) {
    row_count <- nrow(base)
    base_dimension <- ncol(base)
    known <- !is.na(group)
    rows <- which(known)
    Matrix::sparseMatrix(
        i=rep(rows, each=base_dimension),
        j=rep((group[known] - 1L) * base_dimension, each=base_dimension) +
            rep(seq_len(base_dimension), times=length(rows)),
        x=as.vector(t(base[known, , drop=FALSE])),
        dims=c(row_count, group_count * base_dimension)
    )
}

.sparse_factor_smooth <- function(call, data, environment) {
    smooth_call <- call
    smooth_call[[1L]] <- mgcv::s
    specification <- eval(smooth_call, envir=environment)
    factor_term <- specification$term[vapply(
        specification$term,
        function(term) is.factor(data[[term]]),
        logical(1)
    )]
    if (length(factor_term) != 1L) return(NULL)
    factor_term <- factor_term[[1L]]
    factor_value <- data[[factor_term]]
    if (anyNA(factor_value) || nlevels(factor_value) < 2L) return(NULL)
    collapsed <- as.list(data)
    collapsed[[factor_term]] <- factor(
        rep.int(levels(factor_value)[[1L]], nrow(data))
    )
    smooth <- mgcv::smoothCon(
        specification,
        data=collapsed,
        knots=NULL,
        absorb.cons=FALSE,
        n=nrow(data)
    )[[1L]]
    base <- smooth$X
    base_dimension <- ncol(base)
    factor_levels <- levels(factor_value)
    group <- as.integer(factor_value)
    matrix <- .sparse_factor_smooth_matrix(
        base,
        group,
        length(factor_levels)
    )
    label <- smooth$label
    colnames(matrix) <- paste0(
        label,
        '.',
        seq_len(ncol(matrix))
    )
    base_smooth <- smooth
    class(base_smooth) <- smooth$base$bs
    base_smooth$rank <- smooth$base$rank
    base_smooth$null.space.dim <- smooth$base$null.space.dim
    base_smooth$bs.dim <- smooth$base$bs.dim
    base_smooth$term <- smooth$base$term
    base_smooth$X <- NULL
    base_smooth$Xb <- NULL
    list(
        label=label,
        variables=specification$term,
        factor=factor_term,
        levels=factor_levels,
        X=matrix,
        S=smooth$S,
        S.scale=smooth$S.scale,
        rank=smooth$rank,
        base_dimension=base_dimension,
        base_smooth=base_smooth,
        rotation=smooth$P
    )
}

.sparse_tensor_interaction_penalties <- function(base, factor_position) {
    # A random-effect margin has an identity design per level and an identity
    # penalty, so the full term's penalties are block diagonal: each non-factor
    # margin contributes its base penalty per level, and the factor margin
    # contributes an identity at its own position in mgcv's penalty order.
    penalties <- base$S
    identity <- diag(ncol(base$X))
    c(
        utils::head(penalties, factor_position - 1L),
        list(identity),
        utils::tail(penalties, length(penalties) - factor_position + 1L)
    )
}

.sparse_tensor_interaction_base <- function(specification, factor_position,
        data) {
    base_specification <- specification
    base_specification$margin <- specification$margin[-factor_position]
    base_specification$term <- specification$term[-factor_position]
    base_specification$dim <- length(base_specification$term)
    base_specification$label <- paste0(
        'ti(', paste(base_specification$term, collapse=','), ')'
    )
    mgcv::smoothCon(
        base_specification,
        data=data,
        knots=NULL,
        absorb.cons=TRUE,
        scale.penalty=FALSE,
        n=length(data[[base_specification$term[[1L]]]])
    )[[1L]]
}

.sparse_tensor_interaction_check <- function(specification, factor_position,
        data, factor_term, tolerance=1e-8) {
    # Confirm on a small subset that mgcv's own ti() construction equals the
    # block layout, so unsupported margin options fall back to the dense path.
    factor_value <- data[[factor_term]]
    levels <- utils::head(levels(factor_value), 3L)
    rows <- which(factor_value %in% levels)
    rows <- rows[unique(round(seq(1L, length(rows), length.out=min(
        length(rows), 600L
    ))))]
    subset <- lapply(data[specification$term], function(value) value[rows])
    subset[[factor_term]] <- droplevels(subset[[factor_term]])
    group_count <- nlevels(subset[[factor_term]])
    if (group_count < 2L) return(FALSE)
    full <- mgcv::smoothCon(
        specification,
        data=subset,
        knots=NULL,
        absorb.cons=TRUE,
        scale.penalty=FALSE,
        n=length(rows)
    )[[1L]]
    base <- .sparse_tensor_interaction_base(
        specification, factor_position, subset
    )
    block <- as.matrix(.sparse_factor_smooth_matrix(
        base$X,
        as.integer(subset[[factor_term]]),
        group_count
    ))
    if (ncol(full$X) != ncol(block) || NROW(full$C) > 0L) return(FALSE)
    mapping <- qr.solve(full$X, block, tol=1e-10)
    scale <- max(1, max(abs(block)))
    if (max(abs(full$X %*% mapping - block)) > tolerance * scale) {
        return(FALSE)
    }
    expected <- .sparse_tensor_interaction_penalties(base, factor_position)
    if (length(expected) != length(full$S)) return(FALSE)
    for (index in seq_along(expected)) {
        observed <- crossprod(mapping, full$S[[index]] %*% mapping)
        target <- kronecker(diag(group_count), expected[[index]])
        if (max(abs(observed - target)) >
                tolerance * max(1, max(abs(target)))) {
            return(FALSE)
        }
    }
    TRUE
}

.sparse_tensor_interaction <- function(call, data, environment) {
    # Sparse construction for ti() terms with exactly one random-effect factor
    # margin. Returns NULL when the term does not have that form, so the caller
    # keeps it in the dense ordinary formula.
    smooth_call <- call
    smooth_call[[1L]] <- mgcv::ti
    specification <- tryCatch(
        eval(smooth_call, envir=environment),
        error=function(error) NULL
    )
    if (is.null(specification) || !isTRUE(specification$inter) ||
            !is.null(specification$mc) ||
            !identical(specification$by, 'NA')) {
        return(NULL)
    }
    is_factor <- vapply(
        specification$term,
        function(term) is.factor(data[[term]]),
        logical(1)
    )
    if (sum(is_factor) != 1L || length(specification$margin) < 2L) {
        return(NULL)
    }
    factor_position <- which(is_factor)
    factor_margin <- specification$margin[[factor_position]]
    if (!inherits(factor_margin, c('re.smooth.spec', 'fs.smooth.spec')) ||
            length(factor_margin$term) != 1L) {
        return(NULL)
    }
    factor_term <- specification$term[[factor_position]]
    factor_value <- data[[factor_term]]
    if (anyNA(factor_value) || nlevels(factor_value) < 2L) return(NULL)
    supported <- tryCatch(
        .sparse_tensor_interaction_check(
            specification, factor_position, data, factor_term
        ),
        error=function(error) FALSE
    )
    if (!isTRUE(supported)) return(NULL)
    base <- .sparse_tensor_interaction_base(
        specification, factor_position, as.list(data)
    )
    penalties <- .sparse_tensor_interaction_penalties(base, factor_position)
    # Match mgcv's scale.penalty convention. The block layout leaves the
    # design's row infinity norm and each penalty's one norm unchanged, so the
    # scales equal those mgcv computes for the full term.
    design_scale <- norm(base$X, type='I')^2
    penalty_scales <- numeric(length(penalties))
    for (index in seq_along(penalties)) {
        penalty_scales[[index]] <- norm(penalties[[index]]) / design_scale
        penalties[[index]] <- penalties[[index]] / penalty_scales[[index]]
    }
    factor_levels <- levels(factor_value)
    base_dimension <- ncol(base$X)
    matrix <- .sparse_factor_smooth_matrix(
        base$X,
        as.integer(factor_value),
        length(factor_levels)
    )
    label <- specification$label
    colnames(matrix) <- paste0(label, '.', seq_len(ncol(matrix)))
    base_smooth <- base
    base_smooth$X <- NULL
    list(
        label=label,
        variables=specification$term,
        factor=factor_term,
        levels=factor_levels,
        X=matrix,
        S=penalties,
        S.scale=penalty_scales,
        rank=vapply(penalties, function(penalty) qr(penalty)$rank, integer(1)),
        base_dimension=base_dimension,
        base_smooth=base_smooth,
        rotation=diag(base_dimension)
    )
}

.split_sparse_random_effects <- function(formula, data) {
    terms_object <- stats::terms(formula, keep.order=TRUE)
    labels <- attr(terms_object, 'term.labels')
    parsed <- lapply(labels, function(label) {
        tryCatch(str2lang(label), error=function(e) NULL)
    })
    is_simple_re <- vapply(parsed, function(call) {
        if (!is.call(call) || !identical(as.character(call[[1L]]), 's')) {
            return(FALSE)
        }
        arguments <- as.list(call)[-1L]
        argument_names <- names(arguments)
        bs_index <- which(argument_names == 'bs')
        if (length(bs_index) != 1L ||
                !identical(eval(arguments[[bs_index]]), 're')) {
            return(FALSE)
        }
        unnamed <- which(is.na(argument_names) | argument_names == '')
        all(vapply(arguments[unnamed], is.symbol, logical(1))) &&
            all((argument_names[-unnamed] %in% 'bs'))
    }, logical(1))
    re_indices <- which(is_simple_re)
    random_effects <- lapply(re_indices, function(index) {
        call <- parsed[[index]]
        arguments <- as.list(call)[-1L]
        argument_names <- names(arguments)
        unnamed <- which(is.na(argument_names) | argument_names == '')
        variables <- vapply(arguments[unnamed], as.character, character(1))
        missing <- setdiff(variables, names(data))
        if (length(missing)) {
            stop('Random-effect columns not found: ', paste(missing, collapse=', '))
        }
        interaction_formula <- stats::as.formula(paste(
            '~', paste(variables, collapse=':'), '- 1'
        ))
        matrix <- Matrix::sparse.model.matrix(interaction_formula, data=data)
        list(
            label=paste0('s(', paste(variables, collapse=','), ')'),
            variables=variables,
            X=matrix
        )
    })
    is_simple_fs <- vapply(parsed, function(call) {
        if (!is.call(call) || !identical(as.character(call[[1L]]), 's')) {
            return(FALSE)
        }
        arguments <- as.list(call)[-1L]
        argument_names <- names(arguments)
        bs_index <- which(argument_names == 'bs')
        if (length(bs_index) != 1L ||
                !identical(eval(arguments[[bs_index]]), 'fs')) {
            return(FALSE)
        }
        unnamed <- which(is.na(argument_names) | argument_names == '')
        if (length(unnamed) != 2L ||
                !all(vapply(arguments[unnamed], is.symbol, logical(1)))) {
            return(FALSE)
        }
        variables <- vapply(arguments[unnamed], as.character, character(1))
        if (!all(variables %in% names(data)) ||
                sum(vapply(data[variables], is.factor, logical(1))) != 1L) {
            return(FALSE)
        }
        all(argument_names[-unnamed] %in% c('bs', 'k', 'm', 'xt'))
    }, logical(1))
    fs_indices <- which(is_simple_fs)
    factor_smooths <- lapply(fs_indices, function(index) {
        .sparse_factor_smooth(parsed[[index]], data, environment(formula))
    })
    retained_fs <- !vapply(factor_smooths, is.null, logical(1))
    fs_indices <- fs_indices[retained_fs]
    factor_smooths <- factor_smooths[retained_fs]
    is_candidate_ti <- vapply(parsed, function(call) {
        if (!is.call(call) || !identical(as.character(call[[1L]]), 'ti')) {
            return(FALSE)
        }
        arguments <- as.list(call)[-1L]
        argument_names <- names(arguments)
        if (is.null(argument_names)) argument_names <- rep('', length(arguments))
        unnamed <- which(is.na(argument_names) | argument_names == '')
        if (length(unnamed) < 2L ||
                !all(vapply(arguments[unnamed], is.symbol, logical(1)))) {
            return(FALSE)
        }
        variables <- vapply(arguments[unnamed], as.character, character(1))
        all(variables %in% names(data)) &&
            sum(vapply(data[variables], is.factor, logical(1))) == 1L &&
            all(argument_names[-unnamed] %in% c('bs', 'k', 'm', 'xt'))
    }, logical(1))
    ti_indices <- which(is_candidate_ti)
    tensor_interactions <- lapply(ti_indices, function(index) {
        .sparse_tensor_interaction(parsed[[index]], data, environment(formula))
    })
    retained_ti <- !vapply(tensor_interactions, is.null, logical(1))
    ti_indices <- ti_indices[retained_ti]
    factor_smooths <- c(factor_smooths, tensor_interactions[retained_ti])
    fs_indices <- c(fs_indices, ti_indices)
    indices <- c(re_indices, fs_indices)
    remaining <- setdiff(seq_along(labels), indices)
    reduced <- if (!length(indices)) {
        formula
    } else if (!length(remaining)) {
        response_text <- paste(deparse(formula[[2L]]), collapse='')
        stats::as.formula(paste(
            response_text,
            '~',
            if (attr(terms_object, 'intercept')) '1' else '0'
        ))
    } else {
        stats::formula(stats::drop.terms(
            terms_object,
            dropx=indices,
            keep.response=TRUE
        ))
    }
    environment(reduced) <- environment(formula)
    list(
        formula=reduced,
        random_effects=random_effects,
        factor_smooths=factor_smooths
    )
}

.ordinary_sparse_setup <- function(design, family, ...) {
    split <- .split_sparse_random_effects(
        design$ordinary_formula,
        design$responses
    )
    formula <- split$formula
    formula_env <- new.env(parent=environment(formula))
    formula_env$s <- mgcv::s
    formula_env$te <- mgcv::te
    formula_env$ti <- mgcv::ti
    formula_env$t2 <- mgcv::t2
    environment(formula) <- formula_env
    args <- c(list(
        formula=formula,
        family=family,
        data=as.list(design$responses),
        method='REML',
        fit=FALSE
    ), list(...))
    list(
        setup=do.call(mgcv::gam, args),
        random_effects=split$random_effects,
        factor_smooths=split$factor_smooths
    )
}

.sparse_sp_names <- function(label, count) {
    if (!count) character() else if (count == 1L) label else
        paste0(label, seq_len(count))
}

.sparse_expanded_formula <- function(design) {
    response_text <- paste(deparse(design$ordinary_formula[[2L]]), collapse='')
    base_rhs <- paste(deparse(design$ordinary_formula[[3L]]), collapse='')
    cdr_terms <- vapply(seq_along(design$terms), function(i) {
        term <- design$terms[[i]]
        dimension <- if (is.null(term$expanded_dimension)) {
            ncol(term$X)
        } else {
            term$expanded_dimension
        }
        paste0(
            's(cdr_term_', i, ', bs="cdr", k=', dimension,
            ', xt=cdr_spec_', i, ')'
        )
    }, character(1))
    # Use the design formula's environment. The default, this function's
    # frame, would make every saved fit serialize the whole design.
    stats::as.formula(paste(
        response_text,
        '~',
        paste(c(base_rhs, cdr_terms), collapse=' + ')
    ), env=environment(design$ordinary_formula))
}

.cdr_penalty_null_basis <- function(penalties, tolerance=sqrt(.Machine$double.eps)) {
    if (!length(penalties)) return(NULL)
    normalized <- lapply(penalties, function(penalty) {
        penalty <- as.matrix(penalty)
        scale <- max(abs(penalty))
        if (!is.finite(scale) || scale <= 0) penalty else penalty / scale
    })
    combined <- Reduce(`+`, normalized)
    combined <- (combined + t(combined)) / 2
    decomposition <- eigen(combined, symmetric=TRUE)
    scale <- max(1, max(abs(decomposition$values)))
    keep <- abs(decomposition$values) <= scale * tolerance
    decomposition$vectors[, keep, drop=FALSE]
}

.cdr_penalty_component <- function(term, penalty_index) {
    grouped <- !is.null(term$group)
    if (grouped && penalty_index == length(term$S)) {
        return('overall group-deviation magnitude')
    }
    type <- sub('_group$', '', term$type)
    if (penalty_index == 1L) return('lag curvature')
    if (penalty_index == 2L && identical(type, 'nonlinear')) {
        return('predictor curvature')
    }
    if (penalty_index == 2L && identical(type, 'varying')) {
        return('varying-covariate curvature')
    }
    paste('penalty', penalty_index)
}

.cdr_boundary_penalty_trace <- function(fit) {
    value <- fit$sparse$penalty_trace
    components <- fit$sparse$penalty_components
    if (is.numeric(value) && length(value) == length(fit$sp) &&
            all(is.finite(value))) return(value)
    if (!length(components) || is.null(fit$sparse$factor) ||
            length(components) != length(fit$sp)) return(NULL)
    supports <- .sparse_penalty_supports(components)
    schur_plan <- if (inherits(
            fit$sparse$factor,
            'cdrgam_schur_factor'
    )) {
        .sparse_schur_trace_plan(
            list(
                core=fit$sparse$factor$core,
                blocks=fit$sparse$factor$blocks
            ),
            components
        )
    } else NULL
    tryCatch(
        .sparse_logdet_scores(
            fit$sparse$factor,
            components,
            fit$sp,
            supports=supports,
            chunk_size=if (is.null(
                fit$sparse$control$trace_chunk_size
            )) 64L else fit$sparse$control$trace_chunk_size,
            schur_plan=schur_plan
        ),
        error=function(error) NULL
    )
}

.cdr_boundary_reduction_plan <- function(
        fit,
        design,
        log_sp_threshold=12,
        score_tolerance=2e-4,
        edf_tolerance=0.01
) {
    empty <- list(entries=list(), table=data.frame(
        term=character(),
        term_index=integer(),
        penalties=character(),
        components=character(),
        original_dimension=integer(),
        effective_dimension=integer(),
        maximum_log_sp=numeric(),
        maximum_score=numeric(),
        maximum_projected_score=numeric(),
        remaining_penalized_edf=numeric(),
        pilot_criterion=numeric(),
        reduced_criterion=numeric(),
        equivalence_tolerance=numeric(),
        status=character(),
        stringsAsFactors=FALSE
    ))
    if (!inherits(fit, 'cdrgam_sparse') || !length(fit$sp) ||
            is.null(fit$optimizer$gradient)) return(empty)
    exact_score <- fit$sparse$gradient %in% c('exact', 'hybrid')
    log_sp <- log(as.numeric(fit$sp))
    score <- as.numeric(fit$optimizer$gradient)
    names(log_sp) <- names(fit$sp)
    names(score) <- names(fit$sp)
    projected_score <- abs(score)
    boundary <- fit$sparse$convergence$boundary
    # A smoothing parameter the outer Hessian classifies as a boundary is
    # flat along its own direction, so the optimizer may stop short of the
    # box limit with a score that still points past it. Such a score is
    # projected like one at the box limit: at an upper boundary only a
    # positive score, which favors less smoothing, blocks reduction.
    hessian_boundary <- fit$sparse$convergence$hessian_boundary
    if (is.data.frame(hessian_boundary) && nrow(hessian_boundary) &&
            all(c('smoothing_parameter', 'side') %in% names(hessian_boundary))) {
        classified <- stats::setNames(
            as.character(hessian_boundary$side),
            as.character(hessian_boundary$smoothing_parameter)
        )
        classified <- classified[classified %in% c('upper', 'lower')]
        boundary <- c(
            boundary,
            classified[setdiff(names(classified), names(boundary))]
        )
    }
    if (length(boundary)) {
        upper <- intersect(names(boundary)[boundary == 'upper'], names(score))
        lower <- intersect(names(boundary)[boundary == 'lower'], names(score))
        projected_score[upper] <- pmax(score[upper], 0)
        projected_score[lower] <- pmax(-score[lower], 0)
    }
    candidate <- which(
        is.finite(log_sp) & log_sp >= log_sp_threshold &
            is.finite(projected_score) &
            projected_score <= score_tolerance
    )
    if (!length(candidate)) return(empty)
    penalty_trace <- .cdr_boundary_penalty_trace(fit)
    trace_available <- is.numeric(penalty_trace) &&
        length(penalty_trace) == length(log_sp) &&
        all(is.finite(penalty_trace))
    expression <- regexec(
        '^s\\(cdr_term_([0-9]+)\\)([0-9]*)$',
        names(log_sp)[candidate]
    )
    matches <- regmatches(names(log_sp)[candidate], expression)
    parsed <- lapply(seq_along(matches), function(i) {
        value <- matches[[i]]
        if (!length(value)) return(NULL)
        list(
            global=candidate[[i]],
            term=as.integer(value[[2L]]),
            penalty=if (nzchar(value[[3L]])) {
                as.integer(value[[3L]])
            } else 1L
        )
    })
    parsed <- parsed[!vapply(parsed, is.null, logical(1))]
    entries <- list()
    reports <- list()
    parsed_global <- if (length(parsed)) {
        vapply(parsed, `[[`, integer(1), 'global')
    } else integer()
    unmatched <- setdiff(candidate, parsed_global)
    for (global in unmatched) {
        reports[[length(reports) + 1L]] <- data.frame(
            term=names(log_sp)[[global]],
            term_index=NA_integer_,
            penalties=names(log_sp)[[global]],
            components='ordinary smooth penalty',
            original_dimension=NA_integer_,
            effective_dimension=NA_integer_,
            maximum_log_sp=log_sp[[global]],
            maximum_score=abs(score[[global]]),
            maximum_projected_score=projected_score[[global]],
            remaining_penalized_edf=NA_real_,
            pilot_criterion=NA_real_,
            reduced_criterion=NA_real_,
            equivalence_tolerance=NA_real_,
            status='diagnostic_only_non_irf',
            stringsAsFactors=FALSE
        )
    }
    if (!length(parsed)) {
        if (!length(reports)) return(empty)
        return(list(entries=entries, table=do.call(rbind, reports)))
    }
    for (term_index in unique(vapply(parsed, `[[`, integer(1), 'term'))) {
        if (term_index < 1L || term_index > length(design$terms)) next
        rows <- parsed[vapply(parsed, `[[`, integer(1), 'term') == term_index]
        penalty_indices <- unique(vapply(rows, `[[`, integer(1), 'penalty'))
        term <- design$terms[[term_index]]
        penalty_indices <- penalty_indices[
            penalty_indices >= 1L & penalty_indices <= length(term$S)
        ]
        reduced_rows <- rows[vapply(
            rows,
            function(row) row$penalty %in% penalty_indices,
            logical(1)
        )]
        global <- vapply(reduced_rows, `[[`, integer(1), 'global')
        basis <- .cdr_penalty_null_basis(term$S[penalty_indices])
        if (is.null(basis) || ncol(basis) >= ncol(term$X)) next
        repetitions <- if (is.null(term$group_levels)) {
            1L
        } else length(term$group_levels)
        removed_dimension <- repetitions * (ncol(term$X) - ncol(basis))
        remaining_edf <- if (trace_available) {
            max(0, removed_dimension - sum(penalty_trace[global]))
        } else NA_real_
        saturated <- is.finite(remaining_edf) &&
            remaining_edf <= edf_tolerance
        entry <- list(
            term_index=term_index,
            penalty_indices=penalty_indices,
            basis=basis,
            original_dimension=ncol(term$X),
            effective_dimension=ncol(basis),
            smoothing_parameters=names(log_sp)[global],
            log_sp=unname(log_sp[global]),
            score=unname(score[global])
        )
        if (exact_score && saturated) {
            entries[[length(entries) + 1L]] <- entry
        }
        reports[[length(reports) + 1L]] <- data.frame(
            term=names(design$terms)[[term_index]],
            term_index=term_index,
            penalties=paste(entry$smoothing_parameters, collapse=', '),
            components=paste(vapply(
                penalty_indices,
                function(index) .cdr_penalty_component(term, index),
                character(1)
            ), collapse=', '),
            original_dimension=entry$original_dimension,
            effective_dimension=entry$effective_dimension,
            maximum_log_sp=max(entry$log_sp),
            maximum_score=max(abs(entry$score)),
            maximum_projected_score=max(projected_score[global]),
            remaining_penalized_edf=remaining_edf,
            pilot_criterion=NA_real_,
            reduced_criterion=NA_real_,
            equivalence_tolerance=NA_real_,
            status=if (!exact_score) {
                'requires_exact_score_for_reduction'
            } else if (!trace_available) {
                'requires_effective_df_for_reduction'
            } else if (!saturated) {
                'active_penalized_subspace'
            } else if (!ncol(basis)) {
                'certified_zero_variance_term'
            } else {
                'certified_boundary_candidate'
            },
            stringsAsFactors=FALSE
        )
    }
    if (!length(reports)) return(empty)
    table <- do.call(rbind, reports)
    list(entries=entries, table=table)
}

.cdr_apply_boundary_reduction <- function(design, plan) {
    if (!length(plan$entries)) return(design)
    source_terms <- design$terms
    source_constraints <- design$identifiability$constraints
    for (i in seq_along(source_terms)) {
        source_terms[[i]]$boundary_warm_start_source_index <- i
        source_terms[[i]]$boundary_original_penalty_count <-
            length(source_terms[[i]]$S)
        source_terms[[i]]$boundary_penalty_map <- data.frame(
            reduced=seq_along(source_terms[[i]]$S),
            original=seq_along(source_terms[[i]]$S),
            stringsAsFactors=FALSE
        )
    }
    removed <- integer()
    for (entry in plan$entries) {
        index <- entry$term_index
        term <- source_terms[[index]]
        original_penalty_count <- length(term$S)
        basis <- entry$basis
        term_name <- names(source_terms)[[index]]
        if (!ncol(basis)) {
            removed <- c(removed, index)
            design$simplifications <- rbind(
                design$simplifications,
                data.frame(
                    term=term_name,
                    axis='penalty',
                    action='boundary_zero_variance_removal',
                    requested=as.character(entry$original_dimension),
                    effective='0',
                    reason=paste(
                        'Certified boundary penalties:',
                        paste(entry$smoothing_parameters, collapse=', ')
                    ),
                    stringsAsFactors=FALSE
                )
            )
            next
        }
        retained <- setdiff(seq_along(term$S), entry$penalty_indices)
        term$X <- term$X %*% basis
        term$transform <- if (is.null(term$transform)) {
            basis
        } else {
            term$transform %*% basis
        }
        term$S <- lapply(retained, function(j) {
            crossprod(basis, as.matrix(term$S[[j]]) %*% basis)
        })
        if (!is.null(term$S.scale)) term$S.scale <- term$S.scale[retained]
        if (length(term$S)) {
            nonzero <- vapply(term$S, function(penalty) {
                max(abs(penalty)) > .Machine$double.eps
            }, logical(1))
            term$S <- term$S[nonzero]
            if (!is.null(term$S.scale)) term$S.scale <- term$S.scale[nonzero]
            retained <- retained[nonzero]
        }
        term$boundary_penalty_map <- data.frame(
            reduced=seq_along(retained),
            original=retained,
            stringsAsFactors=FALSE
        )
        term$boundary_original_penalty_count <- original_penalty_count
        term$boundary_warm_start_source_index <- index
        repetitions <- if (is.null(term$group_levels)) {
            1L
        } else length(term$group_levels)
        term$rank <- if (length(term$S)) {
            repetitions * vapply(
                term$S,
                function(penalty) qr(penalty)$rank,
                integer(1)
            )
        } else integer()
        term$null.space.dim <- repetitions * if (length(term$S)) {
            ncol(term$X) - qr(Reduce(`+`, term$S))$rank
        } else ncol(term$X)
        if (!is.null(term$base_dimension)) {
            term$base_dimension <- ncol(term$X)
            term$expanded_dimension <- ncol(term$X) *
                length(term$group_levels)
        }
        term$constraints <- unique(c(
            term$constraints,
            'empirical-boundary-nullspace'
        ))
        term$boundary_reduction <- plan$table[
            plan$table$term_index == index,
            ,
            drop=FALSE
        ]
        source_terms[[index]] <- term
        if (!is.null(source_constraints) && length(source_constraints) >= index) {
            source_constraints[[index]] <- term$constraints
        }
        design$simplifications <- rbind(
            design$simplifications,
            data.frame(
                term=term_name,
                axis='penalty',
                action='boundary_nullspace_reduction',
                requested=as.character(entry$original_dimension),
                effective=as.character(entry$effective_dimension),
                reason=paste(
                    'Certified boundary penalties:',
                    paste(entry$smoothing_parameters, collapse=', ')
                ),
                stringsAsFactors=FALSE
            )
        )
    }
    keep <- setdiff(seq_along(source_terms), unique(removed))
    design$terms <- source_terms[keep]
    # Effect hierarchies pair specifications with terms by position.
    if (length(design$specification) == length(source_terms)) {
        design$specification <- design$specification[keep]
    }
    if (!is.null(source_constraints)) {
        design$identifiability$constraints <- source_constraints[keep]
    }
    design$boundary_reductions <- plan$table
    design
}

.cdr_boundary_warm_start <- function(fit, reduced_design) {
    values <- log(as.numeric(fit$sp))
    names(values) <- names(fit$sp)
    for (i in seq_along(reduced_design$terms)) {
        term <- reduced_design$terms[[i]]
        map <- term$boundary_penalty_map
        original_count <- term$boundary_original_penalty_count
        source_index <- term$boundary_warm_start_source_index
        if (is.null(source_index)) source_index <- i
        if (is.null(map) || is.null(original_count)) {
            original_count <- length(term$S)
            map <- data.frame(
                reduced=seq_len(original_count),
                original=seq_len(original_count)
            )
        }
        if (!nrow(map)) next
        source_label <- paste0('s(cdr_term_', source_index, ')')
        reduced_label <- paste0('s(cdr_term_', i, ')')
        original_names <- .sparse_sp_names(source_label, original_count)
        reduced_names <- .sparse_sp_names(reduced_label, nrow(map))
        source <- original_names[map$original]
        if (anyNA(match(source, names(values)))) {
            stop('Internal boundary warm-start mapping failed')
        }
        values[reduced_names] <- values[source]
    }
    values
}

.fit_sparse_gaussian <- function(
        design,
        family,
        method,
        checkpoint=NULL,
        trace=FALSE,
        sparse_control=list(),
        rank_action='error',
        rank_tol=NULL,
        rank_penalty=NULL,
        initial_log_sp=NULL,
        initial_source=NULL,
        setup_only=FALSE,
        gamma=1,
        ...
) {
    family <- .as_family(family)
    if (!isTRUE(setup_only) && (!identical(family$family, 'gaussian') ||
            !identical(family$link, 'identity'))) {
        stop('The sparse backend currently supports only gaussian(identity)')
    }
    if (!is.null(method) && !(method %in% c('REML', 'fREML', 'GCV.Cp'))) {
        stop('The sparse Gaussian backend supports REML and GCV.Cp')
    }
    criterion_method <- if (is.null(method) || method %in% c(
            'REML', 'fREML'
        )) 'REML' else 'GCV.Cp'
    gcv <- identical(criterion_method, 'GCV.Cp')
    if (length(gamma) != 1L || !is.numeric(gamma) || !is.finite(gamma) ||
            gamma <= 0) {
        stop('gamma must be one positive finite number')
    }
    if (!is.list(sparse_control)) {
        stop('sparse_control must be a named list')
    }
    reporter <- .new_solver_reporter(trace, 'sparse')
    reporter$phase('model setup')
    unknown_control <- setdiff(
        names(sparse_control),
        c(
            'gradient', 'supernodal', 'trace_method', 'trace_chunk_size',
            'schur',
            'crossprod_chunk_size', 'restarts', 'gradient_probes',
            'cores', 'gradient_workers', 'finite_difference_step', 'hessian',
            'hessian_step', 'outer_optimizer', 'optimizer_maxit',
            'optimizer_gradient_tolerance', 'optimizer_trust_radius',
            'boundary_action', 'boundary_log_sp',
            'boundary_edf_tolerance', 'boundary_curvature_tolerance',
            'boundary_hessian_log_sp', 'boundary_profile',
            'direction_endpoints',
            'boundary_profile_level', 'boundary_sensitivity',
            'final_newton', 'newton_max_steps', 'newton_tolerance'
        )
    )
    if (length(unknown_control)) {
        stop('Unknown sparse_control entries: ', paste(unknown_control, collapse=', '))
    }
    control <- function(name) sparse_control[[name, exact=TRUE]]
    gradient_requested <- if (is.null(control('gradient'))) {
        'auto'
    } else {
        match.arg(
            control('gradient'),
            c('auto', 'finite', 'exact', 'stochastic', 'hybrid')
        )
    }
    if (gcv && !(gradient_requested %in% c('auto', 'finite', 'exact'))) {
        stop(
            'Sparse GCV.Cp supports gradient="auto", "exact", or "finite"'
        )
    }
    gradient_probes <- if (is.null(control('gradient_probes'))) {
        12L
    } else {
        value <- control('gradient_probes')
        if (length(value) != 1L || !is.numeric(value) || !is.finite(value) ||
                value < 1 || value != as.integer(value)) {
            stop('sparse_control$gradient_probes must be a positive integer')
        }
        as.integer(value)
    }
    cores <- .cdrgam_available_cores(control('cores'))
    gradient_workers_requested <- control('gradient_workers')
    if (!is.null(gradient_workers_requested)) {
        gradient_workers_requested <- .cdrgam_positive_integer(
            gradient_workers_requested,
            'sparse_control$gradient_workers'
        )
    }
    finite_difference_step <- if (
        is.null(control('finite_difference_step'))
    ) {
        1e-3
    } else {
        value <- control('finite_difference_step')
        if (length(value) != 1L || !is.numeric(value) || !is.finite(value) ||
                value <= 0) {
            stop('sparse_control$finite_difference_step must be positive')
        }
        value
    }
    hessian_requested <- if (is.null(control('hessian'))) {
        'auto'
    } else {
        match.arg(
            control('hessian'),
            c(
                'auto', 'gradient', 'analytic', 'profiled', 'optimhess',
                'defer', 'none'
            )
        )
    }
    if (gcv && !(hessian_requested %in% c(
            'auto', 'gradient', 'profiled', 'none'
        ))) {
        stop(
            'Sparse GCV.Cp supports hessian="auto", "gradient", ',
            '"profiled", or "none"'
        )
    }
    hessian_step <- if (is.null(control('hessian_step'))) {
        1e-2
    } else {
        value <- control('hessian_step')
        if (length(value) != 1L || !is.numeric(value) || !is.finite(value) ||
                value <= 0) {
            stop('sparse_control$hessian_step must be positive')
        }
        value
    }
    outer_optimizer_requested <- if (is.null(control('outer_optimizer'))) {
        'auto'
    } else {
        match.arg(
            control('outer_optimizer'),
            c('auto', 'lbfgsb', 'bfgs_trust', 'newton')
        )
    }
    if (gcv && identical(outer_optimizer_requested, 'bfgs_trust')) {
        stop(
            'Sparse GCV.Cp supports outer_optimizer="lbfgsb" or "newton"'
        )
    }
    if (!gcv && identical(outer_optimizer_requested, 'newton')) {
        stop('outer_optimizer="newton" currently supports sparse GCV.Cp')
    }
    optimizer_maxit_explicit <- !is.null(control('optimizer_maxit'))
    optimizer_maxit <- if (!optimizer_maxit_explicit) {
        200L
    } else {
        value <- control('optimizer_maxit')
        if (length(value) != 1L || !is.numeric(value) || !is.finite(value) ||
                value < 1 || value != as.integer(value)) {
            stop('sparse_control$optimizer_maxit must be a positive integer')
        }
        as.integer(value)
    }
    optimizer_adaptive_maxit <- if (optimizer_maxit_explicit) {
        optimizer_maxit
    } else {
        3L * optimizer_maxit
    }
    optimizer_gradient_tolerance <- if (is.null(
            control('optimizer_gradient_tolerance')
    )) {
        if (gcv) 1e-6 else 1e-4
    } else {
        value <- control('optimizer_gradient_tolerance')
        if (length(value) != 1L || !is.numeric(value) || !is.finite(value) ||
                value <= 0) {
            stop(
                'sparse_control$optimizer_gradient_tolerance must be positive'
            )
        }
        value
    }
    optimizer_trust_radius <- if (is.null(
            control('optimizer_trust_radius')
    )) {
        2
    } else {
        value <- control('optimizer_trust_radius')
        if (length(value) != 1L || !is.numeric(value) || !is.finite(value) ||
                value <= 0) {
            stop('sparse_control$optimizer_trust_radius must be positive')
        }
        value
    }
    boundary_action <- if (is.null(control('boundary_action'))) {
        'reduce'
    } else {
        match.arg(control('boundary_action'), c('report', 'reduce', 'error'))
    }
    boundary_log_sp <- if (is.null(control('boundary_log_sp'))) {
        12
    } else {
        value <- control('boundary_log_sp')
        if (length(value) != 1L || !is.numeric(value) || !is.finite(value)) {
            stop('sparse_control$boundary_log_sp must be finite')
        }
        value
    }
    boundary_edf_tolerance <- if (is.null(
            control('boundary_edf_tolerance')
    )) {
        0.01
    } else {
        value <- control('boundary_edf_tolerance')
        if (length(value) != 1L || !is.numeric(value) || !is.finite(value) ||
                value < 0) {
            stop(
                'sparse_control$boundary_edf_tolerance must be ',
                'non-negative and finite'
            )
        }
        value
    }
    nonnegative_control <- function(name, default) {
        value <- control(name)
        if (is.null(value)) return(default)
        if (length(value) != 1L || !is.numeric(value) || !is.finite(value) ||
                value < 0) {
            stop('sparse_control$', name, ' must be non-negative and finite')
        }
        value
    }
    logical_control <- function(name, default) {
        value <- control(name)
        if (is.null(value)) return(default)
        if (!is.logical(value) || length(value) != 1L || is.na(value)) {
            stop('sparse_control$', name, ' must be TRUE or FALSE')
        }
        value
    }
    boundary_curvature_tolerance <- nonnegative_control(
        'boundary_curvature_tolerance', 0.05
    )
    boundary_hessian_log_sp <- nonnegative_control(
        'boundary_hessian_log_sp', 8
    )
    boundary_profile <- logical_control('boundary_profile', TRUE)
    direction_endpoints <- logical_control('direction_endpoints', TRUE)
    boundary_sensitivity <- logical_control('boundary_sensitivity', FALSE)
    boundary_profile_level <- if (is.null(control('boundary_profile_level'))) {
        0.95
    } else {
        value <- control('boundary_profile_level')
        if (length(value) != 1L || !is.numeric(value) || !is.finite(value) ||
                value <= 0.5 || value >= 1) {
            stop(
                'sparse_control$boundary_profile_level must lie strictly ',
                'between 0.5 and 1'
            )
        }
        value
    }
    final_newton_explicit <- !is.null(control('final_newton'))
    final_newton <- logical_control('final_newton', TRUE)
    newton_max_steps <- nonnegative_control('newton_max_steps', 5)
    if (newton_max_steps != as.integer(newton_max_steps)) {
        stop('sparse_control$newton_max_steps must be a whole number')
    }
    newton_max_steps <- as.integer(newton_max_steps)
    newton_tolerance <- nonnegative_control('newton_tolerance', 1e-3)
    if (boundary_sensitivity && !boundary_profile) {
        stop(
            'sparse_control$boundary_sensitivity requires ',
            'boundary_profile = TRUE'
        )
    }
    if (outer_optimizer_requested %in% c('bfgs_trust', 'newton') &&
            !(gradient_requested %in% c('auto', 'exact'))) {
        stop(
            'The requested curvature optimizer requires ',
            'gradient="exact" (or gradient="auto", which resolves to exact)'
        )
    }
    supernodal <- if (is.null(control('supernodal'))) {
        NULL
    } else {
        value <- control('supernodal')
        if (length(value) != 1L || !is.logical(value)) {
            stop('sparse_control$supernodal must be TRUE, FALSE, or NA')
        }
        value
    }
    trace_method_requested <- if (is.null(control('trace_method'))) {
        'auto'
    } else {
        match.arg(
            control('trace_method'),
            c('auto', 'solve', 'schur_inverse')
        )
    }
    gradient_method <- gradient_requested
    outer_optimizer <- outer_optimizer_requested
    trace_method <- trace_method_requested
    trace_chunk_size <- if (is.null(control('trace_chunk_size'))) {
        256L
    } else {
        value <- control('trace_chunk_size')
        if (length(value) != 1L || !is.numeric(value) ||
                !is.finite(value) || value < 1) {
            stop('sparse_control$trace_chunk_size must be a positive integer')
        }
        as.integer(value)
    }
    crossprod_chunk_size <- if (is.null(control('crossprod_chunk_size'))) {
        10000L
    } else {
        value <- control('crossprod_chunk_size')
        if (length(value) != 1L || !is.numeric(value) || is.na(value) ||
                value < 1) {
            stop('sparse_control$crossprod_chunk_size must be positive')
        }
        if (is.infinite(value) || value > .Machine$integer.max) {
            .Machine$integer.max
        } else {
            as.integer(value)
        }
    }
    schur_method <- if (is.null(control('schur'))) {
        'never'
    } else {
        match.arg(control('schur'), c('never', 'always'))
    }
    restart_count <- if (is.null(control('restarts'))) {
        0L
    } else {
        value <- control('restarts')
        if (length(value) != 1L || !is.numeric(value) || !is.finite(value) ||
                value < 0 || value != as.integer(value)) {
            stop('sparse_control$restarts must be a non-negative integer')
        }
        as.integer(value)
    }
    tolerance <- .rank_tolerance(rank_tol)
    penalty_strength <- .rank_penalty(rank_penalty)
    ordinary <- .ordinary_sparse_setup(design, family, ...)
    alias_resolution <- .drop_parametric_aliases(ordinary$setup, tolerance)
    setup <- alias_resolution$setup
    crossed_effects <- FALSE
    if (is.null(supernodal)) {
        # Simplicial numeric updates are substantially faster for the fill
        # pattern induced by crossed random effects; supernodal updates retain
        # a small advantage for a single grouping factor.
        ordinary_groups <- unlist(lapply(
            ordinary$random_effects,
            function(random_effect) {
                random_effect$variables[vapply(
                    design$responses[random_effect$variables],
                    is.factor,
                    logical(1)
                )]
            }
        ))
        factor_smooth_groups <- vapply(
            ordinary$factor_smooths,
            `[[`,
            character(1),
            'factor'
        )
        irf_groups <- vapply(
            design$terms,
            function(term) if (is.null(term$group)) '' else term$group,
            character(1)
        )
        grouping_factors <- unique(c(
            ordinary_groups,
            factor_smooth_groups,
            irf_groups[nzchar(irf_groups)]
        ))
        crossed_effects <- length(grouping_factors) >= 2L
    }
    ordinary_dimension <- ncol(setup$X)
    matrices <- list(Matrix::Matrix(setup$X, sparse=TRUE))
    coefficient_names <- colnames(setup$X)
    smooths <- setup$smooth
    components <- list()
    blocks_by_key <- list()
    sp_names <- names(setup$sp)
    coefficient_groups <- list()
    random_prediction <- list()
    register_grouped_indices <- function(group, levels, indices_by_level) {
        if (is.null(coefficient_groups[[group]])) {
            coefficient_groups[[group]] <<- stats::setNames(
                replicate(length(levels), integer(), simplify=FALSE),
                levels
            )
        }
        for (i in seq_along(levels)) {
            coefficient_groups[[group]][[levels[[i]]]] <<- c(
                coefficient_groups[[group]][[levels[[i]]]],
                indices_by_level[[i]]
            )
        }
    }

    if (length(setup$S)) {
        for (i in seq_along(setup$S)) {
            indices <- setup$off[[i]] + seq_len(nrow(setup$S[[i]])) - 1L
            components[[length(components) + 1L]] <- list(
                indices=indices,
                S=setup$S[[i]]
            )
            key <- paste(setup$off[[i]], nrow(setup$S[[i]]), sep=':')
            if (is.null(blocks_by_key[[key]])) {
                blocks_by_key[[key]] <- list(
                    dimension=nrow(setup$S[[i]]),
                    repetitions=1L,
                    sp_index=integer(),
                    S=list()
                )
            }
            blocks_by_key[[key]]$sp_index <- c(
                blocks_by_key[[key]]$sp_index,
                length(components)
            )
            blocks_by_key[[key]]$S <- c(
                blocks_by_key[[key]]$S,
                list(setup$S[[i]])
            )
        }
    }

    coefficient_offset <- ordinary_dimension
    for (random_effect in ordinary$random_effects) {
        matrices[[length(matrices) + 1L]] <- random_effect$X
        random_dimension <- ncol(random_effect$X)
        indices <- coefficient_offset + seq_len(random_dimension)
        coefficient_names <- c(
            coefficient_names,
            colnames(random_effect$X)
        )
        components[[length(components) + 1L]] <- list(
            indices=indices,
            S=Matrix::Diagonal(random_dimension)
        )
        sp_index <- length(components)
        sp_names <- c(sp_names, random_effect$label)
        blocks_by_key[[paste0('re:', sp_index)]] <- list(
            dimension=random_dimension,
            repetitions=1L,
            sp_index=sp_index,
            S=list(),
            identity=TRUE
        )
        smooths[[length(smooths) + 1L]] <- list(
            label=random_effect$label,
            term=random_effect$variables,
            sp=stats::setNames(-1, random_effect$label),
            S=list(Matrix::Diagonal(random_dimension)),
            S.scale=1,
            rank=random_dimension,
            null.space.dim=0L,
            first.para=indices[[1L]],
            last.para=indices[[length(indices)]],
            id=NULL,
            random=TRUE
        )
        random_prediction[[length(random_prediction) + 1L]] <- list(
            kind='random_effect',
            variables=random_effect$variables,
            column_names=colnames(random_effect$X),
            levels=stats::setNames(lapply(
                random_effect$variables,
                function(variable) {
                    value <- design$responses[[variable]]
                    if (is.factor(value)) levels(value) else
                        sort(unique(as.character(value)))
                }
            ), random_effect$variables),
            coefficient_index=indices
        )
        factor_variables <- random_effect$variables[vapply(
            design$responses[random_effect$variables],
            is.factor,
            logical(1)
        )]
        if (length(factor_variables) == 1L) {
            group <- factor_variables[[1L]]
            levels <- levels(design$responses[[group]])
            if (random_dimension == length(levels)) {
                register_grouped_indices(
                    group,
                    levels,
                    lapply(seq_along(levels), function(i) indices[[i]])
                )
            }
        }
        coefficient_offset <- coefficient_offset + random_dimension
    }

    for (factor_smooth in ordinary$factor_smooths) {
        matrices[[length(matrices) + 1L]] <- factor_smooth$X
        factor_count <- length(factor_smooth$levels)
        base_dimension <- factor_smooth$base_dimension
        smooth_dimension <- ncol(factor_smooth$X)
        indices <- coefficient_offset + seq_len(smooth_dimension)
        coefficient_names <- c(
            coefficient_names,
            colnames(factor_smooth$X)
        )
        identity <- Matrix::Diagonal(factor_count)
        expanded_penalties <- lapply(factor_smooth$S, function(penalty) {
            Matrix::kronecker(
                identity,
                Matrix::Matrix(penalty, sparse=TRUE)
            )
        })
        first_sp <- length(components) + 1L
        for (penalty in expanded_penalties) {
            components[[length(components) + 1L]] <- list(
                indices=indices,
                S=penalty
            )
        }
        sp_indices <- seq.int(first_sp, length(components))
        term_sp_names <- .sparse_sp_names(
            factor_smooth$label,
            length(factor_smooth$S)
        )
        sp_names <- c(sp_names, term_sp_names)
        block_key <- paste0(
            'fs:',
            factor_smooth$label,
            ':',
            length(blocks_by_key) + 1L
        )
        blocks_by_key[[block_key]] <- list(
            dimension=base_dimension,
            repetitions=factor_count,
            sp_index=sp_indices,
            S=factor_smooth$S
        )
        smooths[[length(smooths) + 1L]] <- list(
            label=factor_smooth$label,
            term=factor_smooth$variables,
            sp=stats::setNames(
                rep.int(-1, length(factor_smooth$S)),
                term_sp_names
            ),
            S=factor_smooth$S,
            S.scale=factor_smooth$S.scale,
            rank=factor_smooth$rank * factor_count,
            null.space.dim=0L,
            first.para=indices[[1L]],
            last.para=indices[[length(indices)]],
            id=NULL
        )
        random_prediction[[length(random_prediction) + 1L]] <- list(
            kind='factor_smooth',
            variables=factor_smooth$variables,
            factor=factor_smooth$factor,
            levels=factor_smooth$levels,
            base_smooth=factor_smooth$base_smooth,
            rotation=factor_smooth$rotation,
            coefficient_index=indices
        )
        register_grouped_indices(
            factor_smooth$factor,
            factor_smooth$levels,
            lapply(seq_len(factor_count), function(level) {
                start <- (level - 1L) * base_dimension + 1L
                indices[start:(start + base_dimension - 1L)]
            })
        )
        coefficient_offset <- coefficient_offset + smooth_dimension
    }

    term_metadata <- vector('list', length(design$terms))
    for (i in seq_along(design$terms)) {
        compact <- design$terms[[i]]
        base_dimension <- if (is.null(compact$base_dimension)) {
            ncol(compact$X)
        } else {
            compact$base_dimension
        }
        grouped <- !is.null(compact$group)
        if (grouped) {
            matrices[[length(matrices) + 1L]] <-
                .sparse_grouped_component(compact)
            identity <- Matrix::Diagonal(length(compact$group_levels))
            expanded_penalties <- lapply(compact$S, function(penalty) {
                Matrix::kronecker(
                    identity,
                    Matrix::Matrix(penalty, sparse=TRUE)
                )
            })
            term_dimension <- compact$expanded_dimension
        } else {
            matrices[[length(matrices) + 1L]] <-
                Matrix::Matrix(compact$X, sparse=TRUE)
            expanded_penalties <- lapply(
                compact$S,
                Matrix::Matrix,
                sparse=TRUE
            )
            term_dimension <- ncol(compact$X)
        }
        indices <- coefficient_offset + seq_len(term_dimension)
        coefficient_names <- c(
            coefficient_names,
            paste0('cdr_term_', i, '.', seq_len(term_dimension))
        )
        label <- paste0('s(cdr_term_', i, ')')
        term_sp_names <- .sparse_sp_names(label, length(compact$S))
        first_sp <- length(components) + 1L
        for (j in seq_along(expanded_penalties)) {
            components[[length(components) + 1L]] <- list(
                indices=indices,
                S=expanded_penalties[[j]]
            )
        }
        sp_indices <- if (length(expanded_penalties)) {
            seq.int(first_sp, length(components))
        } else integer()
        sp_names <- c(sp_names, term_sp_names)
        repeats <- if (is.null(compact$group)) {
            1L
        } else {
            length(compact$group_levels)
        }
        blocks_by_key[[paste0('cdr:', i)]] <- list(
            dimension=base_dimension,
            repetitions=repeats,
            sp_index=sp_indices,
            S=compact$S
        )
        smooths[[length(smooths) + 1L]] <- list(
            label=label,
            term=paste0('cdr_term_', i),
            sp=stats::setNames(rep.int(-1, length(compact$S)), term_sp_names),
            S=compact$S,
            S.scale=compact$S.scale,
            rank=compact$rank,
            null.space.dim=compact$null.space.dim,
            first.para=indices[[1L]],
            last.para=indices[[length(indices)]],
            id=NULL
        )
        term_metadata[[i]] <- list(
            name=compact$name,
            type=compact$type,
            knots=compact$knots,
            predictor_knots=compact$predictor_knots,
            axis=compact$axis,
            linear_predictors=compact$linear_predictors,
            linear_predictor_summaries=compact$linear_predictor_summaries,
            linear_predictor_centers=compact$linear_predictor_centers,
            basis=compact$basis,
            transform=compact$transform,
            group=compact$group,
            group_penalty=compact$group_penalty,
            group_levels=compact$group_levels,
            base_dimension=base_dimension,
            rank=compact$rank,
            null.space.dim=compact$null.space.dim,
            S.scale=compact$S.scale,
            lag_scale=if (is.null(compact$lag_scale)) 1 else
                compact$lag_scale,
            predictor_scale=if (is.null(compact$predictor_scale)) 1 else
                compact$predictor_scale,
            amplitude_scale=if (is.null(compact$amplitude_scale)) 1 else
                compact$amplitude_scale,
            coefficient_index=indices
        )
        if (!is.null(compact$group)) {
            register_grouped_indices(
                compact$group,
                compact$group_levels,
                lapply(seq_along(compact$group_levels), function(level) {
                    start <- (level - 1L) * base_dimension + 1L
                    indices[start:(start + base_dimension - 1L)]
                })
            )
        }
        coefficient_offset <- coefficient_offset + term_dimension
    }

    expanded_penalties <- NULL
    matrix_dimensions <- vapply(
        matrices,
        .sparse_component_ncol,
        integer(1)
    )
    matrix_offsets <- cumsum(c(0L, utils::head(matrix_dimensions, -1L)))
    dimension <- sum(matrix_dimensions)
    observation_count <- .sparse_component_nrow(matrices[[1L]])
    if (any(vapply(
        matrices,
        .sparse_component_nrow,
        integer(1)
    ) != observation_count)) {
        stop('Internal sparse design components have inconsistent row counts')
    }
    design_nonzeros <- sum(vapply(
        matrices,
        .sparse_component_nnzero,
        numeric(1)
    ))
    streamed_grouped_terms <- sum(vapply(
        matrices,
        inherits,
        logical(1),
        what='cdrgam_sparse_grouped_component'
    ))
    if (is.null(supernodal)) {
        # Simplicial updates win for small crossed systems, but supernodal
        # BLAS dominates after fill-in grows beyond this range.
        supernodal <- !crossed_effects || dimension > 750L
    }
    penalty_components <- lapply(components, function(component) {
        .sparse_global_penalty(component$S, component$indices, dimension)
    })
    names(penalty_components) <- sp_names
    penalty_supports <- .sparse_penalty_supports(penalty_components)
    exact_trace_rhs <- .sparse_trace_rhs_count(penalty_supports)
    gradient_penalty_count <- length(penalty_components)
    blocks <- unname(blocks_by_key)
    if (isTRUE(setup_only)) {
        return(list(
            setup=setup,
            matrices=matrices,
            penalty_components=penalty_components,
            penalty_supports=penalty_supports,
            blocks=blocks,
            sp_names=sp_names,
            dimension=dimension,
            observation_count=observation_count,
            term_metadata=term_metadata,
            smooth=smooths,
            random_prediction=random_prediction,
            coefficient_names=coefficient_names,
            alias_resolution=alias_resolution,
            supernodal=supernodal,
            crossprod_chunk_size=crossprod_chunk_size
        ))
    }
    gradient_plan <- .cdrgam_parallel_plan(
        cores,
        max(1L, 2L * gradient_penalty_count),
        gradient_workers_requested
    )
    gradient_workers <- gradient_plan$workers
    if (.Platform$OS.type == 'windows' &&
            !is.null(gradient_workers_requested) &&
            gradient_workers_requested > 1L) {
        warning(
            'Parallel finite gradients are not available on Windows; using one core',
            call.=FALSE
        )
    }
    previous_blas_threads <- .cdrgam_blas_threads()
    on.exit(
        RhpcBLASctl::blas_set_num_threads(previous_blas_threads),
        add=TRUE
    )
    RhpcBLASctl::blas_set_num_threads(cores)
    y <- setup$y - setup$offset
    weights <- setup$w
    if (is.null(weights)) weights <- rep.int(1, length(y))
    if (any(!is.finite(weights)) || any(weights <= 0)) {
        stop('The sparse backend requires finite positive weights')
    }
    root_weights <- sqrt(weights)
    weighted_y <- y * root_weights
    crossprod_starts <- seq.int(
        1L,
        observation_count,
        by=min(crossprod_chunk_size, observation_count)
    )
    reporter$phase(
        'cross-product accumulation',
        observations=observation_count,
        coefficients=dimension,
        chunks=length(crossprod_starts)
    )
    XtX_sum <- .sparse_pairwise_sum()
    Xty <- numeric(dimension)
    row_sources <- lapply(matrices, .sparse_component_row_source)
    column_offsets <- cumsum(c(0, vapply(
        matrices, .sparse_component_ncol, numeric(1)
    )))[seq_along(matrices)]
    for (chunk_index in seq_along(crossprod_starts)) {
        start <- crossprod_starts[[chunk_index]]
        end <- min(observation_count, start + crossprod_chunk_size - 1L)
        rows <- start:end
        # The chunk is assembled over its nonempty columns only. A chunk
        # touches a few groups, so most of the design's columns are empty
        # there, and work proportional to every column would make the
        # accumulation grow with columns times chunks.
        chunk <- .sparse_compact_chunk(
            row_sources, column_offsets, start, end, root_weights[rows]
        )
        if (!is.null(chunk)) {
            XtX_sum$add(.sparse_expand_symmetric(
                .sparse_chunk_crossprod(chunk$X), chunk$columns, dimension
            ))
            Xty[chunk$columns] <- Xty[chunk$columns] + as.numeric(
                Matrix::crossprod(chunk$X, weighted_y[rows])
            )
        }
        if (reporter$level >= 3L) {
            reporter$emit(
                3L,
                'chunk complete',
                chunk=chunk_index,
                chunks=length(crossprod_starts),
                rows=end - start + 1L
            )
        }
    }
    rm(row_sources)
    XtX <- Matrix::forceSymmetric(XtX_sum$result(), uplo='U')
    penalty_count <- length(penalty_components)
    reporter$phase(
        'symbolic factorization',
        system_nonzeros=Matrix::nnzero(XtX),
        penalties=penalty_count
    )

    # Every smoothing-criterion evaluation has the same structural nonzero
    # pattern. Build its union once, map each penalty component into the
    # compressed-column value slot, and subsequently update only those numeric
    # values. Absolute values prevent cancellation from accidentally removing
    # a structurally possible entry from the symbolic factorization.
    # The penalties are summed among themselves first, so that the large
    # cross product is merged once rather than once per penalty.
    penalty_pattern_sum <- .sparse_pairwise_sum()
    for (component in penalty_components) penalty_pattern_sum$add(abs(component))
    penalty_pattern <- penalty_pattern_sum$result()
    system_pattern <- abs(Matrix::forceSymmetric(XtX, uplo='U'))
    if (!is.null(penalty_pattern)) {
        system_pattern <- system_pattern + penalty_pattern
    }
    system_template <- Matrix::forceSymmetric(system_pattern, uplo='U')
    template_columns <- rep.int(
        seq_len(dimension) - 1L,
        diff(methods::slot(system_template, 'p'))
    )
    template_keys <- .sparse_matrix_keys(
        methods::slot(system_template, 'i'),
        template_columns,
        dimension
    )
    map_system_values <- function(source) {
        source <- Matrix::forceSymmetric(source, uplo='U')
        triplet <- methods::as(source, 'TsparseMatrix')
        keys <- .sparse_matrix_keys(
            methods::slot(triplet, 'i'),
            methods::slot(triplet, 'j'),
            dimension
        )
        positions <- match(keys, template_keys)
        if (anyNA(positions)) {
            stop('Internal sparse-system pattern mapping failed')
        }
        list(positions=positions, values=methods::slot(triplet, 'x'))
    }
    base_mapping <- map_system_values(XtX)
    base_system_values <- numeric(length(template_keys))
    base_system_values[base_mapping$positions] <- base_mapping$values
    penalty_mappings <- lapply(penalty_components, map_system_values)
    unit_system_values <- base_system_values
    for (mapping in penalty_mappings) {
        unit_system_values[mapping$positions] <-
            unit_system_values[mapping$positions] + mapping$values
    }
    unit_system <- system_template
    methods::slot(unit_system, 'x') <- unit_system_values
    rank_resolution <- .rank_regularization(
        unit_system,
        rank_action,
        tolerance,
        penalty_strength,
        supernodal=supernodal
    )
    fixed_ridge <- rank_resolution$value
    if (gcv && fixed_ridge > 0) {
        stop(
            'Sparse GCV.Cp does not yet support rank_action="penalize"; ',
            'use an identifiable design or another rank action'
        )
    }
    if (fixed_ridge > 0) {
        diagonal_keys <- .sparse_matrix_keys(
            seq_len(dimension) - 1L,
            seq_len(dimension) - 1L,
            dimension
        )
        diagonal_positions <- match(diagonal_keys, template_keys)
        if (anyNA(diagonal_positions)) {
            stop('Internal sparse system is missing structural diagonal entries')
        }
        base_system_values[diagonal_positions] <-
            base_system_values[diagonal_positions] + fixed_ridge
        unit_system_values[diagonal_positions] <-
            unit_system_values[diagonal_positions] + fixed_ridge
        methods::slot(unit_system, 'x') <- unit_system_values
    }
    newton_max_parameters <- if (gcv) getOption(
        'cdrgam.gcv_newton_max_parameters',
        6L
    ) else 6L
    if (length(newton_max_parameters) != 1L ||
            !is.numeric(newton_max_parameters) ||
            !is.finite(newton_max_parameters) ||
            newton_max_parameters < 0 ||
            newton_max_parameters != as.integer(newton_max_parameters)) {
        stop(
            'cdrgam.gcv_newton_max_parameters must be a non-negative integer'
        )
    }
    newton_max_parameters <- as.integer(newton_max_parameters)
    checkpoint_signature <- .solver_checkpoint_signature(
        backend='sparse',
        formula=design$formula,
        observation_count=observation_count,
        dimension=dimension,
        sp_names=sp_names,
        Xty=Xty,
        system=unit_system
    )
    checkpoint_signature$optimizer <- list(
        optimizer_selection_policy=2L,
        criterion=criterion_method,
        gamma=if (gcv) gamma else NA_real_,
        gcv_initialization_policy=if (gcv) 1L else NA_integer_,
        outer_optimizer=outer_optimizer_requested,
        gradient=gradient_requested,
        trace_method=trace_method_requested,
        gradient_probes=gradient_probes,
        finite_difference_step=finite_difference_step,
        optimizer_maxit=optimizer_maxit,
        optimizer_adaptive_maxit=optimizer_adaptive_maxit,
        optimizer_gradient_tolerance=optimizer_gradient_tolerance,
        optimizer_trust_radius=optimizer_trust_radius,
        gcv_newton_max_parameters=if (gcv) newton_max_parameters else
            NA_integer_,
        restarts=restart_count,
        lower=-25,
        upper=25
    )
    checkpoint_state <- .checkpoint_validate(
        .checkpoint_read(checkpoint),
        checkpoint_signature,
        checkpoint
    )
    resumed <- !is.null(checkpoint_state)
    if (is.null(checkpoint_state) || isTRUE(checkpoint_state$legacy)) {
        legacy_state <- checkpoint_state
        checkpoint_state <- .new_checkpoint_state(
            checkpoint_signature,
            'sparse',
            restart_count
        )
        if (!is.null(legacy_state$log_sp)) {
            checkpoint_state$current_log_sp <- legacy_state$log_sp
            checkpoint_state$best_log_sp <- legacy_state$log_sp
            checkpoint_state$current_criterion <- legacy_state$criterion
            checkpoint_state$best_criterion <- legacy_state$criterion
        }
    }
    checkpoint_best <- checkpoint_state$best_criterion
    if (is.null(checkpoint_best) || !is.finite(checkpoint_best)) {
        checkpoint_best <- Inf
    }
    evaluation_count <- if (is.null(checkpoint_state$evaluation_count)) {
        0L
    } else {
        as.integer(checkpoint_state$evaluation_count)
    }
    checkpoint_last_written <- evaluation_count
    checkpoint_last_written_time <- proc.time()[['elapsed']]
    # The full smoothing-parameter vector is logged as one field, because the
    # reporter shortens vectors. While the fit improves it is logged at most
    # every `best_report_interval` seconds, so a run that is interrupted still
    # leaves a recent best in its log.
    best_report_interval <- 900
    best_reported_criterion <- Inf
    best_reported_time <- -Inf
    report_smoothing_parameters <- function(event, log_sp, criterion) {
        reporter$emit(
            1L,
            event,
            criterion=format(criterion, digits=12),
            log_sp=paste(
                sprintf('%s=%.6g', sp_names, log_sp),
                collapse=','
            )
        )
    }
    last_level_one_report <- -Inf
    if (resumed) {
        reporter$emit(
            1L,
            'checkpoint resumed',
            path=checkpoint,
            stage=checkpoint_state$stage,
            evaluations=evaluation_count,
            best=checkpoint_best
        )
    }
    schur_layout <- NULL
    if (identical(schur_method, 'always') && length(coefficient_groups)) {
        candidate_order <- order(vapply(
            coefficient_groups,
            function(group) sum(lengths(group)),
            numeric(1)
        ), decreasing=TRUE)
        # Validate against the absolute pattern that every evaluated system
        # is stored in, so that no smoothing parameters can couple blocks.
        triplet <- methods::as(system_pattern, 'TsparseMatrix')
        row_index <- methods::slot(triplet, 'i') + 1L
        column_index <- methods::slot(triplet, 'j') + 1L
        values <- methods::slot(triplet, 'x')
        for (candidate in candidate_order) {
            candidate_blocks <- unname(coefficient_groups[[candidate]])
            candidate_blocks <- candidate_blocks[lengths(candidate_blocks) > 0L]
            block_dimension <- sum(lengths(candidate_blocks))
            core <- setdiff(seq_len(dimension), unlist(candidate_blocks))
            if (length(candidate_blocks) < 2L || !length(core)) {
                next
            }
            labels <- integer(dimension)
            for (i in seq_along(candidate_blocks)) {
                labels[candidate_blocks[[i]]] <- i
            }
            left <- labels[row_index]
            right <- labels[column_index]
            invalid <- left > 0L & right > 0L & left != right & values != 0
            if (!any(invalid)) {
                schur_layout <- list(
                    group=names(coefficient_groups)[[candidate]],
                    core=core,
                    blocks=candidate_blocks
                )
                break
            }
        }
    }
    if (identical(schur_method, 'always') && is.null(schur_layout)) {
        stop('No valid response-aligned block partition was found for Schur fitting')
    }
    schur_trace_plan <- if (is.null(schur_layout)) {
        NULL
    } else {
        .sparse_schur_trace_plan(schur_layout, penalty_components)
    }
    if (identical(trace_method, 'schur_inverse') &&
            is.null(schur_trace_plan)) {
        stop(
            'sparse_control$trace_method="schur_inverse" requires a Schur ',
            'factorization with block-diagonal penalties'
        )
    }
    if (identical(trace_method, 'auto')) {
        trace_method <- if (is.null(schur_trace_plan)) {
            'solve'
        } else {
            'schur_inverse'
        }
    }
    active_schur_trace_plan <- if (identical(trace_method, 'schur_inverse')) {
        schur_trace_plan
    } else {
        NULL
    }
    factor_template <- if (is.null(schur_layout)) {
        .cdr_sparse_cholesky(Matrix::Cholesky(
            unit_system,
            LDL=FALSE,
            perm=TRUE,
            super=supernodal
        ))
    } else {
        NULL
    }
    if (is.null(schur_layout) && is.null(factor_template)) .rank_error(rank_action)
    objective_cache <- new.env(hash=TRUE, parent=emptyenv())
    gradient_probe_matrix <- NULL
    numeric_update_count <- 0L
    parallel_gradient_factorizations <- 0L
    full_factorization_count <- 0L
    numeric_update_error <- NULL
    last_solution_key <- NULL
    last_solution <- NULL
    objective_seconds <- numeric()
    exact_gradient_seconds <- numeric()
    optimizer_selection <- NULL
    invalid_criterion <- 1e100

    cache_key <- function(log_sp) {
        # A model without smoothing parameters still needs a valid name.
        if (!length(log_sp)) return('\034')
        paste(formatC(log_sp, digits=17, format='fg'), collapse='\034')
    }

    # The key of the most recent point whose objective could not be
    # evaluated. L-BFGS-B requests the gradient at every trial point, and a
    # finite-difference gradient around a point that failed would spend one
    # factorization per coordinate on the same failure.
    last_invalid_key <- NULL
    invalid_result <- function(key, retain) {
        last_invalid_key <<- key
        if (retain) NULL else invalid_criterion
    }

    # Each failed factorization records its solver message. A matrix that is
    # not positive definite fails identically under any factorization, so it
    # does not trigger a fresh full Cholesky factorization, which would
    # repeat the symbolic analysis and allocate a second factor.
    factor_failure <- NULL
    record_factor_failure <- function(condition) {
        factor_failure <<- conditionMessage(condition)
        NULL
    }
    not_positive_definite <- function(message) {
        !is.null(message) && grepl(
            'positive definite|dpotrf failed with code [1-9]',
            message
        )
    }
    stabilized_factorization_count <- 0L
    schur_fallback_reported <- FALSE
    # Positions of the diagonal entries in the stored upper triangle, for the
    # stabilizing ridge below.
    diagonal_positions <- local({
        column_pointers <- methods::slot(system_template, 'p')
        row_indices <- methods::slot(system_template, 'i')
        columns <- rep.int(
            seq_len(ncol(system_template)) - 1L,
            diff(column_pointers)
        )
        which(row_indices == columns)
    })
    # Relative ridges tried, in order, when the penalized system is not
    # numerically positive definite. Penalties that approach zero on terms
    # whose column spaces nearly overlap leave X'X + S(lambda) singular to
    # rounding even though every coefficient combination of interest is
    # still identified through the fitted values. A ridge of rho times the
    # diagonal restores a factorization; the evaluation is then reported as
    # stabilized, and a final solution that needed it raises a warning.
    stabilizing_ridges <- c(1e-12, 1e-10, 1e-8)
    factor_values <- function(system_values) {
        system <- system_template
        methods::slot(system, 'x') <- system_values
        if (!is.null(schur_layout)) {
            factor <- .factor_schur_system(
                system, schur_layout, supernodal,
                on_error=record_factor_failure
            )
            if (is.null(factor) && !not_positive_definite(factor_failure)) {
                # A full factorization repeats the symbolic analysis and is
                # far more expensive than the Schur path, so report it.
                if (!schur_fallback_reported) {
                    reporter$emit(
                        1L,
                        'Schur factorization unavailable; using full Cholesky',
                        reason=factor_failure
                    )
                    schur_fallback_reported <<- TRUE
                }
                full_factorization_count <<- full_factorization_count + 1L
                factor <- tryCatch(Matrix::Cholesky(
                    system,
                    LDL=FALSE,
                    perm=TRUE,
                    super=supernodal
                ), warning=record_factor_failure, error=record_factor_failure)
            } else if (!is.null(factor)) {
                numeric_update_count <<- numeric_update_count + 1L
            }
            return(list(system=system, factor=factor))
        }
        record_update_failure <- function(condition) {
            if (is.null(numeric_update_error)) {
                numeric_update_error <<- conditionMessage(condition)
            }
            record_factor_failure(condition)
        }
        factor <- tryCatch(
            Matrix::update(factor_template, system),
            warning=record_update_failure,
            error=record_update_failure
        )
        if (is.null(factor) && !not_positive_definite(factor_failure)) {
            full_factorization_count <<- full_factorization_count + 1L
            factor <- tryCatch(Matrix::Cholesky(
                system,
                LDL=FALSE,
                perm=TRUE,
                super=supernodal
            ), warning=record_factor_failure, error=record_factor_failure)
        } else if (!is.null(factor)) {
            numeric_update_count <<- numeric_update_count + 1L
        }
        list(system=system, factor=factor)
    }
    factor_system <- function(sp) {
        factor_failure <<- NULL
        system_values <- base_system_values
        for (i in seq_along(penalty_mappings)) {
            mapping <- penalty_mappings[[i]]
            system_values[mapping$positions] <-
                system_values[mapping$positions] + sp[[i]] * mapping$values
        }
        factored <- factor_values(system_values)
        factored$stabilization <- 0
        if (!is.null(factored$factor) ||
                !not_positive_definite(factor_failure)) {
            return(factored)
        }
        attempt <- .sparse_ridged_factor(
            system_values,
            diagonal_positions,
            factor_values,
            stabilizing_ridges
        )
        if (is.null(attempt)) return(factored)
        stabilized_factorization_count <<- stabilized_factorization_count + 1L
        attempt
    }

    evaluate <- function(log_sp, retain=FALSE, record=TRUE) {
        if (!retain && record) evaluation_count <<- evaluation_count + 1L
        key <- cache_key(log_sp)
        if (!retain && record &&
                exists(key, envir=objective_cache, inherits=FALSE)) {
            if (reporter$level >= 3L) {
                reporter$emit(
                    3L,
                    'cached objective',
                    evaluation=evaluation_count
                )
            }
            return(get(key, envir=objective_cache, inherits=FALSE))
        }
        evaluation_started <- proc.time()[['elapsed']]
        sp <- exp(log_sp)
        factored <- factor_system(sp)
        if (is.null(factored$factor)) {
            if (!retain && record) {
                # The smoothing parameters and solver message identify the
                # failing point so it can be reproduced outside the fit.
                reporter$emit(
                    1L,
                    'factorization failed',
                    evaluation=evaluation_count,
                    reason=if (is.null(factor_failure)) {
                        if (is.null(schur_layout)) 'numeric update failed'
                        else 'Schur factorization failed'
                    } else factor_failure,
                    log_sp=paste(
                        sprintf('%s=%.4g', sp_names, log_sp),
                        collapse=','
                    )
                )
            }
            return(invalid_result(key, retain))
        }
        if (factored$stabilization > 0 && !retain && record) {
            reporter$emit(
                1L,
                'stabilized factorization',
                evaluation=evaluation_count,
                ridge=format(factored$stabilization, digits=3),
                reason=factor_failure
            )
        }
        penalty_det <- if (gcv) NULL else
            .sparse_penalty_logdet(blocks, sp)
        residual_df <- if (gcv) NA_real_ else
            observation_count - (dimension - penalty_det$rank)
        if (!gcv && residual_df <= 0) {
            stop('Insufficient observations for Gaussian REML estimation')
        }
        coefficients <- .cdr_factor_solve(factored$factor, Xty)
        # At the penalized least-squares solution,
        #   ||y-Xb||^2 + b'Sb = y'y - b'X'y.
        # This avoids an n-by-p matrix product on every REML evaluation.
        penalized_rss <- as.numeric(Matrix::crossprod(weighted_y) -
            Matrix::crossprod(coefficients, Xty))
        if (!is.finite(penalized_rss) || penalized_rss <= 0) {
            return(invalid_result(key, retain))
        }
        if (gcv) {
            penalty_quadratic <- sum(vapply(
                seq_len(penalty_count),
                function(i) as.numeric(Matrix::crossprod(
                    coefficients,
                    (sp[[i]] * penalty_components[[i]]) %*% coefficients
                )),
                numeric(1)
            ))
            residual_rss <- penalized_rss - penalty_quadratic
            penalty_trace <- .sparse_logdet_scores(
                factored$factor,
                penalty_components,
                sp,
                supports=penalty_supports,
                chunk_size=trace_chunk_size,
                schur_plan=active_schur_trace_plan
            )
            effective_df <- dimension - sum(penalty_trace)
            denominator <- observation_count - gamma * effective_df
            if (!is.finite(residual_rss) || residual_rss <= 0 ||
                    !is.finite(effective_df) || denominator <= 0) {
                return(invalid_result(key, retain))
            }
            criterion <- as.numeric(
                observation_count * residual_rss / denominator^2
            )
            log_det_system <- NA_real_
        } else {
            residual_rss <- NA_real_
            penalty_trace <- NULL
            effective_df <- NA_real_
            log_det_system <- .cdr_factor_logdet(factored$factor)
            criterion <- as.numeric(
                residual_df * log(penalized_rss / residual_df) +
                    log_det_system - penalty_det$value
            )
        }
        if (!is.finite(criterion)) {
            if (!retain && record) {
                reporter$emit(
                    1L,
                    'invalid objective',
                    evaluation=evaluation_count
                )
            }
            return(invalid_result(key, retain))
        }
        elapsed_objective <- proc.time()[['elapsed']] - evaluation_started
        objective_seconds <<- c(
            utils::tail(objective_seconds, 99L),
            elapsed_objective
        )
        if (!retain && record) assign(key, criterion, envir=objective_cache)
        if (!retain && record) {
            new_best <- criterion < checkpoint_best
            now <- proc.time()[['elapsed']]
            level_one_due <- evaluation_count == 1L ||
                evaluation_count %% 10L == 0L ||
                (new_best && now - last_level_one_report >= 5)
            should_report <- reporter$level >= 2L || level_one_due
            if (should_report) {
                reporter$emit(
                    if (level_one_due) 1L else 2L,
                    if (new_best) 'new best' else 'evaluation',
                    evaluation=evaluation_count,
                    criterion=format(criterion, digits=10),
                    seconds=format(elapsed_objective, digits=5),
                    sp=format(sp, digits=5)
                )
                if (level_one_due) last_level_one_report <<- now
            }
            checkpoint_state$current_log_sp <<- log_sp
            checkpoint_state$current_criterion <<- criterion
            checkpoint_state$evaluation_count <<- evaluation_count
            if (new_best) {
                checkpoint_best <<- criterion
                checkpoint_state$best_log_sp <<- log_sp
                checkpoint_state$best_criterion <<- criterion
            }
            if (checkpoint_best < best_reported_criterion &&
                    now - best_reported_time >= best_report_interval) {
                report_smoothing_parameters(
                    'best smoothing parameters',
                    checkpoint_state$best_log_sp,
                    checkpoint_best
                )
                best_reported_criterion <<- checkpoint_best
                best_reported_time <<- now
            }
            if (!is.null(checkpoint) &&
                    (evaluation_count - checkpoint_last_written >= 10L ||
                     now - checkpoint_last_written_time >= 60)) {
                checkpoint_state$updated_at <<- as.character(Sys.time())
                .checkpoint_write(checkpoint_state, checkpoint)
                checkpoint_last_written <<- evaluation_count
                checkpoint_last_written_time <<- now
            }
        }
        retained <- c(factored, list(
            criterion=criterion,
            sp=sp,
            coefficients=as.numeric(coefficients),
            penalized_rss=penalized_rss,
            residual_rss=residual_rss,
            effective_df=effective_df,
            penalty_trace=penalty_trace,
            reml_df=residual_df,
            log_det_system=log_det_system,
            penalty_logdet=if (gcv) NA_real_ else penalty_det$value
        ))
        last_solution_key <<- key
        last_solution <<- retained
        if (!retain) return(criterion)
        retained
    }

    retained_solution <- function(log_sp) {
        key <- cache_key(log_sp)
        if (!is.null(last_solution_key) &&
                identical(key, last_solution_key)) {
            last_solution
        } else {
            evaluate(log_sp, retain=TRUE)
        }
    }

    exact_gradient <- function(log_sp) {
        gradient_started <- proc.time()[['elapsed']]
        retained <- retained_solution(log_sp)
        if (is.null(retained)) return(rep.int(0, penalty_count))
        sp <- exp(log_sp)
        score <- if (gcv) {
            .sparse_exact_gcv_gradient(
                retained$factor,
                sp,
                penalty_components,
                penalty_supports,
                retained$coefficients,
                retained$residual_rss,
                retained$effective_df,
                observation_count,
                gamma=gamma,
                chunk_size=trace_chunk_size,
                element_limit=if (identical(
                    gradient_requested,
                    'auto'
                )) {
                    max(
                        1,
                        optimizer_selection$gcv_gradient_memory$retained_elements
                    )
                } else {
                    getOption(
                        'cdrgam.max_analytic_hessian_elements',
                        2e8
                    )
                }
            )
        } else {
            penalty_score <- .sparse_penalty_logdet_score(
                blocks,
                sp,
                penalty_count
            )
            determinant_scores <- .sparse_logdet_scores(
                retained$factor,
                penalty_components,
                sp,
                supports=penalty_supports,
                chunk_size=trace_chunk_size,
                schur_plan=active_schur_trace_plan
            )
            coefficients <- retained$coefficients
            vapply(seq_len(penalty_count), function(i) {
                derivative <- sp[[i]] * penalty_components[[i]]
                rss_score <- as.numeric(Matrix::crossprod(
                    coefficients,
                    derivative %*% coefficients
                ))
                retained$reml_df * rss_score /
                    retained$penalized_rss + determinant_scores[[i]] -
                    penalty_score[[i]]
            }, numeric(1))
        }
        elapsed_gradient <- proc.time()[['elapsed']] - gradient_started
        exact_gradient_seconds <<- c(
            utils::tail(exact_gradient_seconds, 99L),
            elapsed_gradient
        )
        optimizer_selection$measured_exact_seconds <<-
            exact_gradient_seconds
        optimizer_selection$median_exact_seconds <<-
            stats::median(exact_gradient_seconds)
        checkpoint_state$optimizer_selection <<- optimizer_selection
        if (reporter$level >= 2L) {
            reporter$emit(
                2L,
                'exact gradient',
                seconds=format(elapsed_gradient, digits=5),
                maximum=format(max(abs(score)), digits=5)
            )
        }
        score
    }

    gcv_hessian_cache <- new.env(parent=emptyenv())
    gcv_hessian_evaluations <- 0L
    gcv_hessian <- function(log_sp) {
        key <- cache_key(log_sp)
        if (exists(key, envir=gcv_hessian_cache, inherits=FALSE)) {
            return(get(key, envir=gcv_hessian_cache, inherits=FALSE))
        }
        differentiated <- .central_difference_jacobian(
            exact_gradient,
            log_sp,
            step=hessian_step
        )
        gcv_hessian_evaluations <<- gcv_hessian_evaluations +
            differentiated$evaluations
        assign(
            key,
            differentiated$hessian,
            envir=gcv_hessian_cache
        )
        differentiated$hessian
    }

    curvature_convergence_assessment <- function(
            log_sp,
            criterion,
            gradient,
            objective_noise=0
    ) {
        method <- if (hessian_method %in% c('analytic', 'gradient')) {
            hessian_method
        } else {
            'analytic'
        }
        reporter$emit(
            1L,
            'curvature convergence assessment started',
            method=method,
            criterion=format(criterion, digits=10),
            projected_gradient=format(max(abs(gradient)), digits=5)
        )
        retained <- retained_solution(log_sp)
        if (is.null(retained)) {
            stop('Could not retain the current sparse solution')
        }
        curvature <- if (identical(method, 'analytic')) {
            analytic <- .sparse_analytic_profiled_hessian(
                retained$factor,
                blocks,
                retained$sp,
                penalty_components,
                penalty_supports,
                retained$coefficients,
                retained$penalized_rss,
                retained$reml_df,
                chunk_size=trace_chunk_size,
                element_limit=.sparse_analytic_hessian_element_limit(
                    hessian_requested,
                    hessian_selection
                )
            )
            list(
                hessian=analytic$hessian,
                evaluations=0L,
                rhs=analytic$rhs,
                retained_elements=analytic$retained_elements
            )
        } else {
            differentiated <- .central_difference_jacobian(
                exact_gradient,
                log_sp,
                step=hessian_step
            )
            list(
                hessian=differentiated$hessian,
                evaluations=differentiated$evaluations,
                rhs=NA_integer_,
                retained_elements=0
            )
        }
        assessment <- .analytic_outer_convergence_assessment(
            curvature$hessian,
            gradient,
            criterion,
            optimizer_gradient_tolerance,
            optimizer_trust_radius,
            objective_noise,
            parameters=log_sp,
            lower=lower_bound,
            upper=upper_bound
        )
        assessment$message <- sub('^analytic', method, assessment$message)
        assessment$diagnostics$method <- method
        assessment$diagnostics$evaluations <- curvature$evaluations
        assessment$diagnostics$rhs <- curvature$rhs
        assessment$diagnostics$retained_elements <-
            curvature$retained_elements
        reporter$emit(
            1L,
            if (assessment$converged) {
                'curvature convergence certified'
            } else {
                'curvature recovery requested'
            },
            method=method,
            predicted_improvement=format(
                assessment$diagnostics$predicted_improvement,
                digits=5
            ),
            newton_step_max=format(
                assessment$diagnostics$newton_step_max,
                digits=5
            ),
            unresolved_gradient=format(
                assessment$diagnostics$unresolved_gradient,
                digits=5
            ),
            minimum_eigenvalue=format(
                assessment$diagnostics$minimum_eigenvalue,
                digits=5
            )
        )
        assessment
    }

    stochastic_gradient <- function(log_sp) {
        gradient_started <- proc.time()[['elapsed']]
        retained <- retained_solution(log_sp)
        if (is.null(retained)) return(rep.int(0, penalty_count))
        sp <- exp(log_sp)
        penalty_score <- .sparse_penalty_logdet_score(
            blocks,
            sp,
            penalty_count
        )
        inverse_probes <- .cdr_factor_solve(
            retained$factor,
            gradient_probe_matrix
        )
        inverse_probes <- as.matrix(inverse_probes)
        score <- numeric(penalty_count)
        coefficients <- retained$coefficients
        for (i in seq_len(penalty_count)) {
            derivative <- sp[[i]] * penalty_components[[i]]
            rss_score <- as.numeric(Matrix::crossprod(
                coefficients,
                derivative %*% coefficients
            ))
            derivative_probes <- as.matrix(
                derivative %*% gradient_probe_matrix
            )
            determinant_score <- mean(colSums(
                inverse_probes * derivative_probes
            ))
            score[[i]] <- retained$reml_df * rss_score /
                retained$penalized_rss + determinant_score -
                penalty_score[[i]]
        }
        if (reporter$level >= 2L) {
            reporter$emit(
                2L,
                'stochastic gradient',
                probes=gradient_probes,
                seconds=format(
                    proc.time()[['elapsed']] - gradient_started,
                    digits=5
                ),
                maximum=format(max(abs(score)), digits=5)
            )
        }
        score
    }

    finite_gradient <- function(log_sp) {
        gradient_started <- proc.time()[['elapsed']]
        points <- vector('list', 2L * penalty_count)
        widths <- numeric(penalty_count)
        for (i in seq_len(penalty_count)) {
            lower_point <- upper_point <- log_sp
            lower_point[[i]] <- max(
                lower_bound[[i]],
                log_sp[[i]] - finite_difference_step
            )
            upper_point[[i]] <- min(
                upper_bound[[i]],
                log_sp[[i]] + finite_difference_step
            )
            points[[2L * i - 1L]] <- lower_point
            points[[2L * i]] <- upper_point
            widths[[i]] <- upper_point[[i]] - lower_point[[i]]
        }
        worker <- function(point) evaluate(
            point,
            retain=FALSE,
            record=FALSE
        )
        values <- if (gradient_workers > 1L) {
            .cdrgam_with_blas_threads(gradient_plan$blas_threads, {
                results <- parallel::mclapply(
                    points,
                    worker,
                    mc.cores=gradient_workers,
                    mc.preschedule=TRUE,
                    mc.set.seed=FALSE
                )
                valid <- vapply(
                    results,
                    function(value) is.numeric(value) &&
                        length(value) == 1L && is.finite(value),
                    logical(1)
                )
                if (!all(valid)) {
                    stop(
                        'Parallel finite-difference gradient evaluation failed'
                    )
                }
                vapply(results, as.numeric, numeric(1))
            })
        } else {
            vapply(points, worker, numeric(1))
        }
        if (length(values) != length(points) || any(!is.finite(values))) {
            stop('Parallel finite-difference gradient evaluation failed')
        }
        evaluation_count <<- evaluation_count + length(points)
        parallel_gradient_factorizations <<-
            parallel_gradient_factorizations + length(points)
        checkpoint_state$evaluation_count <<- evaluation_count
        score <- (values[seq.int(2L, length(values), by=2L)] -
            values[seq.int(1L, length(values), by=2L)]) / widths
        reporter$emit(
            1L,
            'finite gradient',
            evaluations=length(points),
            workers=gradient_workers,
            blas_threads=gradient_plan$blas_threads,
            seconds=format(
                proc.time()[['elapsed']] - gradient_started,
                digits=5
            ),
            maximum=format(max(abs(score)), digits=5)
        )
        score
    }

    canonical_initial <- if (gcv) {
        log(.cdrgam_initial_sp_from_diagonal(
            abs(Matrix::diag(XtX)),
            penalty_components
        ))
    } else {
        rep.int(0, penalty_count)
    }
    initial <- canonical_initial
    initialization <- if (gcv) {
        'GCV information-to-penalty scale'
    } else {
        'canonical unit smoothing parameters'
    }
    checkpoint_initial <- if (!is.null(checkpoint_state$current_log_sp)) {
        checkpoint_state$current_log_sp
    } else {
        checkpoint_state$best_log_sp
    }
    # A missing checkpoint has length zero, which would otherwise match a
    # model with no smoothing parameters left.
    if (!is.null(checkpoint_initial) &&
            length(checkpoint_initial) == penalty_count &&
            all(is.finite(checkpoint_initial))) {
        initial <- checkpoint_initial
        initialization <- 'checkpoint'
    } else if (!is.null(initial_log_sp)) {
        if (!is.numeric(initial_log_sp) || is.null(names(initial_log_sp)) ||
                anyDuplicated(names(initial_log_sp)) ||
                any(!is.finite(initial_log_sp))) {
            stop('initial_log_sp must be a finite named numeric vector')
        }
        positions <- match(sp_names, names(initial_log_sp))
        if (anyNA(positions)) {
            stop(
                'Initial smoothing parameters do not cover the fitted model: ',
                paste(sp_names[is.na(positions)], collapse=', '),
                call.=FALSE
            )
        }
        initial <- as.numeric(initial_log_sp[positions])
        initialization <- if (is.null(initial_source)) {
            'supplied warm start'
        } else {
            initial_source
        }
    }
    checkpoint_complete <- checkpoint_state$stage %in% c(
        'optimization_complete', 'complete'
    ) && !is.null(checkpoint_state$optimization)
    probe <- .cdrgam_measure_peak_growth(evaluate(
        initial,
        retain=FALSE,
        record=!checkpoint_complete
    ))
    probe_value <- probe$value
    if (!is.finite(probe_value) || is.null(last_solution)) {
        stop(
            'Could not evaluate the initial sparse ',
            criterion_method,
            ' objective'
        )
    }
    # A worker allocates at least what one objective evaluation did here;
    # the nonzero-count formula alone missed most of that on large fits.
    gradient_worker_bytes <- max(
        .cdrgam_sparse_worker_bytes(
            last_solution$system,
            last_solution$factor
        ),
        probe$bytes,
        na.rm=TRUE
    )
    gradient_plan <- .cdrgam_memory_parallel_plan(
        cores,
        max(1L, 2L * gradient_penalty_count),
        gradient_workers_requested,
        gradient_worker_bytes
    )
    gradient_workers <- gradient_plan$workers
    selection_gradient_requested <- gradient_requested
    selection_outer_optimizer_requested <- if (gcv && identical(
            outer_optimizer_requested, 'auto'
        )) {
        'lbfgsb'
    } else if (gcv && identical(outer_optimizer_requested, 'newton')) {
        'bfgs_trust'
    } else {
        outer_optimizer_requested
    }
    optimizer_selection <- .sparse_optimizer_selection(
        gradient_requested=selection_gradient_requested,
        outer_optimizer_requested=selection_outer_optimizer_requested,
        trace_method=trace_method,
        factor=last_solution$factor,
        objective_seconds=utils::tail(objective_seconds, 1L),
        exact_trace_rhs=exact_trace_rhs,
        penalty_count=penalty_count,
        gradient_workers=gradient_workers,
        dimension=dimension,
        saved=checkpoint_state$optimizer_selection
    )
    # An estimate that prefers finite differences is checked by timing one
    # warm objective evaluation and one exact gradient at the starting point.
    # Together they cost a few evaluations, far less than one
    # finite-difference gradient when the choice matters.
    if (!gcv && identical(selection_gradient_requested, 'auto') &&
            identical(optimizer_selection$gradient, 'finite') &&
            identical(
                optimizer_selection$reason,
                'predicted finite differences are faster'
            )) {
        # exact_gradient() records its timing in the checkpoint's selection;
        # the new selection must start from the state before this timing.
        saved_selection <- checkpoint_state$optimizer_selection
        timing_started <- proc.time()[['elapsed']]
        evaluate(initial, retain=FALSE, record=FALSE)
        warm_objective_seconds <- proc.time()[['elapsed']] - timing_started
        timing_started <- proc.time()[['elapsed']]
        measured_score <- exact_gradient(initial)
        measured_exact <- proc.time()[['elapsed']] - timing_started
        if (all(is.finite(measured_score))) {
            optimizer_selection <- .sparse_optimizer_selection(
                gradient_requested=selection_gradient_requested,
                outer_optimizer_requested=selection_outer_optimizer_requested,
                trace_method=trace_method,
                factor=last_solution$factor,
                objective_seconds=utils::tail(objective_seconds, 1L),
                exact_trace_rhs=exact_trace_rhs,
                penalty_count=penalty_count,
                gradient_workers=gradient_workers,
                dimension=dimension,
                saved=saved_selection,
                measured_objective_seconds=warm_objective_seconds,
                measured_exact_seconds=measured_exact
            )
            optimizer_selection$reason <- paste(
                'measured:', optimizer_selection$reason
            )
        }
        checkpoint_state$optimizer_selection <- saved_selection
    }
    if (gcv) {
        gcv_gradient_memory <- .sparse_select_hessian_method(
            'auto',
            penalty_supports,
            dimension,
            trace_chunk_size,
            components=penalty_components
        )
        if (identical(gradient_requested, 'auto') &&
                identical(optimizer_selection$gradient, 'exact') &&
                !identical(gcv_gradient_memory$method, 'analytic')) {
            optimizer_selection$gradient <- 'finite'
            optimizer_selection$reason <- paste(
                'exact GCV gradient exceeds the automatic memory budget;',
                'using finite differences'
            )
        }
        use_newton <- identical(optimizer_selection$gradient, 'exact') &&
            if (identical(outer_optimizer_requested, 'newton')) {
                TRUE
            } else if (identical(outer_optimizer_requested, 'auto')) {
                penalty_count <= newton_max_parameters
            } else {
                FALSE
            }
        optimizer_selection$outer_optimizer <- if (use_newton) {
            'newton'
        } else {
            'lbfgsb'
        }
        optimizer_selection$reason <- paste0(
            optimizer_selection$reason,
            if (use_newton) {
                '; sparse GCV uses safeguarded Newton curvature'
            } else if (identical(optimizer_selection$gradient, 'exact') &&
                    identical(outer_optimizer_requested, 'auto')) {
                paste0(
                    '; smoothing-parameter count exceeds the automatic ',
                    'Newton limit (', newton_max_parameters, '); using L-BFGS-B'
                )
            } else {
                '; sparse GCV uses L-BFGS-B'
            }
        )
        optimizer_selection$gcv_gradient_memory <- gcv_gradient_memory
        optimizer_selection$gcv_newton_max_parameters <-
            newton_max_parameters
    }
    gradient_method <- optimizer_selection$gradient
    outer_optimizer <- optimizer_selection$outer_optimizer
    exact_gradient_seconds <- optimizer_selection$measured_exact_seconds
    if (is.null(exact_gradient_seconds)) exact_gradient_seconds <- numeric()
    gradient_probe_matrix <- if (gradient_method %in% c(
        'stochastic', 'hybrid'
    )) {
        .deterministic_rademacher(dimension, gradient_probes)
    } else {
        NULL
    }
    checkpoint_state$optimizer_selection <- optimizer_selection
    checkpoint_state$updated_at <- as.character(Sys.time())
    if (!is.null(checkpoint)) .checkpoint_write(checkpoint_state, checkpoint)
    reporter$emit(
        1L,
        'optimizer selected',
        requested_gradient=gradient_requested,
        gradient=gradient_method,
        requested_outer_optimizer=outer_optimizer_requested,
        outer_optimizer=outer_optimizer,
        trace_method=trace_method,
        reason=optimizer_selection$reason,
        gradient_workers=gradient_workers,
        charged_worker_mib=format(
            gradient_plan$charged_worker_bytes / 1024^2,
            digits=6
        ),
        objective_seconds=format(
            optimizer_selection$objective_seconds,
            digits=5
        ),
        predicted_exact_seconds=format(
            optimizer_selection$predicted_exact_seconds,
            digits=5
        ),
        predicted_finite_seconds=format(
            optimizer_selection$predicted_finite_seconds,
            digits=5
        ),
        exact_core_mib=format(
            optimizer_selection$exact_core_bytes / 1024^2,
            digits=5
        )
    )
    reporter$emit(
        1L,
        'optimizer initialization',
        source=initialization,
        smoothing_parameters=penalty_count,
        minimum_log_sp=format(min(initial), digits=5),
        maximum_log_sp=format(max(initial), digits=5)
    )
    guarded_gradient <- function(gradient) {
        .sparse_guarded_gradient(
            gradient,
            key=cache_key,
            failed=function(key) identical(key, last_invalid_key) &&
                !exists(key, envir=objective_cache, inherits=FALSE),
            on_skip=function() reporter$emit(
                1L,
                'gradient skipped at failed point',
                evaluation=evaluation_count
            )
        )
    }
    lower_bound <- rep.int(-25, penalty_count)
    upper_bound <- rep.int(if (gcv) 35 else 25, penalty_count)
    optimization_arguments <- list(
        par=initial,
        fn=evaluate,
        method='L-BFGS-B',
        lower=lower_bound,
        upper=upper_bound,
        control=list(
            factr=1e7,
            pgtol=optimizer_gradient_tolerance,
            maxit=optimizer_maxit
        )
    )
    if (identical(gradient_method, 'exact')) {
        optimization_arguments$gr <- exact_gradient
    } else if (gradient_method %in% c('stochastic', 'hybrid')) {
        optimization_arguments$gr <- stochastic_gradient
    } else if (identical(gradient_method, 'finite')) {
        # Supplied even for one worker, so that the guard below also covers
        # what would otherwise be optim()'s internal differences.
        optimization_arguments$gr <- finite_gradient
    }
    if (is.function(optimization_arguments$gr)) {
        optimization_arguments$gr <- guarded_gradient(
            optimization_arguments$gr
        )
    }
    hessian_selection <- .sparse_select_hessian_method(
        hessian_requested,
        penalty_supports,
        dimension,
        trace_chunk_size,
        components=penalty_components
    )
    if (gcv) {
        hessian_selection$method <- if (identical(
                hessian_requested,
                'none'
            )) {
            'none'
        } else if (identical(hessian_requested, 'profiled')) {
            'profiled'
        } else if (identical(hessian_requested, 'gradient')) {
            'gradient'
        } else if (identical(gradient_method, 'exact')) {
            'gradient'
        } else {
            'profiled'
        }
        hessian_selection$reason <- if (identical(
                hessian_selection$method,
                'none'
            )) {
            'GCV Hessian disabled explicitly'
        } else if (identical(hessian_selection$method, 'gradient')) {
            paste(
                'GCV Hessian differentiates the exact sparse gradient',
                'within the available memory budget'
            )
        } else {
            paste(
                'exact GCV gradient exceeds the memory budget;',
                'differentiating the scalar criterion'
            )
        }
    }
    hessian_method <- hessian_selection$method
    expected_hessian_factorizations <- switch(
        hessian_method,
        gradient=2L * penalty_count,
        analytic=0L,
        profiled=1L + 2L * penalty_count^2L,
        optimhess=1L + 2L * (penalty_count + 1L)^2L,
        defer=0L,
        none=0L
    )
    active_restart <- 0L
    optimizer_progress_callback <- function(record) {
        optimizer_state <- record$optimizer_state
        record$optimizer_state <- NULL
        record$restart <- active_restart
        record$postfit_hessian_factorizations <-
            expected_hessian_factorizations
        record$median_objective_seconds <- if (length(objective_seconds)) {
            stats::median(objective_seconds)
        } else {
            NA_real_
        }
        record$estimated_postfit_hessian_seconds <-
            record$postfit_hessian_factorizations *
            record$median_objective_seconds
        checkpoint_state$current_log_sp <<- record$parameters
        checkpoint_state$current_criterion <<- record$criterion
        checkpoint_state$optimizer_state <<- optimizer_state
        checkpoint_state$optimizer_progress <<- record
        optimizer_history <- checkpoint_state$optimizer_history
        if (is.null(optimizer_history)) optimizer_history <- list()
        optimizer_history[[length(optimizer_history) + 1L]] <- record
        if (length(optimizer_history) > 1000L) {
            optimizer_history <- utils::tail(optimizer_history, 1000L)
        }
        checkpoint_state$optimizer_history <<- optimizer_history
        checkpoint_state$updated_at <<- as.character(Sys.time())
        if (!is.null(checkpoint)) {
            .checkpoint_write(checkpoint_state, checkpoint)
            checkpoint_last_written <<- evaluation_count
            checkpoint_last_written_time <<- proc.time()[['elapsed']]
        }
        reporter$emit(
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
            hessian_factorizations=record$postfit_hessian_factorizations,
            estimated_hessian_seconds=format(
                record$estimated_postfit_hessian_seconds,
                digits=5
            )
        )
        invisible(record)
    }
    run_optimizer <- function(arguments) {
        warm <- if (outer_optimizer %in% c('bfgs_trust', 'newton')) {
            .safeguarded_outer_bfgs(
                par=arguments$par,
                fn=arguments$fn,
                gr=exact_gradient,
                lower=arguments$lower,
                upper=arguments$upper,
                maxit=optimizer_maxit,
                adaptive_maxit=optimizer_adaptive_maxit,
                gradient_tolerance=optimizer_gradient_tolerance,
                initial_radius=optimizer_trust_radius,
                progress=optimizer_progress_callback,
                state=arguments$optimizer_state,
                convergence_assessment=curvature_convergence_assessment,
                hessian_fn=if (identical(outer_optimizer, 'newton')) {
                    gcv_hessian
                } else {
                    NULL
                }
            )
        } else {
            do.call(stats::optim, arguments)
        }
        if (!identical(gradient_method, 'hybrid')) return(warm)
        reporter$emit(
            1L,
            'exact-score refinement started',
            criterion=format(warm$value, digits=10)
        )
        refinement_arguments <- arguments
        refinement_arguments$par <- warm$par
        refinement_arguments$gr <- exact_gradient
        refined <- do.call(stats::optim, refinement_arguments)
        refined$stochastic_warmup <- warm
        refined
    }
    start_points <- list(canonical_initial)
    if (restart_count > 0L) {
        restart_shifts <- c(-4, 4, -8, 8)
        for (i in seq_len(restart_count)) {
            if (i <= length(restart_shifts)) {
                candidate <- rep.int(restart_shifts[[i]], penalty_count)
            } else {
                candidate <- 6 * sin(
                    seq_len(penalty_count) * (i + sqrt(5))
                )
            }
            start_points[[length(start_points) + 1L]] <- candidate
        }
    }
    reporter$phase(
        'smoothing-parameter optimization',
        smoothing_parameters=penalty_count,
        runs=length(start_points),
        gradient=gradient_method,
        trace_method=trace_method,
        outer_optimizer=outer_optimizer
    )
    optimization_runs <- vector('list', length(start_points))
    saved_runs <- checkpoint_state$completed_runs
    if (length(saved_runs)) {
        for (i in seq_len(min(length(saved_runs), length(optimization_runs)))) {
            if (!is.null(saved_runs[[i]])) optimization_runs[[i]] <- saved_runs[[i]]
        }
    }
    if (checkpoint_state$stage %in% c('optimization_complete', 'complete') &&
            !is.null(checkpoint_state$optimization)) {
        optimization_runs <- checkpoint_state$completed_runs
    } else {
        for (run_index in seq_along(start_points)) {
            if (!is.null(optimization_runs[[run_index]])) {
                reporter$emit(
                    1L,
                    'restart reused',
                    restart=run_index - 1L,
                    criterion=optimization_runs[[run_index]]$value
                )
                next
            }
            canonical_start <- start_points[[run_index]]
            active_restart <- run_index - 1L
            start <- canonical_start
            resuming_interrupted_run <- FALSE
            same_checkpoint_run <- identical(
                checkpoint_state$current_restart,
                run_index - 1L
            ) && identical(checkpoint_state$stage, 'optimization')
            if (same_checkpoint_run &&
                    length(checkpoint_state$current_log_sp) == penalty_count &&
                    all(is.finite(checkpoint_state$current_log_sp))) {
                start <- checkpoint_state$current_log_sp
                resuming_interrupted_run <- resumed &&
                    !isTRUE(all.equal(start, canonical_start, tolerance=0))
            }
            checkpoint_state$current_restart <- run_index - 1L
            checkpoint_state$current_log_sp <- start
            checkpoint_state$stage <- 'optimization'
            saved_optimizer_state <- checkpoint_state$optimizer_state
            use_optimizer_state <- outer_optimizer %in% c(
                'bfgs_trust', 'newton'
            ) && same_checkpoint_run && is.list(saved_optimizer_state) &&
                length(saved_optimizer_state$parameters) == penalty_count &&
                isTRUE(all.equal(
                    as.numeric(saved_optimizer_state$parameters),
                    as.numeric(start),
                    tolerance=0
                ))
            if (!use_optimizer_state) checkpoint_state$optimizer_state <- NULL
            if (!is.null(checkpoint)) .checkpoint_write(checkpoint_state, checkpoint)
            reporter$emit(1L, 'restart started', restart=run_index - 1L)
            arguments <- optimization_arguments
            arguments$par <- start
            if (outer_optimizer %in% c('bfgs_trust', 'newton')) {
                arguments$optimizer_state <- if (use_optimizer_state) {
                    saved_optimizer_state
                } else {
                    NULL
                }
            }
            candidate_run <- run_optimizer(arguments)
            # stats::optim() does not expose the L-BFGS-B curvature history.
            # A warm restart can consequently stop at a worse stationary
            # point. Re-running an interrupted L-BFGS-B start from its
            # canonical point preserves the deterministic uninterrupted
            # result. The safeguarded trust optimizer is explicitly designed
            # to resume from its saved parameters, so validating it this way
            # would discard the computational benefit of checkpointing.
            if (resuming_interrupted_run &&
                    identical(outer_optimizer, 'lbfgsb')) {
                reporter$emit(
                    1L,
                    'restart validation started',
                    restart=run_index - 1L,
                    warm_criterion=format(candidate_run$value, digits=10)
                )
                arguments$par <- canonical_start
                canonical_run <- run_optimizer(arguments)
                if (canonical_run$value < candidate_run$value) {
                    candidate_run <- canonical_run
                }
            }
            optimization_runs[[run_index]] <- candidate_run
            checkpoint_state$completed_runs <- optimization_runs
            checkpoint_state$current_log_sp <- optimization_runs[[run_index]]$par
            checkpoint_state$current_criterion <- optimization_runs[[run_index]]$value
            if (!is.null(checkpoint)) .checkpoint_write(checkpoint_state, checkpoint)
            reporter$emit(
                1L,
                'restart complete',
                restart=run_index - 1L,
                criterion=format(optimization_runs[[run_index]]$value, digits=10),
                convergence=optimization_runs[[run_index]]$convergence
            )
            report_smoothing_parameters(
                'restart smoothing parameters',
                optimization_runs[[run_index]]$par,
                optimization_runs[[run_index]]$value
            )
        }
    }
    run_values <- vapply(
        optimization_runs,
        function(run) run$value,
        numeric(1)
    )
    best_run <- which.min(run_values)
    optimization <- optimization_runs[[best_run]]
    checkpoint_state$stage <- 'optimization_complete'
    checkpoint_state$completed_runs <- optimization_runs
    checkpoint_state$optimization <- optimization
    checkpoint_state$best_log_sp <- optimization$par
    checkpoint_state$best_criterion <- optimization$value
    checkpoint_state$current_log_sp <- optimization$par
    checkpoint_state$current_criterion <- optimization$value
    checkpoint_state$evaluation_count <- evaluation_count
    if (!is.null(checkpoint)) .checkpoint_write(checkpoint_state, checkpoint)
    solution <- evaluate(optimization$par, retain=TRUE)
    if (!is.null(solution) && isTRUE(solution$stabilization > 0)) {
        warning(
            'The selected smoothing parameters leave the penalized system ',
            'numerically singular; the fit used a relative diagonal ridge of ',
            format(solution$stabilization, digits=3), '. Terms whose column ',
            'spaces nearly overlap are likely confounded at this solution.',
            call.=FALSE
        )
    }
    if (is.null(solution) || !is.numeric(solution$sp)) {
        stop(
            'Sparse ', criterion_method,
            ' failed to retain a numeric solution; fields: ',
            paste(names(solution), collapse=', ')
        )
    }
    newton_refinement <- NULL
    if (final_newton && newton_max_steps > 0L) {
        # GCV curvature differences the exact gradient, so it needs no
        # analytic Hessian memory.
        newton_feasible <- gcv ||
            identical(hessian_selection$method, 'analytic') ||
            identical(hessian_requested, 'analytic')
        if (!newton_feasible) {
            newton_refinement <- list(
                log_sp=optimization$par,
                value=solution$criterion,
                improved=FALSE,
                status='skipped_memory',
                steps=NULL
            )
            if (final_newton_explicit) {
                warning(
                    'sparse_control$final_newton was skipped because the ',
                    'analytic outer Hessian exceeds the automatic memory ',
                    'budget; set hessian = "analytic" to run it anyway',
                    call.=FALSE
                )
            }
        } else {
            reporter$phase(
                'Newton refinement',
                parameters=penalty_count,
                max_steps=newton_max_steps
            )
            newton_limit <- .sparse_analytic_hessian_element_limit(
                hessian_requested,
                hessian_selection
            )
            newton_refinement <- .sparse_newton_refinement(
                objective=function(log_sp) evaluate(log_sp),
                curvature=if (gcv) function(log_sp) {
                    list(
                        gradient=exact_gradient(log_sp),
                        hessian=gcv_hessian(log_sp)
                    )
                } else function(log_sp) {
                    retained <- evaluate(log_sp, retain=TRUE)
                    if (is.null(retained)) return(NULL)
                    analytic <- .sparse_analytic_profiled_hessian(
                        retained$factor,
                        blocks,
                        retained$sp,
                        penalty_components,
                        penalty_supports,
                        retained$coefficients,
                        retained$penalized_rss,
                        retained$reml_df,
                        chunk_size=trace_chunk_size,
                        element_limit=newton_limit
                    )
                    list(
                        gradient=retained$reml_df * analytic$rss_scores /
                            retained$penalized_rss + analytic$system_scores -
                            analytic$penalty_scores,
                        hessian=analytic$hessian
                    )
                },
                log_sp=optimization$par,
                value=solution$criterion,
                lower=lower_bound,
                upper=upper_bound,
                # The boundary curvature tolerance is on the REML scale, so
                # GCV holds no smoothing parameter fixed.
                boundary=function(hessian, log_sp) {
                    if (gcv) return(integer())
                    .sparse_outer_hessian_boundary(
                        hessian / 2,
                        log_sp,
                        curvature_tolerance=boundary_curvature_tolerance,
                        log_sp_threshold=boundary_hessian_log_sp
                    )
                },
                max_steps=newton_max_steps,
                # A change d in -2 REML is a relative change of about d / n in
                # the scale estimate, and GCV is proportional to that scale.
                tolerance=if (gcv) {
                    newton_tolerance * abs(solution$criterion) /
                        observation_count
                } else newton_tolerance,
                reporter=reporter,
                # GCV is a variance-scale criterion, often far below 1.
                criterion_scale=if (gcv) function(value) abs(value) else
                    function(value) max(1, abs(value))
            )
            reporter$emit(
                1L,
                'Newton refinement finished',
                status=newton_refinement$status,
                improved=newton_refinement$improved,
                criterion=format(newton_refinement$value, digits=12)
            )
            if (newton_refinement$improved) {
                optimization$par <- newton_refinement$log_sp
                optimization$value <- newton_refinement$value
                checkpoint_state$best_log_sp <- optimization$par
                checkpoint_state$best_criterion <- optimization$value
                solution <- evaluate(optimization$par, retain=TRUE)
                if (is.null(solution)) {
                    stop('Could not retain the Newton-refined solution')
                }
            }
        }
    }
    scale <- if (gcv) {
        solution$residual_rss /
            (observation_count - solution$effective_df)
    } else {
        solution$penalized_rss / solution$reml_df
    }

    evaluate_unprofiled <- function(parameters) {
        log_sp <- parameters[seq_len(penalty_count)]
        log_scale <- parameters[[penalty_count + 1L]]
        retained <- evaluate(log_sp, retain=TRUE)
        if (is.null(retained)) return(.Machine$double.xmax / 100)
        retained$penalized_rss / exp(log_scale) +
            retained$reml_df * log_scale +
            retained$log_det_system - retained$penalty_logdet
    }
    reporter$phase(
        'outer Hessian',
        parameters=penalty_count + if (gcv) 0L else 1L,
        requested=hessian_requested,
        method=hessian_method
    )
    reporter$emit(
        1L,
        'Hessian method selected',
        requested=hessian_requested,
        method=hessian_method,
        reason=hessian_selection$reason,
        memory_source=hessian_selection$memory_source,
        available_mib=format(
            hessian_selection$memory_available_bytes / 1024^2,
            digits=7
        ),
        budget_mib=format(
            hessian_selection$memory_budget_bytes / 1024^2,
            digits=7
        ),
        analytic_peak_mib=format(
            hessian_selection$estimated_peak_bytes / 1024^2,
            digits=7
        )
    )
    checkpoint_hessian_step <- if (hessian_method %in% c(
            'gradient', 'profiled'
        )) {
        hessian_step
    } else {
        NA_real_
    }
    analytic <- NULL
    reuse_hessian <- !(hessian_method %in% c('defer', 'none')) &&
        identical(checkpoint_state$stage, 'complete') &&
        is.matrix(checkpoint_state$outer_hessian) &&
        identical(checkpoint_state$hessian_method, hessian_method) &&
        identical(checkpoint_state$hessian_step, checkpoint_hessian_step)
    if (reuse_hessian) {
        outer_hessian <- checkpoint_state$outer_hessian
        hessian_evaluations <- checkpoint_state$hessian_evaluations
        hessian_rhs <- checkpoint_state$hessian_rhs
        hessian_retained_elements <-
            checkpoint_state$hessian_retained_elements
        reporter$emit(1L, 'completed Hessian reused')
    } else if (hessian_method %in% c(
            'gradient', 'analytic', 'profiled'
        )) {
        # If U(rho, eta) is the unprofiled -2 REML criterion and eta is log
        # scale, profiling gives
        #   G''(rho) = U[rho,rho] - a a' / df,
        # where a_j = b' (lambda_j S_j) b / scale,
        # U[rho,eta] = -a, and U[eta,eta] = df. Reconstructing U'' from a
        # finite-difference Hessian of G avoids differencing the extra scale
        # dimension and therefore almost halves the required factorizations.
        profiled <- if (identical(hessian_method, 'gradient')) {
            if (gcv) {
                evaluations_before <- gcv_hessian_evaluations
                list(
                    hessian=gcv_hessian(optimization$par),
                    evaluations=gcv_hessian_evaluations - evaluations_before
                )
            } else {
                .central_difference_jacobian(
                    exact_gradient,
                    optimization$par,
                    step=hessian_step
                )
            }
        } else if (identical(hessian_method, 'analytic')) {
            analytic <- .sparse_analytic_profiled_hessian(
                solution$factor,
                blocks,
                solution$sp,
                penalty_components,
                penalty_supports,
                solution$coefficients,
                solution$penalized_rss,
                solution$reml_df,
                chunk_size=trace_chunk_size,
                element_limit=.sparse_analytic_hessian_element_limit(
                    hessian_requested,
                    hessian_selection
                )
            )
            list(hessian=analytic$hessian, evaluations=0L)
        } else {
            .central_difference_hessian(
                function(log_sp) evaluate(
                    log_sp,
                    retain=FALSE,
                    record=FALSE
                ),
                optimization$par,
                step=hessian_step
            )
        }
        hessian_evaluations <- profiled$evaluations
        hessian_rhs <- if (is.null(analytic)) NA_integer_ else analytic$rhs
        hessian_retained_elements <- if (is.null(analytic)) {
            NA_real_
        } else {
            analytic$retained_elements
        }
        if (gcv) {
            outer_hessian <- profiled$hessian
        } else {
            coefficients_at_solution <- solution$coefficients
            rss_scores <- if (!is.null(analytic)) {
                analytic$rss_scores
            } else {
                vapply(seq_len(penalty_count), function(i) {
                    derivative <- solution$sp[[i]] * penalty_components[[i]]
                    as.numeric(Matrix::crossprod(
                        coefficients_at_solution,
                        derivative %*% coefficients_at_solution
                    ))
                }, numeric(1))
            }
            scale_scores <- rss_scores / scale
            unprofiled_rho <- profiled$hessian +
                tcrossprod(scale_scores) / solution$reml_df
            unprofiled_hessian <- rbind(
                cbind(unprofiled_rho, -scale_scores),
                c(-scale_scores, solution$reml_df)
            )
            outer_hessian <- unprofiled_hessian / 2
        }
    } else if (identical(hessian_method, 'optimhess')) {
        hessian_evaluations <- NA_integer_
        hessian_rhs <- NA_integer_
        hessian_retained_elements <- NA_real_
        outer_hessian <- stats::optimHess(
            c(log(solution$sp), log(scale)),
            evaluate_unprofiled,
            control=list(ndeps=rep.int(
                hessian_step,
                penalty_count + 1L
            ))
        ) / 2
    } else {
        hessian_evaluations <- 0L
        hessian_rhs <- 0L
        hessian_retained_elements <- 0
        outer_hessian <- NULL
    }
    effective_df_at_solution <- if (gcv) {
        solution$effective_df
    } else if (!is.null(analytic)) {
        dimension - sum(analytic$system_scores)
    } else {
        NA_real_
    }
    hessian_values <- function(matrix) {
        if (is.null(matrix) || !nrow(matrix)) return(numeric())
        tryCatch(
            eigen(matrix, symmetric=TRUE, only.values=TRUE)$values,
            error=function(e) rep.int(NA_real_, nrow(matrix))
        )
    }
    full_hessian_eigenvalues <- hessian_values(outer_hessian)
    # Boundary smoothing parameters are reported separately, so positive
    # definiteness refers to the interior block of the outer Hessian.
    hessian_boundary_index <- if (gcv || is.null(outer_hessian)) {
        integer()
    } else {
        .sparse_outer_hessian_boundary(
            outer_hessian,
            log(solution$sp),
            curvature_tolerance=boundary_curvature_tolerance,
            log_sp_threshold=boundary_hessian_log_sp
        )
    }
    boundary_coefficients <- unique(unlist(
        penalty_supports[hessian_boundary_index],
        use.names=FALSE
    ))
    hessian_eigenvalues <- if (length(hessian_boundary_index)) {
        interior <- setdiff(seq_len(nrow(outer_hessian)), hessian_boundary_index)
        hessian_values(outer_hessian[interior, interior, drop=FALSE])
    } else {
        full_hessian_eigenvalues
    }
    hessian_positive_definite <- if (!length(hessian_eigenvalues)) {
        NA
    } else {
        all(is.finite(hessian_eigenvalues)) &&
            min(hessian_eigenvalues) > sqrt(.Machine$double.eps)
    }
    # With an analytic Hessian the exact gradient comes from the same pieces,
    # so record how much a Newton step would still lower the criterion.
    predicted_decrease <- NA_real_
    newton_step_max <- NA_real_
    predicted_decrease_floor <- if (gcv) NA_real_ else {
        .outer_objective_floor(solution$criterion)
    }
    exact_gradient_maximum <- NA_real_
    if (!is.null(analytic) && !gcv) {
        analytic_gradient <- solution$reml_df * analytic$rss_scores /
            solution$penalized_rss + analytic$system_scores -
            analytic$penalty_scores
        free <- setdiff(seq_len(penalty_count), hessian_boundary_index)
        if (length(free)) {
            newton <- .sparse_newton_summary(
                analytic$hessian[free, free, drop=FALSE],
                analytic_gradient[free],
                solution$criterion
            )
            predicted_decrease <- newton$predicted_decrease
            newton_step_max <- newton$newton_step_max
            exact_gradient_maximum <- max(abs(analytic_gradient[free]))
        }
    }
    hessian_negative_directions <- if (identical(
            hessian_positive_definite,
            FALSE
        )) {
        .sparse_negative_curvature_directions(
            outer_hessian,
            setdiff(seq_len(nrow(outer_hessian)), hessian_boundary_index),
            c(sp_names, 'log_scale'),
            log(solution$sp),
            gradient=if (!is.null(analytic) && !gcv) analytic_gradient
        )
    } else NULL
    if (!gcv && direction_endpoints) {
        hessian_negative_directions <- .sparse_direction_endpoint_bounds(
            hessian_negative_directions, log(solution$sp), sp_names,
            lower_bound, upper_bound,
            function(log_sp) evaluate(log_sp, record=FALSE),
            solution$criterion, reporter=reporter
        )
    }
    boundary_tolerance <- 1e-6
    lower_boundary <- which(
        optimization$par - lower_bound <= boundary_tolerance
    )
    upper_boundary <- which(
        upper_bound - optimization$par <= boundary_tolerance
    )
    boundary <- c(
        stats::setNames(rep.int('lower', length(lower_boundary)),
            sp_names[lower_boundary]),
        stats::setNames(rep.int('upper', length(upper_boundary)),
            sp_names[upper_boundary])
    )
    final_exact_gradient <- if (gradient_method %in% c('exact', 'hybrid')) {
        exact_gradient(optimization$par)
    } else NULL
    if (!is.null(final_exact_gradient)) {
        optimization$gradient <- final_exact_gradient
    }
    gradient_norm <- if (is.null(final_exact_gradient)) {
        NA_real_
    } else max(abs(final_exact_gradient))
    hessian_boundary <- data.frame(
        smoothing_parameter=character(),
        log_sp=numeric(),
        side=character(),
        curvature=numeric(),
        bound_log_sp=numeric(),
        criterion_increase=numeric(),
        status=character(),
        evaluations=integer(),
        stringsAsFactors=FALSE
    )
    boundary_sensitivity_fit <- NULL
    if (length(hessian_boundary_index)) {
        fitted_log_sp <- log(solution$sp)
        profile_increase <- stats::qchisq(2 * boundary_profile_level - 1, 1)
        reporter$phase(
            'boundary profile',
            parameters=length(hessian_boundary_index),
            profile=boundary_profile
        )
        rows <- lapply(hessian_boundary_index, function(index) {
            side <- if (fitted_log_sp[[index]] > 0) 'upper' else 'lower'
            curvature <- max(abs(outer_hessian[index, ]))
            profile <- if (boundary_profile && identical(side, 'upper')) {
                .sparse_boundary_profile(
                    function(log_sp) evaluate(
                        log_sp,
                        retain=FALSE,
                        record=FALSE
                    ),
                    fitted_log_sp,
                    index,
                    base_value=solution$criterion,
                    increase=profile_increase
                )
            } else {
                list(
                    bound_log_sp=NA_real_,
                    criterion_increase=NA_real_,
                    status=if (identical(side, 'upper')) {
                        'not_profiled'
                    } else 'lower',
                    evaluations=0L
                )
            }
            reporter$emit(
                1L,
                'boundary smoothing parameter',
                name=sp_names[[index]],
                log_sp=format(fitted_log_sp[[index]], digits=6),
                curvature=format(curvature, digits=4),
                bound_log_sp=format(profile$bound_log_sp, digits=6),
                status=profile$status
            )
            data.frame(
                smoothing_parameter=sp_names[[index]],
                log_sp=fitted_log_sp[[index]],
                side=side,
                curvature=curvature,
                bound_log_sp=profile$bound_log_sp,
                criterion_increase=profile$criterion_increase,
                status=profile$status,
                evaluations=as.integer(profile$evaluations),
                stringsAsFactors=FALSE
            )
        })
        hessian_boundary <- do.call(rbind, rows)
        bounded <- hessian_boundary$status == 'bounded'
        if (boundary_sensitivity && any(bounded)) {
            bounded_log_sp <- fitted_log_sp
            bounded_log_sp[hessian_boundary_index[bounded]] <-
                hessian_boundary$bound_log_sp[bounded]
            retained <- evaluate(bounded_log_sp, retain=TRUE)
            if (is.null(retained)) {
                stop('Could not factor the boundary sensitivity system')
            }
            boundary_sensitivity_fit <- list(
                log_sp=bounded_log_sp,
                sp=retained$sp,
                coefficients=retained$coefficients,
                scale=retained$penalized_rss / retained$reml_df,
                criterion=retained$criterion,
                factor=retained$factor
            )
        }
    }
    convergence <- list(
        converged=identical(optimization$convergence, 0L),
        code=optimization$convergence,
        message=optimization$message,
        evaluations=optimization$counts,
        total_objective_evaluations=evaluation_count,
        gradient_norm=gradient_norm,
        boundary=boundary,
        hessian_positive_definite=hessian_positive_definite,
        hessian_min_eigenvalue=if (length(hessian_eigenvalues)) {
            min(hessian_eigenvalues)
        } else {
            NA_real_
        },
        hessian_full_min_eigenvalue=if (length(full_hessian_eigenvalues)) {
            min(full_hessian_eigenvalues)
        } else {
            NA_real_
        },
        hessian_boundary=hessian_boundary,
        hessian_negative_directions=hessian_negative_directions,
        predicted_decrease=predicted_decrease,
        predicted_decrease_floor=predicted_decrease_floor,
        newton_step_max=newton_step_max,
        exact_gradient_maximum=exact_gradient_maximum,
        boundary_profile_level=boundary_profile_level,
        newton_refinement=if (is.null(newton_refinement)) NULL else list(
            status=newton_refinement$status,
            improved=newton_refinement$improved,
            steps=newton_refinement$steps
        ),
        hessian_requested=hessian_requested,
        hessian_method=hessian_method,
        hessian_selection=hessian_selection,
        hessian_evaluations=hessian_evaluations,
        hessian_rhs=hessian_rhs,
        restart_count=restart_count,
        restart_objectives=run_values,
        best_restart=best_run - 1L,
        resumed=resumed,
        checkpoint=checkpoint,
        global_optimum_certified=FALSE
    )
    if (!convergence$converged && identical(boundary_action, 'error')) {
        stop(
            'Sparse ', criterion_method,
            ' optimizer did not converge (code ',
            convergence$code, '): ', convergence$message,
            call.=FALSE
        )
    }
    if (!convergence$converged && identical(boundary_action, 'report')) {
        warning(
            'Sparse ', criterion_method,
            ' optimizer did not converge (code ',
            convergence$code, '): ', convergence$message,
            call.=FALSE
        )
    }
    if (identical(hessian_positive_definite, FALSE) &&
            !identical(boundary_action, 'reduce')) {
        warning(
            .sparse_indefinite_message(
                hessian_negative_directions,
                criterion_method,
                gcv=gcv,
                advice=.sparse_newton_advice(
                    newton_refinement,
                    available=newton_max_steps > 0L
                )
            ),
            call.=FALSE
        )
    }
    coefficients <- solution$coefficients
    names(coefficients) <- coefficient_names
    fitted_values <- setup$offset
    for (i in seq_along(matrices)) {
        indices <- matrix_offsets[[i]] + seq_len(matrix_dimensions[[i]])
        fitted_values <- fitted_values + drop(
            .sparse_component_fitted(matrices[[i]], coefficients[indices])
        )
    }
    fitted_values <- as.numeric(fitted_values)
    raw_residuals <- setup$y - fitted_values
    raw_residuals <- as.numeric(raw_residuals)
    sp <- stats::setNames(solution$sp, sp_names)
    identifiability <- design$identifiability
    identifiability$global <- list(
        dimension=dimension,
        rank=dimension,
        condition_indicator=.cdr_factor_condition_indicator(
            solution$factor,
            system=solution$system,
            exclude=boundary_coefficients
        ),
        parametric=alias_resolution$info,
        resolution=rank_resolution$resolution
    )
    deferred_hessian <- NULL
    if (identical(hessian_method, 'defer')) {
        deferred_hessian <- new.env(parent=emptyenv())
        deferred_hessian$hessian <- NULL
        deferred_hessian$evaluations <- 0L
        deferred_hessian$state <- list(
            system_template=system_template,
            base_system_values=base_system_values,
            penalty_mappings=penalty_mappings,
            schur_layout=schur_layout,
            supernodal=supernodal,
            Xty=Xty,
            weighted_response_sum_squares=as.numeric(
                Matrix::crossprod(weighted_y)
            ),
            blocks=blocks,
            observation_count=observation_count,
            dimension=dimension,
            penalty_components=penalty_components,
            penalty_supports=penalty_supports,
            trace_chunk_size=trace_chunk_size,
            log_sp=optimization$par,
            scale=scale,
            reml_df=solution$reml_df,
            coefficients=solution$coefficients,
            step=hessian_step
        )
    }

    reporter$phase('finalization')
    solver_label <- if (gcv) {
        if (identical(outer_optimizer, 'newton')) {
            'sparse Gaussian GCV solver (safeguarded Newton)'
        } else {
            'sparse Gaussian GCV solver'
        }
    } else if (identical(outer_optimizer, 'bfgs_trust')) {
        paste(
            'sparse Gaussian REML solver',
            '(safeguarded trust-region BFGS)'
        )
    } else {
        'sparse Gaussian REML solver'
    }
    out <- list(
        coefficients=coefficients,
        fitted.values=fitted_values,
        residuals=raw_residuals,
        linear.predictors=fitted_values,
        family=family,
        sp=sp,
        scale=scale,
        sig2=scale,
        scale.estimated=TRUE,
        reml.scale=if (gcv) NULL else scale,
        method=criterion_method,
        smooth=smooths,
        paraPen=setup$paraPen,
        full.sp=setup$full.sp,
        outer.info=list(
            hess=outer_hessian,
            conv=convergence$converged,
            message=convergence$message
        ),
        converged=convergence$converged,
        df.residual=if (gcv) {
            observation_count - solution$effective_df
        } else NA_real_,
        deviance=if (gcv) solution$residual_rss else NULL,
        y=setup$y,
        prior.weights=weights,
        offset=setup$offset,
        reml=if (gcv) NULL else solution$criterion,
        gcv.ubre=if (gcv) stats::setNames(
            solution$criterion,
            'GCV.Cp'
        ) else NULL,
        optimizer=optimization,
        sparse=list(
            control=list(
                method=criterion_method,
                gamma=gamma,
                gradient_requested=gradient_requested,
                gradient=gradient_method,
                gradient_probes=gradient_probes,
                cores=cores,
                serial_blas_threads=cores,
                gradient_workers=gradient_workers,
                gradient_blas_threads=gradient_plan$blas_threads,
                gradient_core_source=gradient_plan$worker_source,
                gradient_workers_requested=gradient_plan$requested_workers,
                gradient_memory_limited=gradient_plan$memory_limited,
                gradient_worker_bytes=gradient_plan$per_worker_bytes,
                gradient_memory_source=gradient_plan$memory_source,
                gradient_memory_available_bytes=
                    gradient_plan$memory_available_bytes,
                gradient_memory_budget_bytes=
                    gradient_plan$memory_budget_bytes,
                finite_difference_step=finite_difference_step,
                hessian_requested=hessian_requested,
                hessian=hessian_method,
                hessian_step=hessian_step,
                outer_optimizer_requested=outer_optimizer_requested,
                outer_optimizer=outer_optimizer,
                optimizer_maxit=optimizer_maxit,
                optimizer_adaptive_maxit=optimizer_adaptive_maxit,
                optimizer_gradient_tolerance=optimizer_gradient_tolerance,
                optimizer_trust_radius=optimizer_trust_radius,
                boundary_action=boundary_action,
                boundary_log_sp=boundary_log_sp,
                boundary_edf_tolerance=boundary_edf_tolerance,
                boundary_curvature_tolerance=boundary_curvature_tolerance,
                boundary_hessian_log_sp=boundary_hessian_log_sp,
                boundary_profile=boundary_profile,
                boundary_profile_level=boundary_profile_level,
                boundary_sensitivity=boundary_sensitivity,
                final_newton=final_newton,
                newton_max_steps=newton_max_steps,
                newton_tolerance=newton_tolerance,
                supernodal=supernodal,
                trace_method_requested=trace_method_requested,
                trace_method=trace_method,
                trace_chunk_size=trace_chunk_size,
                schur=schur_method,
                crossprod_chunk_size=crossprod_chunk_size,
                restarts=restart_count
            ),
            factor=solution$factor,
            boundary_sensitivity=boundary_sensitivity_fit,
            dimension=dimension,
            nnzero=design_nonzeros,
            system_nnzero=Matrix::nnzero(solution$system),
            numeric_updates=numeric_update_count,
            parallel_gradient_factorizations=parallel_gradient_factorizations,
            full_factorizations=full_factorization_count,
            stabilized_factorizations=stabilized_factorization_count,
            final_stabilization=solution$stabilization,
            numeric_update_error=numeric_update_error,
            cached_objectives=length(ls(objective_cache, all.names=TRUE)),
            gradient_requested=gradient_requested,
            gradient=gradient_method,
            trace_method_requested=trace_method_requested,
            trace_method=trace_method,
            outer_optimizer_requested=outer_optimizer_requested,
            outer_optimizer=outer_optimizer,
            optimizer_selection=optimizer_selection,
            optimizer_progress=checkpoint_state$optimizer_progress,
            optimizer_history=checkpoint_state$optimizer_history,
            hessian_requested=hessian_requested,
            hessian=hessian_method,
            hessian_selection=hessian_selection,
            hessian_evaluations=hessian_evaluations,
            newton_hessian_gradient_evaluations=
                gcv_hessian_evaluations,
            hessian_rhs=hessian_rhs,
            hessian_retained_elements=hessian_retained_elements,
            effective_df=effective_df_at_solution,
            deferred_hessian=deferred_hessian,
            exact_trace_rhs=exact_trace_rhs,
            gradient_probes=if (gradient_method %in% c(
                'stochastic', 'hybrid'
            )) gradient_probes else 0L,
            factor_class=class(solution$factor)[[1L]],
            supernodal=supernodal,
            factor_nonzeros=.cdr_factor_nonzeros(solution$factor),
            condition_indicator=.cdr_factor_condition_indicator(
                solution$factor,
                system=solution$system,
                exclude=boundary_coefficients
            ),
            condition_indicator_full=.cdr_factor_condition_indicator(
                solution$factor,
                system=solution$system
            ),
            crossprod_chunks=length(crossprod_starts),
            crossprod_chunk_size=crossprod_chunk_size,
            streamed_grouped_terms=streamed_grouped_terms,
            convergence=convergence,
            penalty_components=penalty_components,
            penalty_trace=if (gcv) solution$penalty_trace else
                if (is.null(analytic)) NULL else analytic$system_scores,
            observation_count=observation_count,
            schur_group=if (!inherits(
                solution$factor,
                'cdrgam_schur_factor'
            )) NULL else schur_layout$group,
            schur_core_dimension=if (!inherits(
                solution$factor,
                'cdrgam_schur_factor'
            )) {
                NA_integer_
            } else {
                length(schur_layout$core)
            }
        ),
        cdrgam=list(
            schema_version=1L,
            engine='sparse',
            backend='sparse',
            formula=list(
                user=design$formula,
                normalized=design$normalized_formula,
                effective=design$effective_formula,
                mgcv=.sparse_expanded_formula(design)
            ),
            preparation=list(
                configuration=design$configuration,
                plan=design$plan,
                stream=design$stream,
                specification=design$specification,
                simplifications=design$simplifications,
                scaling=design$scaling,
                identifiability=design$identifiability
            ),
            scaling=design$scaling,
            identifiability=identifiability,
            rank=list(
                action=rank_action,
                parametric=alias_resolution$info,
                resolution=rank_resolution$resolution,
                regularization=fixed_ridge,
                tolerance=tolerance
            ),
            term_labels=names(design$terms),
            terms=term_metadata,
            prediction=list(
                setup=.cdr_prediction_setup(setup),
                random_effects=random_prediction
            ),
            solver=solver_label
        )
    )
    class(out) <- c('cdrgam_sparse', 'cdrgam')
    boundary_plan <- .cdr_boundary_reduction_plan(
        out,
        design,
        log_sp_threshold=boundary_log_sp,
        score_tolerance=optimizer_gradient_tolerance,
        edf_tolerance=boundary_edf_tolerance
    )
    out$cdrgam$boundary_reductions <- boundary_plan$table
    out$sparse$convergence$boundary_reductions <- boundary_plan$table
    out$sparse$boundary_action <- boundary_action
    out$sparse$boundary_log_sp <- boundary_log_sp
    out$sparse$boundary_edf_tolerance <- boundary_edf_tolerance
    checkpoint_state$stage <- 'complete'
    checkpoint_state$optimization <- optimization
    checkpoint_state$best_log_sp <- optimization$par
    checkpoint_state$best_criterion <- solution$criterion
    checkpoint_state$evaluation_count <- evaluation_count
    checkpoint_state$outer_hessian <- outer_hessian
    checkpoint_state$hessian_requested <- hessian_requested
    checkpoint_state$hessian_method <- hessian_method
    checkpoint_state$hessian_selection <- hessian_selection
    checkpoint_state$hessian_step <- checkpoint_hessian_step
    checkpoint_state$hessian_evaluations <- hessian_evaluations
    checkpoint_state$hessian_rhs <- hessian_rhs
    checkpoint_state$hessian_retained_elements <- hessian_retained_elements
    checkpoint_state$converged <- convergence$converged
    if (!is.null(checkpoint)) .checkpoint_write(checkpoint_state, checkpoint)
    report_smoothing_parameters(
        'final smoothing parameters',
        log(solution$sp),
        solution$criterion
    )
    reporter$emit(
        1L,
        'fit complete',
        criterion=format(solution$criterion, digits=10),
        evaluations=evaluation_count,
        converged=convergence$converged
    )
    out
}

.fit_sparse_generalized <- function(
        design, family, method, checkpoint=NULL, trace=FALSE,
        sparse_control=list(), rank_action='error', rank_tol=NULL,
        rank_penalty=NULL, gamma=1, ...
) {
    family <- .as_family(family)
    canonical <- (identical(family$family, 'binomial') &&
            identical(family$link, 'logit')) ||
        (identical(family$family, 'poisson') &&
            identical(family$link, 'log'))
    estimated_gamma <- identical(family$family, 'Gamma') &&
        identical(family$link, 'log')
    if (!canonical && !estimated_gamma) {
        stop(
            'The generalized sparse backend currently supports ',
            'binomial(logit), poisson(log), and Gamma(log)'
        )
    }
    if (!is.null(method) &&
            !(method %in% c('REML', 'fREML', 'GCV.Cp'))) {
        stop(
            'The generalized sparse backend supports REML and GCV.Cp'
        )
    }
    criterion_method <- if (identical(method, 'GCV.Cp')) 'GCV.Cp' else 'REML'
    prediction_error <- identical(criterion_method, 'GCV.Cp')
    if (length(gamma) != 1L || !is.numeric(gamma) ||
            !is.finite(gamma) || gamma <= 0) {
        stop('gamma must be one positive finite number')
    }
    if (!is.null(checkpoint)) {
        stop('Generalized sparse-backend checkpoints are not yet supported')
    }
    if (!identical(rank_action, 'error') || !is.null(rank_tol) ||
            !is.null(rank_penalty)) {
        stop('Generalized sparse rank controls are not yet supported')
    }
    allowed_control <- c(
        'crossprod_chunk_size', 'supernodal', 'optimizer_maxit',
        'optimizer_gradient_tolerance', 'optimizer_trust_radius', 'cores',
        'score_workers', 'score_batch_size', 'finite_difference_step',
        'gradient', 'hessian', 'hessian_step', 'boundary_curvature_tolerance',
        'boundary_hessian_log_sp', 'boundary_profile', 'boundary_profile_level',
        'direction_endpoints'
    )
    unknown <- setdiff(names(sparse_control), allowed_control)
    if (length(unknown)) {
        stop(
            'Unsupported generalized sparse_control entries: ',
            paste(unknown, collapse=', ')
        )
    }
    control <- function(name, default) {
        value <- sparse_control[[name, exact=TRUE]]
        if (is.null(value)) default else value
    }
    max_iterations <- as.integer(control('optimizer_maxit', 100L))
    gradient_tolerance <- control('optimizer_gradient_tolerance', 1e-4)
    trust_radius <- control('optimizer_trust_radius', 2)
    finite_difference_step <- control('finite_difference_step', 1e-3)
    gradient_requested <- if (is.null(sparse_control$gradient)) {
        'auto'
    } else match.arg(
        sparse_control$gradient, c('auto', 'exact', 'finite')
    )
    if (!prediction_error && !identical(gradient_requested, 'auto')) {
        stop('Generalized REML always uses its exact gradient')
    }
    hessian_requested <- if (is.null(sparse_control$hessian)) {
        'gradient'
    } else match.arg(sparse_control$hessian, c('gradient', 'none'))
    hessian_step <- control('hessian_step', 1e-2)
    boundary_curvature_tolerance <- control('boundary_curvature_tolerance', 0.05)
    boundary_hessian_log_sp <- control('boundary_hessian_log_sp', 8)
    boundary_profile <- isTRUE(control('boundary_profile', TRUE))
    direction_endpoints <- isTRUE(control('direction_endpoints', TRUE))
    boundary_profile_level <- control('boundary_profile_level', 0.95)
    if (!is.numeric(hessian_step) || length(hessian_step) != 1L ||
            !is.finite(hessian_step) || hessian_step <= 0 ||
            !is.numeric(boundary_profile_level) ||
            length(boundary_profile_level) != 1L ||
            boundary_profile_level <= 0.5 || boundary_profile_level >= 1) {
        stop('Invalid generalized sparse Hessian control')
    }
    cores <- .cdrgam_available_cores(sparse_control$cores)
    if (!is.finite(max_iterations) || max_iterations < 1L ||
            !is.finite(gradient_tolerance) || gradient_tolerance <= 0 ||
            !is.finite(trust_radius) || trust_radius <= 0 ||
            !is.finite(finite_difference_step) ||
            finite_difference_step <= 0) {
        stop('Invalid generalized sparse optimizer control')
    }
    reporter <- .new_solver_reporter(trace, 'sparse')
    reporter$phase('model and sparse-pattern setup')
    assembly <- .fit_sparse_gaussian(
        design=design,
        family=family,
        method='REML',
        trace=FALSE,
        sparse_control=sparse_control[intersect(
            names(sparse_control),
            c('crossprod_chunk_size', 'supernodal')
        )],
        setup_only=TRUE,
        ...
    )
    score_tasks <- length(assembly$penalty_components)
    score_plan <- .cdrgam_score_parallel_plan(
        cores,
        max(1L, score_tasks),
        sparse_control$score_workers
    )
    if (.Platform$OS.type == 'windows' &&
            !is.null(sparse_control$score_workers) &&
            sparse_control$score_workers > 1L) {
        warning(
            'Parallel exact generalized scores require fork support; ',
            'using one score worker on Windows',
            call.=FALSE
        )
    }
    score_batch_size <- if (is.null(sparse_control$score_batch_size)) {
        NULL
    } else .cdrgam_positive_integer(
        sparse_control$score_batch_size,
        'sparse_control$score_batch_size'
    )
    prediction_gradient_selection <- if (prediction_error) {
        .cdrgam_generalized_gcv_gradient_selection(
            gradient_requested, assembly
        )
    } else NULL
    previous_blas_threads <- .cdrgam_blas_threads()
    on.exit(
        RhpcBLASctl::blas_set_num_threads(previous_blas_threads),
        add=TRUE
    )
    RhpcBLASctl::blas_set_num_threads(cores)
    reporter$phase(
        if (prediction_error) {
            'generalized prediction-error optimization'
        } else 'generalized smoothing-parameter optimization',
        smoothing_parameters=length(assembly$penalty_components),
        criterion=if (prediction_error) {
            if (estimated_gamma) 'GCV' else 'UBRE'
        } else 'REML',
        requested_gradient=if (prediction_error) {
            gradient_requested
        } else 'exact',
        gradient=if (prediction_error) {
            prediction_gradient_selection$method
        } else 'exact',
        cores=cores,
        inner_blas_threads=cores,
        score_workers=score_plan$workers,
        score_blas_threads=score_plan$blas_threads,
        score_batching=if (prediction_error) {
            'parallel central differences'
        } else 'memory-bounded shared traces',
        inner_solver='streamed sparse PIRLS'
    )
    optimized <- if (prediction_error) {
        .cdrgam_optimize_streamed_sparse_prediction_error(
            assembly,
            family,
            gamma=gamma,
            max_iterations=max_iterations,
            gradient_tolerance=gradient_tolerance,
            finite_difference_step=finite_difference_step,
            cores=cores,
            gradient_workers_requested=sparse_control$score_workers,
            gradient_requested=gradient_requested,
            score_batch_size=score_batch_size,
            reporter=reporter
        )
    } else {
        .cdrgam_optimize_streamed_sparse_laml(
            assembly,
            family,
            max_iterations=max_iterations,
            gradient_tolerance=gradient_tolerance,
            trust_radius=trust_radius,
            score_workers=score_plan$workers,
            score_batch_size=score_batch_size,
            score_blas_threads=score_plan$blas_threads,
            reporter=reporter
        )
    }
    retained <- optimized$retained
    resolved_score_plan <- if (prediction_error) {
        optimized$gradient_plan
    } else optimized$score_plan
    solution <- retained$solution
    coefficients <- stats::setNames(
        solution$coefficients,
        assembly$coefficient_names
    )
    sp <- stats::setNames(retained$sp, assembly$sp_names)
    penalty_trace <- if (prediction_error) {
        retained$penalty_trace
    } else vapply(seq_along(sp), function(i) {
        .sparse_logdet_score(
            solution$factor,
            sp[[i]] * assembly$penalty_components[[i]],
            chunk_size=256L
        )
    }, numeric(1))
    effective_df <- if (prediction_error) {
        retained$effective_df
    } else assembly$dimension - sum(penalty_trace)
    reported_scale <- if (prediction_error) {
        retained$scale
    } else if (estimated_gamma) {
        .cdrgam_gamma_reported_scale(
            assembly$setup$y,
            solution$fitted_values,
            solution$prior_weights,
            effective_df
        )
    } else retained$scale
    convergence_gradient <- if (!is.null(
            optimized$optimization$projected_gradient
        )) optimized$optimization$projected_gradient else {
        optimized$optimization$gradient
    }
    # Generalized REML has an exact score but no analytic outer Hessian, so
    # central differences of the score give the curvature used for boundary
    # classification, optimizer checks, and unconditional inference.
    curvature <- NULL
    if (!prediction_error && identical(hessian_requested, 'gradient') &&
            is.function(optimized$gradient)) {
        reporter$phase(
            'outer Hessian',
            parameters=length(optimized$optimization$par),
            method='gradient'
        )
        outer_parameters <- optimized$optimization$par
        penalty_count <- length(assembly$penalty_components)
        differenced <- .central_difference_jacobian(
            optimized$gradient,
            outer_parameters,
            step=hessian_step
        )
        curvature <- .sparse_outer_curvature_summary(
            differenced$hessian,
            as.numeric(optimized$gradient(outer_parameters)),
            outer_parameters[seq_len(penalty_count)],
            c(
                assembly$sp_names,
                if (length(outer_parameters) > penalty_count) {
                    'log_dispersion'
                }
            ),
            objective=optimized$objective,
            base_value=optimized$objective(outer_parameters),
            extra=outer_parameters[-seq_len(penalty_count)],
            curvature_tolerance=boundary_curvature_tolerance,
            log_sp_threshold=boundary_hessian_log_sp,
            profile=boundary_profile,
            profile_level=boundary_profile_level,
            reporter=reporter,
            direction_endpoints=direction_endpoints
        )
        curvature$hessian_evaluations <- differenced$evaluations
        if (identical(curvature$hessian_positive_definite, FALSE)) {
            warning(
                .sparse_indefinite_message(
                    curvature$hessian_negative_directions,
                    criterion_method
                ),
                call.=FALSE
            )
        }
    }
    convergence <- c(list(
        converged=identical(optimized$optimization$convergence, 0L) &&
            isTRUE(solution$converged),
        code=optimized$optimization$convergence,
        message=optimized$optimization$message,
        gradient=optimized$optimization$gradient,
        projected_gradient_max=max(abs(convergence_gradient)),
        hessian_positive_definite=NA,
        boundary=numeric()
    ), if (!is.null(curvature)) {
        c(
            curvature[setdiff(names(curvature), 'hessian')],
            list(hessian_method='gradient')
        )
    })
    convergence <- convergence[!duplicated(names(convergence), fromLast=TRUE)]
    identifiability <- design$identifiability
    identifiability$global <- list(
        dimension=assembly$dimension,
        rank=assembly$dimension,
        condition_indicator=.cdr_factor_condition_indicator(
            solution$factor,
            system=solution$system
        ),
        parametric=assembly$alias_resolution$info,
        resolution='identified'
    )
    output <- list(
        coefficients=coefficients,
        fitted.values=solution$fitted_values,
        residuals=solution$residuals,
        linear.predictors=solution$linear_predictors,
        family=family,
        sp=sp,
        scale=reported_scale,
        sig2=reported_scale,
        scale.estimated=estimated_gamma,
        reml.scale=if (prediction_error) NULL else retained$scale,
        method=criterion_method,
        smooth=assembly$smooth,
        paraPen=assembly$setup$paraPen,
        full.sp=assembly$setup$full.sp,
        outer.info=list(
            hess=if (is.null(curvature)) NULL else curvature$hessian,
            conv=convergence$converged,
            message=convergence$message
        ),
        converged=convergence$converged,
        df.residual=assembly$observation_count - effective_df,
        y=assembly$setup$y,
        prior.weights=solution$prior_weights,
        working.weights=solution$working_weights,
        offset=assembly$setup$offset,
        deviance=solution$deviance,
        reml=if (prediction_error) NULL else retained$criterion,
        gcv.ubre=if (prediction_error) stats::setNames(
            retained$criterion,
            'GCV.Cp'
        ) else NULL,
        optimizer=optimized$optimization
    )
    output$sparse <- list(
        control=list(
            criterion=if (prediction_error) retained$criterion_name else 'REML',
            gamma=if (prediction_error) gamma else NA_real_,
            gradient=if (prediction_error) {
                optimized$gradient_method
            } else 'exact',
            gradient_requested=if (prediction_error) {
                gradient_requested
            } else 'exact',
            outer_optimizer=if (prediction_error || estimated_gamma) {
                'lbfgsb'
            } else 'bfgs_trust',
            cores=cores,
            serial_blas_threads=cores,
            score_workers=resolved_score_plan$workers,
            score_blas_threads=resolved_score_plan$blas_threads,
            score_workers_requested=if (prediction_error) {
                resolved_score_plan$requested_workers
            } else score_plan$workers,
            score_memory_limited=if (prediction_error) {
                resolved_score_plan$memory_limited
            } else FALSE,
            score_worker_bytes=if (prediction_error) {
                resolved_score_plan$per_worker_bytes
            } else NA_real_,
            score_memory_source=if (prediction_error) {
                resolved_score_plan$memory_source
            } else NA_character_,
            score_memory_available_bytes=if (prediction_error) {
                resolved_score_plan$memory_available_bytes
            } else NA_real_,
            score_memory_budget_bytes=if (prediction_error) {
                resolved_score_plan$memory_budget_bytes
            } else NA_real_,
            score_batch_size=score_batch_size,
            crossprod_chunk_size=assembly$crossprod_chunk_size,
            supernodal=assembly$supernodal,
            optimizer_maxit=max_iterations,
            optimizer_gradient_tolerance=gradient_tolerance,
            optimizer_trust_radius=trust_radius,
            finite_difference_step=if (prediction_error) {
                finite_difference_step
            } else NA_real_
        ),
        factor=solution$factor,
        dimension=assembly$dimension,
        nnzero=sum(vapply(
            assembly$matrices, .sparse_component_nnzero, numeric(1)
        )),
        system_nnzero=Matrix::nnzero(solution$system),
        numeric_updates=solution$numeric_updates,
        effective_df=effective_df,
        deferred_hessian=NULL,
        factor_class=class(solution$factor)[[1L]],
        supernodal=assembly$supernodal,
        factor_nonzeros=.cdr_factor_nonzeros(solution$factor),
        condition_indicator=.cdr_factor_condition_indicator(
            solution$factor,
            system=solution$system
        ),
        crossprod_chunks=solution$chunks,
        crossprod_chunk_size=assembly$crossprod_chunk_size,
        convergence=convergence,
        penalty_components=assembly$penalty_components,
        penalty_trace=penalty_trace,
        observation_count=assembly$observation_count,
        warm_starts=optimized$warm_starts,
        cold_fallbacks=optimized$cold_fallbacks,
        score_plan=resolved_score_plan,
        gradient_selection=if (prediction_error) {
            optimized$gradient_selection
        } else NULL,
        evaluations=optimized$evaluations,
        score_evaluations=if (prediction_error) {
            optimized$gradient_evaluations
        } else optimized$score_evaluations
    )
    output$cdrgam <- list(
        schema_version=1L,
        engine='sparse',
        backend='sparse',
        formula=list(
            user=design$formula,
            normalized=design$normalized_formula,
            effective=design$effective_formula,
            mgcv=.sparse_expanded_formula(design)
        ),
        preparation=list(
            configuration=design$configuration,
            plan=design$plan,
            stream=design$stream,
            specification=design$specification,
            simplifications=design$simplifications,
            scaling=design$scaling,
            identifiability=design$identifiability
        ),
        scaling=design$scaling,
        identifiability=identifiability,
        rank=list(
            action='error',
            parametric=assembly$alias_resolution$info,
            resolution='identified',
            regularization=0,
            tolerance=.rank_tolerance(NULL)
        ),
        term_labels=names(design$terms),
        terms=assembly$term_metadata,
        prediction=list(
            setup=.cdr_prediction_setup(assembly$setup),
            random_effects=assembly$random_prediction
        ),
        solver=if (prediction_error) {
            paste(
                'sparse generalized', retained$criterion_name, 'solver',
                if (identical(optimized$gradient_method, 'exact')) {
                    paste(
                        '(streamed PIRLS, selected-inverse exact gradient,',
                        'L-BFGS-B)'
                    )
                } else {
                    '(streamed PIRLS, parallel finite gradient, L-BFGS-B)'
                }
            )
        } else if (estimated_gamma) {
            paste(
                'sparse generalized LAML solver',
                '(streamed PIRLS, exact score, L-BFGS-B)'
            )
        } else {
            paste(
                'sparse generalized LAML solver',
                '(streamed PIRLS, exact score, safeguarded trust-region BFGS)'
            )
        }
    )
    class(output) <- c('cdrgam_sparse', 'cdrgam')
    reporter$emit(
        1L,
        'fit complete',
        criterion=format(retained$criterion, digits=10),
        converged=convergence$converged,
        iterations=solution$iterations,
        evaluations=optimized$evaluations,
        score_evaluations=if (prediction_error) {
            optimized$gradient_evaluations
        } else optimized$score_evaluations,
        warm_starts=optimized$warm_starts,
        cold_fallbacks=optimized$cold_fallbacks
    )
    output
}

#' @export
coef.cdrgam_sparse <- function(object, ...) object$coefficients

#' @export
fitted.cdrgam_sparse <- function(object, ...) object$fitted.values

#' @export
residuals.cdrgam_sparse <- function(object, ...) object$residuals

#' @export
deviance.cdrgam_sparse <- function(object, ...) {
    if (!is.null(object$deviance)) return(object$deviance)
    sum(object$prior.weights * object$residuals^2)
}

#' @export
nobs.cdrgam_sparse <- function(object, ...) length(object$y)

#' @export
logLik.cdrgam_sparse <- function(object, ...) {
    n <- length(object$y)
    gaussian <- identical(object$family$family, 'gaussian') &&
        identical(object$family$link, 'identity')
    value <- .cdrgam_mgcv_loglik(object, deviance.cdrgam_sparse(object))
    if (is.null(value)) value <- if (gaussian) {
        -0.5 * (
            n * log(2 * pi * object$scale) +
                deviance.cdrgam_sparse(object) / object$scale
        )
    } else if (identical(object$family$family, 'Gamma')) {
        .cdrgam_gamma_loglik(
            object$y,
            object$fitted.values,
            object$prior.weights,
            object$scale
        )
    } else {
        -0.5 * object$family$aic(
            object$y,
            rep.int(1, n),
            object$fitted.values,
            object$prior.weights,
            deviance.cdrgam_sparse(object)
        )
    }
    estimated_dispersion <- gaussian ||
        identical(object$family$family, 'Gamma')
    attr(value, 'df') <- .sparse_effective_df(object) +
        as.integer(estimated_dispersion)
    attr(value, 'nobs') <- n
    class(value) <- 'logLik'
    value
}

# Returns the smoothing parameters whose outer-Hessian row is negligible at an
# extreme log smoothing parameter. Such a parameter has driven its penalty
# to saturation (upper side) or to irrelevance (lower side), so the criterion
# is flat along it alone. Requiring the whole row to be small, including the
# couplings, keeps interior ridges among several parameters out of this class.
.sparse_outer_hessian_boundary <- function(
        hessian,
        log_sp,
        curvature_tolerance,
        log_sp_threshold
) {
    penalty_count <- length(log_sp)
    if (!is.matrix(hessian) || !penalty_count ||
            nrow(hessian) < penalty_count) {
        return(integer())
    }
    row_maximum <- apply(
        abs(hessian[seq_len(penalty_count), , drop=FALSE]),
        1L,
        max
    )
    which(
        is.finite(log_sp) & abs(log_sp) >= log_sp_threshold &
            is.finite(row_maximum) & row_maximum <= curvature_tolerance
    )
}

# Summarizes outer curvature for a fit whose criterion is on the -2 REML
# scale. `criterion_hessian` and `gradient` are its second and first
# derivatives in the log smoothing parameters, followed by any further
# outer parameters such as a log dispersion, which are never classified as
# boundary parameters; `extra` holds their values. `objective` evaluates the
# criterion at the full parameter vector and is used for profile bounds. Returns the fields recorded in the convergence list and the
# Hessian on the negative log restricted-likelihood scale.
# Summarizes the Newton step at a reported optimum over the free smoothing
# parameters. `predicted_decrease` is the quadratic-model reduction of the
# criterion, with near-zero curvatures floored; `newton_step_max` is the
# largest coordinate of that step on the log smoothing-parameter scale; and
# `predicted_decrease_floor` is the smallest reduction the criterion resolves
# numerically, the same floor the practical convergence test uses. A large
# gradient along a well-curved direction gives a negligible step and a
# predicted decrease below the floor.
.sparse_newton_summary <- function(hessian, gradient, criterion) {
    decomposition <- eigen((hessian + t(hessian)) / 2, symmetric=TRUE)
    magnitudes <- pmax(
        abs(decomposition$values),
        max(1e-8, 1e-8 * max(abs(decomposition$values)))
    )
    rotated <- drop(crossprod(decomposition$vectors, gradient))
    list(
        predicted_decrease=0.5 * sum(rotated^2 / magnitudes),
        newton_step_max=max(abs(decomposition$vectors %*% (rotated / magnitudes))),
        predicted_decrease_floor=.outer_objective_floor(criterion)
    )
}

.sparse_outer_curvature_summary <- function(
        criterion_hessian,
        gradient,
        log_sp,
        parameter_names,
        objective,
        base_value,
        extra=numeric(),
        curvature_tolerance=0.05,
        log_sp_threshold=8,
        profile=TRUE,
        profile_level=0.95,
        reporter=NULL,
        direction_endpoints=TRUE
) {
    hessian <- (criterion_hessian + t(criterion_hessian)) / 4
    penalty_count <- length(log_sp)
    parameter_count <- nrow(hessian)
    boundary_index <- .sparse_outer_hessian_boundary(
        hessian,
        log_sp,
        curvature_tolerance=curvature_tolerance,
        log_sp_threshold=log_sp_threshold
    )
    interior <- setdiff(seq_len(parameter_count), boundary_index)
    values <- function(matrix) {
        if (!length(matrix)) return(numeric())
        tryCatch(
            eigen(matrix, symmetric=TRUE, only.values=TRUE)$values,
            error=function(e) rep.int(NA_real_, nrow(matrix))
        )
    }
    full_values <- values(hessian)
    interior_values <- values(hessian[interior, interior, drop=FALSE])
    positive_definite <- if (!length(interior_values)) NA else {
        all(is.finite(interior_values)) &&
            min(interior_values) > sqrt(.Machine$double.eps)
    }
    increase <- stats::qchisq(2 * profile_level - 1, 1)
    boundary <- do.call(rbind, c(list(data.frame(
        smoothing_parameter=character(), log_sp=numeric(), side=character(),
        curvature=numeric(), bound_log_sp=numeric(),
        criterion_increase=numeric(), status=character(),
        evaluations=integer(), stringsAsFactors=FALSE
    )), lapply(boundary_index, function(index) {
        side <- if (log_sp[[index]] > 0) 'upper' else 'lower'
        bound <- if (profile && identical(side, 'upper')) {
            .sparse_boundary_profile(
                function(point) objective(c(point, extra)),
                log_sp,
                index,
                base_value=base_value,
                increase=increase
            )
        } else list(
            bound_log_sp=NA_real_, criterion_increase=NA_real_,
            status=if (identical(side, 'upper')) 'not_profiled' else 'lower',
            evaluations=0L
        )
        if (!is.null(reporter)) {
            reporter$emit(
                1L, 'boundary smoothing parameter',
                name=parameter_names[[index]],
                log_sp=format(log_sp[[index]], digits=6),
                bound_log_sp=format(bound$bound_log_sp, digits=6),
                status=bound$status
            )
        }
        data.frame(
            smoothing_parameter=parameter_names[[index]],
            log_sp=log_sp[[index]], side=side,
            curvature=max(abs(hessian[index, ])),
            bound_log_sp=bound$bound_log_sp,
            criterion_increase=bound$criterion_increase,
            status=bound$status, evaluations=as.integer(bound$evaluations),
            stringsAsFactors=FALSE
        )
    })))
    free <- setdiff(seq_len(parameter_count), boundary_index)
    newton <- list(
        predicted_decrease=NA_real_,
        newton_step_max=NA_real_,
        predicted_decrease_floor=.outer_objective_floor(base_value)
    )
    if (length(free) && length(gradient) == parameter_count) {
        newton <- .sparse_newton_summary(
            criterion_hessian[free, free, drop=FALSE],
            gradient[free],
            base_value
        )
    }
    list(
        hessian=hessian,
        hessian_positive_definite=positive_definite,
        hessian_min_eigenvalue=if (length(interior_values)) {
            min(interior_values)
        } else NA_real_,
        hessian_full_min_eigenvalue=if (length(full_values)) {
            min(full_values)
        } else NA_real_,
        hessian_boundary=boundary,
        hessian_negative_directions=if (identical(positive_definite, FALSE)) {
            directions <- .sparse_negative_curvature_directions(
                hessian, interior, parameter_names, log_sp,
                gradient=if (length(gradient) == nrow(hessian)) gradient
            )
            if (direction_endpoints) {
                directions <- .sparse_direction_endpoint_bounds(
                    directions, c(log_sp, extra), parameter_names,
                    rep.int(-25, penalty_count), rep.int(25, penalty_count),
                    objective, base_value, reporter=reporter
                )
            }
            directions
        } else NULL,
        predicted_decrease=newton$predicted_decrease,
        predicted_decrease_floor=newton$predicted_decrease_floor,
        newton_step_max=newton$newton_step_max,
        exact_gradient_maximum=if (length(free)) {
            max(abs(gradient[free]))
        } else NA_real_,
        boundary_profile_level=profile_level
    )
}

# Describes each negative-curvature direction of the interior outer Hessian.
# A direction whose eigenvector puts at least `loading` of its unit length on
# one smoothing parameter is "single": the criterion may still decrease along
# that parameter alone. Other directions are "mixed" and indicate a ridge or
# saddle among several parameters. With the outer `gradient`, each direction
# records the gradient along it and `improvement_bound`, the largest decrease
# of a quadratic model along it over `span` log units, the width of the
# log smoothing-parameter range. A small bound means the criterion is flat
# along the direction rather than still decreasing.
.sparse_negative_curvature_directions <- function(
        hessian,
        interior,
        parameter_names,
        log_sp,
        tolerance=sqrt(.Machine$double.eps),
        loading=0.9,
        gradient=NULL,
        span=50
) {
    empty <- data.frame(
        eigenvalue=numeric(),
        kind=character(),
        parameter=character(),
        loading=numeric(),
        log_sp=numeric(),
        gradient=numeric(),
        improvement_bound=numeric(),
        stringsAsFactors=FALSE
    )
    if (!is.null(gradient)) {
        gradient <- as.numeric(gradient)
        # A profiled scale parameter has no gradient entry; it is stationary.
        if (is.matrix(hessian) && length(gradient) < nrow(hessian)) {
            gradient <- c(gradient, numeric(nrow(hessian) - length(gradient)))
        }
        if (!is.matrix(hessian) || length(gradient) != nrow(hessian) ||
                any(!is.finite(gradient))) {
            gradient <- NULL
        }
    }
    if (!is.matrix(hessian) || !length(interior)) return(empty)
    block <- hessian[interior, interior, drop=FALSE]
    decomposition <- tryCatch(
        eigen((block + t(block)) / 2, symmetric=TRUE),
        error=function(e) NULL
    )
    if (is.null(decomposition)) return(empty)
    negative <- which(decomposition$values <= tolerance)
    if (!length(negative)) return(empty)
    rows <- lapply(negative, function(index) {
        vector <- decomposition$vectors[, index]
        dominant <- which.max(abs(vector))
        parameter <- interior[[dominant]]
        weight <- vector[[dominant]]^2
        eigenvalue <- decomposition$values[[index]]
        slope <- if (is.null(gradient)) NA_real_ else {
            sum(vector * gradient[interior])
        }
        data.frame(
            eigenvalue=eigenvalue,
            kind=if (weight >= loading^2) 'single' else 'mixed',
            parameter=parameter_names[[parameter]],
            loading=abs(vector[[dominant]]),
            log_sp=if (parameter <= length(log_sp)) log_sp[[parameter]] else
                NA_real_,
            gradient=slope,
            improvement_bound=abs(slope) * span +
                max(0, -eigenvalue) * span^2 / 2,
            stringsAsFactors=FALSE
        )
    })
    do.call(rbind, rows)
}

# Replaces the quadratic improvement bound of each "single" negative-curvature
# direction with a measured one. The quadratic bound extrapolates the local
# slope and curvature across the whole log smoothing-parameter range, but the
# REML criterion levels off as a smoothing parameter goes to either end of its
# range, where the term becomes fully penalized or effectively unpenalized.
# This helper evaluates `objective` with the direction's dominant parameter
# alone moved to `lower` and to `upper`, and records the larger decrease from
# `base_value`. It assumes that the criterion along that parameter has no
# interior dip deeper than both ends. Directions dominated by a parameter
# without bounds (such as a profiled log scale), mixed directions, and failed
# evaluations keep the quadratic bound. Columns `quadratic_bound`,
# `lower_value`, `upper_value`, and `bound_method` record the evidence.
.sparse_direction_endpoint_bounds <- function(
        directions, parameters, parameter_names, lower, upper, objective,
        base_value, reporter=NULL
) {
    if (!is.data.frame(directions) || !nrow(directions) ||
            !is.function(objective) || !is.finite(base_value)) {
        return(directions)
    }
    directions$quadratic_bound <- directions$improvement_bound
    directions$lower_value <- NA_real_
    directions$upper_value <- NA_real_
    directions$bound_method <- 'quadratic'
    evaluate <- function(values) {
        value <- tryCatch(as.numeric(objective(values))[1L],
            error=function(error) NA_real_)
        # Solvers return a huge criterion, not an error, for an invalid fit.
        if (length(value) == 1L && is.finite(value) &&
                abs(value) < 1e30) value else NA_real_
    }
    for (row in which(directions$kind == 'single')) {
        index <- match(directions$parameter[[row]], parameter_names)
        if (is.na(index) || index > length(lower) || index > length(upper)) {
            next
        }
        ends <- c(lower[[index]], upper[[index]])
        values <- vapply(ends, function(end) {
            if (abs(parameters[[index]] - end) <= 1e-6) return(base_value)
            moved <- parameters
            moved[[index]] <- end
            evaluate(moved)
        }, numeric(1))
        if (any(!is.finite(values))) next
        directions$lower_value[[row]] <- values[[1L]]
        directions$upper_value[[row]] <- values[[2L]]
        directions$improvement_bound[[row]] <- max(0, base_value - min(values))
        directions$bound_method[[row]] <- 'endpoints'
        if (!is.null(reporter)) reporter$emit(
            1L, event='negative direction endpoints',
            parameter=directions$parameter[[row]],
            lower_decrease=format(base_value - values[[1L]], digits=5),
            upper_decrease=format(base_value - values[[2L]], digits=5),
            quadratic_bound=format(directions$quadratic_bound[[row]], digits=5)
        )
    }
    directions
}

# Words the warning for a non-positive-definite outer Hessian according to
# the kinds of negative-curvature direction.
# Advice for a fit that stopped short, given the final Newton refinement
# record: NULL when refinement did not run, or `available = FALSE` when the
# fitting path has none. Returns NULL when no setting is expected to help.
.sparse_newton_advice <- function(refinement, available=TRUE) {
    if (!available) return(NULL)
    if (is.null(refinement)) return('refit with sparse_control$final_newton = TRUE')
    switch(
        as.character(refinement$status),
        skipped_memory=paste0(
            'refit with sparse_control$hessian = "analytic" so that the ',
            'final Newton refinement runs'
        ),
        max_steps='refit with a larger sparse_control$newton_max_steps',
        NULL
    )
}

.sparse_indefinite_message <- function(directions, criterion, gcv=FALSE,
                                       advice=NULL) {
    single <- is.data.frame(directions) && nrow(directions) &&
        all(directions$kind == 'single')
    if (single) {
        return(paste0(
            'Sparse ', criterion, ' optimizer stopped before the optimum: ',
            'the criterion still decreases along ',
            paste(unique(directions$parameter), collapse=', '),
            if (length(advice)) paste0('; ', advice)
        ))
    }
    paste0(
        'Sparse ', criterion, ' outer Hessian is not positive definite; ',
        if (gcv) {
            'the smoothing-parameter optimum may be locally unstable'
        } else {
            'variance-component intervals may be unreliable'
        }
    )
}

# Finds the smallest log smoothing parameter, and so the largest variance
# component, whose criterion stays within `increase` of the optimum while the
# other smoothing parameters stay at their estimates. `objective` returns the
# -2 REML criterion. The search doubles its step away from the boundary and
# then bisects. A distance beyond `max_distance` returns status "unbounded".
.sparse_boundary_profile <- function(
        objective,
        log_sp,
        index,
        base_value,
        increase,
        max_distance=64,
        bisections=6L
) {
    start <- log_sp[[index]]
    evaluations <- 0L
    rise_at <- function(distance) {
        evaluations <<- evaluations + 1L
        point <- log_sp
        point[[index]] <- start - distance
        value <- objective(point) - base_value
        if (is.finite(value)) value else Inf
    }
    inside <- 0
    inside_rise <- 0
    outside <- NA_real_
    distance <- 1
    while (distance <= max_distance) {
        rise <- rise_at(distance)
        if (rise > increase) {
            outside <- distance
            break
        }
        inside <- distance
        inside_rise <- rise
        distance <- 2 * distance
    }
    if (is.na(outside)) {
        return(list(
            bound_log_sp=NA_real_,
            criterion_increase=inside_rise,
            status='unbounded',
            evaluations=evaluations
        ))
    }
    for (step in seq_len(bisections)) {
        middle <- (inside + outside) / 2
        rise <- rise_at(middle)
        if (rise <= increase) {
            inside <- middle
            inside_rise <- rise
        } else {
            outside <- middle
        }
    }
    list(
        bound_log_sp=start - inside,
        criterion_increase=inside_rise,
        status='bounded',
        evaluations=evaluations
    )
}

# Returns a copy of a sparse fit whose coefficients, smoothing parameters,
# scale, and factor are those recorded with every boundary smoothing
# parameter set to its profile bound.
.sparse_boundary_bound_object <- function(object) {
    sensitivity <- object$sparse$boundary_sensitivity
    if (is.null(sensitivity)) {
        boundary <- object$sparse$convergence$hessian_boundary
        if (is.data.frame(boundary) && !any(boundary$status == 'bounded')) {
            stop(
                'boundary = "bound" needs a bounded boundary smoothing ',
                'parameter; this fit has none'
            )
        }
        stop(
            'boundary = "bound" requires a sparse Gaussian REML fit with ',
            'sparse_control$boundary_sensitivity = TRUE'
        )
    }
    coefficient_names <- names(object$coefficients)
    object$coefficients <- stats::setNames(
        sensitivity$coefficients,
        coefficient_names
    )
    object$sp <- stats::setNames(sensitivity$sp, names(object$sp))
    object$scale <- sensitivity$scale
    object$sig2 <- sensitivity$scale
    object$sparse$factor <- sensitivity$factor
    object
}

.sparse_selected_vcov <- function(object, indices, unconditional=FALSE) {
    dimension <- object$sparse$dimension
    selector <- Matrix::sparseMatrix(
        i=indices,
        j=seq_along(indices),
        x=1,
        dims=c(dimension, length(indices))
    )
    columns <- .cdr_factor_solve(object$sparse$factor, selector)
    covariance <- as.matrix(columns[indices, , drop=FALSE]) * object$scale
    covariance <- (covariance + t(covariance)) / 2
    if (isTRUE(unconditional)) {
        if (identical(object$method, 'GCV.Cp')) {
            stop(
                'GCV outer curvature diagnoses local stability but does not ',
                'define smoothing-parameter covariance'
            )
        }
        penalty_count <- length(object$sp)
        hessian <- object$outer.info$hess
        if (is.null(hessian)) {
            hessian <- .sparse_resolve_outer_hessian(object)
        }
        # Boundary smoothing parameters have no local curvature, so they carry
        # no first-order uncertainty; invert the interior block only.
        boundary <- object$sparse$convergence$hessian_boundary
        excluded <- if (is.data.frame(boundary) && nrow(boundary)) {
            match(boundary$smoothing_parameter, names(object$sp))
        } else integer()
        excluded <- excluded[!is.na(excluded)]
        interior <- setdiff(seq_len(nrow(hessian)), excluded)
        # An indefinite interior block inverts without error but gives
        # negative or unbounded smoothing-parameter variances, so refuse it
        # rather than return a misleading covariance.
        interior_block <- hessian[interior, interior, drop=FALSE]
        interior_values <- tryCatch(
            eigen(
                (interior_block + t(interior_block)) / 2,
                symmetric=TRUE,
                only.values=TRUE
            )$values,
            error=function(e) NA_real_
        )
        if (!length(interior_values) || any(!is.finite(interior_values)) ||
                min(interior_values) <= sqrt(.Machine$double.eps)) {
            stop(
                'Unconditional inference requires a positive-definite outer ',
                'Hessian after boundary smoothing parameters are excluded; ',
                'the smallest remaining eigenvalue is ',
                format(min(interior_values), digits=4), '. ',
                'See fit_diagnostics() for the indefinite_outer_hessian ',
                'reason, or use unconditional = FALSE.',
                call.=FALSE
            )
        }
        rho_covariance <- tryCatch({
            full <- matrix(0, nrow(hessian), ncol(hessian))
            full[interior, interior] <- solve(
                hessian[interior, interior, drop=FALSE]
            )
            full[seq_len(penalty_count), seq_len(penalty_count), drop=FALSE]
        }, error=function(e) NULL)
        if (is.null(rho_covariance) || any(!is.finite(rho_covariance))) {
            stop('Smoothing-parameter covariance is unavailable')
        }
        derivatives <- matrix(0, nrow=length(indices), ncol=penalty_count)
        for (i in seq_len(penalty_count)) {
            rhs <- object$sp[[i]] *
                object$sparse$penalty_components[[i]] %*%
                object$coefficients
            derivatives[, i] <- -.cdr_factor_solve(
                object$sparse$factor,
                rhs
            )[indices, 1L]
        }
        covariance <- covariance +
            derivatives %*% rho_covariance %*% t(derivatives)
        covariance <- (covariance + t(covariance)) / 2
    }
    coefficient_names <- names(object$coefficients)[indices]
    dimnames(covariance) <- list(coefficient_names, coefficient_names)
    covariance
}

.sparse_schur_inverse_diagonal <- function(factor, chunk_size=256L) {
    core_cholesky <- factor$core_cholesky
    core_inverse_factor <- backsolve(
        core_cholesky,
        diag(nrow(core_cholesky))
    )
    core_diagonal <- rowSums(core_inverse_factor^2)
    block_diagonal <- unlist(lapply(
        factor$block_cholesky,
        function(cholesky) {
            if (nrow(cholesky) == 1L) return(1 / cholesky[[1L]]^2)
            inverse_factor <- backsolve(cholesky, diag(nrow(cholesky)))
            rowSums(inverse_factor^2)
        }
    ), use.names=FALSE)
    if (!is.null(factor$transfer) && ncol(factor$transfer)) {
        for (start in seq.int(1L, ncol(factor$transfer), by=chunk_size)) {
            columns <- start:min(
                ncol(factor$transfer),
                start + chunk_size - 1L
            )
            transformed <- backsolve(
                core_cholesky,
                factor$transfer[, columns, drop=FALSE],
                transpose=TRUE
            )
            block_diagonal[columns] <- block_diagonal[columns] +
                colSums(transformed^2)
        }
    } else if (is.null(factor$transfer)) {
        offset <- 0L
        for (g in seq_along(factor$blocks)) {
            block_size <- length(factor$blocks[[g]])
            columns <- offset + seq_len(block_size)
            offset <- offset + block_size
            block_inverse <- chol2inv(factor$block_cholesky[[g]])
            local_transfer <- block_inverse %*% t(factor$cross[[g]])
            transformed <- backsolve(
                core_cholesky,
                t(local_transfer),
                transpose=TRUE
            )
            block_diagonal[columns] <- block_diagonal[columns] +
                colSums(transformed^2)
        }
    }
    output <- numeric(factor$dimension)
    output[factor$core] <- core_diagonal
    output[unlist(factor$blocks, use.names=FALSE)] <- block_diagonal
    output
}

.sparse_deferred_gradient_hessian <- function(state) {
    system_template <- state$system_template
    unit_values <- state$base_system_values
    for (mapping in state$penalty_mappings) {
        unit_values[mapping$positions] <-
            unit_values[mapping$positions] + mapping$values
    }
    unit_system <- system_template
    methods::slot(unit_system, 'x') <- unit_values
    factor_template <- if (is.null(state$schur_layout)) {
        Matrix::Cholesky(
            unit_system,
            LDL=FALSE,
            perm=TRUE,
            super=state$supernodal
        )
    } else {
        NULL
    }
    factor_system <- function(sp) {
        values <- state$base_system_values
        for (i in seq_along(state$penalty_mappings)) {
            mapping <- state$penalty_mappings[[i]]
            values[mapping$positions] <- values[mapping$positions] +
                sp[[i]] * mapping$values
        }
        system <- system_template
        methods::slot(system, 'x') <- values
        factor <- if (is.null(state$schur_layout)) {
            .cdr_sparse_cholesky(Matrix::update(factor_template, system))
        } else {
            .factor_schur_system(
                system,
                state$schur_layout,
                state$supernodal
            )
        }
        if (is.null(factor)) {
            factor <- Matrix::Cholesky(
                system,
                LDL=FALSE,
                perm=TRUE,
                super=state$supernodal
            )
        }
        list(system=system, factor=factor)
    }
    score <- function(log_sp) {
        sp <- exp(log_sp)
        factored <- factor_system(sp)
        penalty_det <- .sparse_penalty_logdet(state$blocks, sp)
        reml_df <- state$observation_count -
            (state$dimension - penalty_det$rank)
        coefficients <- as.numeric(.cdr_factor_solve(
            factored$factor,
            state$Xty
        ))
        penalized_rss <- state$weighted_response_sum_squares -
            as.numeric(Matrix::crossprod(coefficients, state$Xty))
        penalty_score <- .sparse_penalty_logdet_score(
            state$blocks,
            sp,
            length(sp)
        )
        determinant_scores <- .sparse_logdet_scores(
            factored$factor,
            state$penalty_components,
            sp,
            supports=state$penalty_supports,
            chunk_size=state$trace_chunk_size
        )
        vapply(seq_along(sp), function(i) {
            derivative <- sp[[i]] * state$penalty_components[[i]]
            rss_score <- as.numeric(Matrix::crossprod(
                coefficients,
                derivative %*% coefficients
            ))
            reml_df * rss_score / penalized_rss +
                determinant_scores[[i]] - penalty_score[[i]]
        }, numeric(1))
    }
    profiled <- .central_difference_jacobian(
        score,
        state$log_sp,
        step=state$step
    )
    rss_scores <- vapply(seq_along(state$penalty_components), function(i) {
        derivative <- exp(state$log_sp[[i]]) *
            state$penalty_components[[i]]
        as.numeric(Matrix::crossprod(
            state$coefficients,
            derivative %*% state$coefficients
        ))
    }, numeric(1))
    scale_scores <- rss_scores / state$scale
    unprofiled_rho <- profiled$hessian +
        tcrossprod(scale_scores) / state$reml_df
    hessian <- rbind(
        cbind(unprofiled_rho, -scale_scores),
        c(-scale_scores, state$reml_df)
    ) / 2
    list(hessian=hessian, evaluations=profiled$evaluations)
}

.sparse_resolve_outer_hessian <- function(object) {
    if (!is.null(object$outer.info$hess)) return(object$outer.info$hess)
    deferred <- object$sparse$deferred_hessian
    if (!is.environment(deferred)) {
        stop(
            'Smoothing-parameter covariance was not computed because ',
            'the model was fitted with sparse_control$hessian="none". ',
            'Refit with hessian="gradient" or hessian="defer" for ',
            'unconditional inference.'
        )
    }
    if (is.matrix(deferred$hessian)) return(deferred$hessian)
    if (is.null(deferred$state)) {
        stop('Deferred smoothing-parameter Hessian state is unavailable')
    }
    computed <- .sparse_deferred_gradient_hessian(deferred$state)
    deferred$hessian <- computed$hessian
    deferred$evaluations <- computed$evaluations
    deferred$state <- NULL
    deferred$hessian
}

.sparse_vcov_diagonal <- function(object, chunk_size=256L) {
    dimension <- object$sparse$dimension
    if (inherits(object$sparse$factor, 'cdrgam_schur_factor')) {
        output <- .sparse_schur_inverse_diagonal(
            object$sparse$factor,
            chunk_size=chunk_size
        ) * object$scale
    } else {
        output <- numeric(dimension)
        for (start in seq.int(1L, dimension, by=chunk_size)) {
            indices <- start:min(dimension, start + chunk_size - 1L)
            output[indices] <- diag(.sparse_selected_vcov(object, indices))
        }
    }
    stats::setNames(output, names(object$coefficients))
}

.sparse_effective_df <- function(object) {
    if (is.numeric(object$sparse$effective_df) &&
            length(object$sparse$effective_df) == 1L &&
            is.finite(object$sparse$effective_df)) {
        return(object$sparse$effective_df)
    }
    penalty_components <- object$sparse$penalty_components
    if (is.null(penalty_components)) return(NA_real_)
    if (inherits(object$sparse$factor, 'cdrgam_schur_factor')) {
        layout <- list(
            core=object$sparse$factor$core,
            blocks=object$sparse$factor$blocks
        )
        plan <- .sparse_schur_trace_plan(layout, penalty_components)
        if (!is.null(plan)) {
            scores <- .sparse_schur_logdet_scores(
                object$sparse$factor,
                plan,
                object$sp
            )
            return(object$sparse$dimension - sum(scores))
        }
    }
    penalty_trace <- 0
    for (i in seq_along(penalty_components)) {
        penalty_trace <- penalty_trace + .sparse_logdet_score(
            object$sparse$factor,
            object$sp[[i]] * penalty_components[[i]],
            chunk_size=256L
        )
    }
    object$sparse$dimension - penalty_trace
}

#' @export
vcov.cdrgam_sparse <- function(object, unconditional=FALSE, ...) {
    dimension <- object$sparse$dimension
    limit <- getOption('cdrgam.max_vcov_elements', 25e6)
    if (dimension^2 > limit) {
        stop(
            'The full covariance matrix would contain ',
            format(dimension^2, scientific=FALSE, big.mark=','),
            ' elements. Use estimate_irf() for selected covariance solves or ',
            'increase option cdrgam.max_vcov_elements explicitly.'
        )
    }
    .sparse_selected_vcov(
        object,
        seq_len(dimension),
        unconditional=unconditional
    )
}

#' @rdname predict.cdrgam
#' @export
predict.cdrgam_sparse <- function(object, newdata=NULL, ...) {
    if (is.null(newdata)) return(object$fitted.values)
    if (!is.list(newdata) ||
            !all(c('impulses', 'responses') %in% names(newdata))) {
        stop('newdata must contain impulse and response data frames')
    }
    .predict_cdrgam_streams(
        object,
        impulses=newdata$impulses,
        responses=newdata$responses,
        ...
    )
}

#' @export
print.cdrgam_sparse <- function(x, ...) {
    cat('Continuous-time deconvolutional GAM\n')
    cat('  backend:', x$cdrgam$solver, '\n')
    cat('  IRF terms:', paste(x$cdrgam$term_labels, collapse=', '), '\n')
    cat('  coefficients:', length(x$coefficients), '\n')
    if (identical(x$method, 'GCV.Cp')) {
        criterion <- x$sparse$control$criterion
        if (is.null(criterion)) criterion <- 'GCV'
        cat(
            ' ', criterion, ' score:',
            format(unname(x$gcv.ubre), digits=7), '\n'
        )
    } else {
        cat('  REML criterion:', format(x$reml, digits=7), '\n')
    }
    reductions <- x$cdrgam$boundary_reductions
    if (!is.null(reductions) && nrow(reductions)) {
        applied <- sum(reductions$status == 'applied_and_reoptimized')
        candidates <- sum(
            reductions$status %in% c(
                'certified_boundary_candidate',
                'certified_zero_variance_term'
            )
        )
        cat(
            '  boundary reductions:', applied, 'applied,',
            candidates, 'additional candidates\n'
        )
    }
    cat('  converged:', if (isTRUE(x$converged)) 'yes' else 'no', '\n')
    if (length(x$sparse$convergence$boundary)) {
        cat(
            '  smoothing parameters at boundary:',
            paste(names(x$sparse$convergence$boundary), collapse=', '),
            '\n'
        )
    }
    invisible(x)
}

#' @rdname summary.cdrgam
#' @export
summary.cdrgam_sparse <- function(
        object,
        dispersion=NULL,
        freq=FALSE,
        re.test=TRUE,
        all.coefficients=FALSE,
        ...
) {
    out <- .cdrgam_custom_summary(
        object,
        covariance=function(indices) {
            .sparse_selected_vcov(object, indices)
        },
        smooth_edf=.cdrgam_sparse_smooth_edf(object),
        dispersion=dispersion,
        all.coefficients=all.coefficients,
        all_variances=function() .sparse_vcov_diagonal(object),
        test_structure=.cdrgam_sparse_test_structure(object)
    )
    out$convergence <- object$sparse$convergence
    out$boundary_reductions <- object$cdrgam$boundary_reductions
    out$conditional_on_boundary_reduction <- isTRUE(
        object$cdrgam$conditional_on_boundary_reduction
    )
    class(out) <- c('summary.cdrgam_sparse', 'summary.cdrgam', 'summary.gam')
    out
}

#' @export
print.summary.cdrgam_sparse <- function(x, ...) {
    .print_summary_cdrgam(x, ...)
    cat('Backend:', x$backend, '\n')
    cat('Converged:', if (isTRUE(x$convergence$converged)) 'yes' else 'no', '\n')
    if (isTRUE(x$rank_metadata$parametric$corrected)) {
        cat(
            'Aliased parametric coefficients removed:',
            paste(x$rank_metadata$parametric$dropped, collapse=', '), '\n'
        )
    }
    if (!is.null(x$rank_metadata$resolution) &&
            !identical(x$rank_metadata$resolution, 'none')) {
        cat('Rank resolution:', x$rank_metadata$resolution, '\n')
    }
    reductions <- x$boundary_reductions
    if (!is.null(reductions) && nrow(reductions)) {
        applied <- reductions$status == 'applied_and_reoptimized'
        if (any(applied)) {
            cat('\nApplied boundary penalty reductions:\n')
            print(reductions[applied, , drop=FALSE], row.names=FALSE)
            cat('Inference is conditional on the applied boundary reductions.\n')
        }
        diagnostics <- reductions[!applied, , drop=FALSE]
        if (nrow(diagnostics)) {
            names(diagnostics)[
                names(diagnostics) == 'effective_dimension'
            ] <- 'candidate_dimension'
            heading <- if (any(applied)) {
                '\nAdditional boundary reduction diagnostics:\n'
            } else {
                '\nBoundary reduction diagnostics (no reductions applied):\n'
            }
            cat(heading)
            print(diagnostics, row.names=FALSE)
            cat(
                'Diagnostic rows do not change the fitted basis dimensions.\n'
            )
        }
    }
    if (length(x$convergence$boundary)) {
        cat(
            'Smoothing parameters at boundary:',
            paste(names(x$convergence$boundary), collapse=', '),
            '\n'
        )
    }
    invisible(x)
}
