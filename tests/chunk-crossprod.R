library(cdrgam)

chunk_crossprod <- cdrgam:::.sparse_chunk_crossprod
agree <- function(X) {
    fast <- chunk_crossprod(X)
    reference <- as.matrix(Matrix::crossprod(X))
    isTRUE(Matrix::isSymmetric(fast)) &&
        max(abs(as.matrix(fast) - reference)) <=
            1e-10 * max(1, max(abs(reference)))
}

set.seed(2027)
rows <- 400L
dense <- Matrix::Matrix(matrix(stats::rnorm(rows * 60L), rows), sparse=TRUE)
sparse <- Matrix::rsparsematrix(rows, 300L, density=0.01)
empty <- Matrix::Matrix(0, rows, 5L, sparse=TRUE)

stopifnot(
    # Dense population-style columns mixed with sparse ones, in either order
    # and with empty columns between them.
    agree(cbind(dense, sparse)),
    agree(cbind(sparse, empty, dense)),
    # Too few dense columns falls back to the sparse product.
    agree(cbind(dense[, 1:10], sparse)),
    # Every column dense, and a chunk with no dense columns at all.
    agree(dense),
    agree(sparse)
)

# Row weights, including negative observed-information weights, give
# crossprod(X, weights * X) on the dense, mixed, and fallback paths.
agree_weighted <- function(X, weights) {
    fast <- chunk_crossprod(X, weights=weights)
    reference <- as.matrix(Matrix::crossprod(X, weights * X))
    isTRUE(Matrix::isSymmetric(fast)) &&
        max(abs(as.matrix(fast) - reference)) <=
            1e-10 * max(1, max(abs(reference)))
}
positive <- stats::rexp(rows)
signed <- stats::rnorm(rows)
stopifnot(
    agree_weighted(cbind(dense, sparse), positive),
    agree_weighted(cbind(sparse, empty, dense), signed),
    agree_weighted(cbind(dense[, 1:10], sparse), signed),
    agree_weighted(dense, signed),
    agree_weighted(sparse, positive),
    inherits(try(chunk_crossprod(dense, weights=positive[-1L]),
        silent=TRUE), 'try-error')
)

# A column split built once gives the same products for any weights, and its
# row subsets match products of the subsetted chunk.
split_columns <- cdrgam:::.sparse_column_split
split_rows <- cdrgam:::.sparse_column_split_rows
mixed <- cbind(sparse, empty, dense)
split <- split_columns(mixed)
subset <- 101:300
same <- function(a, b) max(abs(as.matrix(a) - as.matrix(b))) <=
    1e-10 * max(1, max(abs(as.matrix(b))))
stopifnot(
    length(split$dense) == ncol(dense),
    same(chunk_crossprod(split, weights=signed),
        Matrix::crossprod(mixed, signed * mixed)),
    same(chunk_crossprod(split_rows(split, subset), weights=positive[subset]),
        Matrix::crossprod(mixed[subset, ], positive[subset] * mixed[subset, ])),
    length(split_columns(sparse)$dense) == 0L,
    same(chunk_crossprod(split_rows(split_columns(sparse), subset)),
        Matrix::crossprod(sparse[subset, ]))
)

# Paired splits give the rectangular weighted product used for the
# location-by-scale block, for every mix of dense and fallback splits.
pair <- cdrgam:::.sparse_split_crossprod_pair
other <- cbind(dense[, 1:40], sparse[, 1:50])
for (left in list(mixed, sparse)) for (right in list(other, sparse)) {
    stopifnot(same(
        pair(split_columns(left), split_columns(right), weights=signed),
        Matrix::crossprod(left, signed * right)
    ))
}
stopifnot(
    same(pair(split_rows(split_columns(mixed), subset),
        split_rows(split_columns(other), subset)),
        Matrix::crossprod(mixed[subset, ], other[subset, ])),
    inherits(try(pair(split_columns(mixed), split_rows(split, subset)),
        silent=TRUE), 'try-error')
)

# Columns that share no row give exact zeros in the dense blocks; these are
# not stored, so the pattern matches a plain sparse cross product. Here two
# groups of dense columns occupy disjoint rows, as for two subjects in one
# chunk.
first <- Matrix::Matrix(rbind(
    matrix(stats::rnorm(200L * 40L), 200L),
    matrix(0, 200L, 40L)
), sparse=TRUE)
second <- Matrix::Matrix(rbind(
    matrix(0, 200L, 40L),
    matrix(stats::rnorm(200L * 40L), 200L)
), sparse=TRUE)
disjoint <- cbind(first, second)
disjoint_product <- chunk_crossprod(disjoint)
stopifnot(
    agree(disjoint),
    all(methods::slot(disjoint_product, 'x') != 0),
    length(methods::slot(disjoint_product, 'x')) ==
        length(methods::slot(
            Matrix::forceSymmetric(Matrix::crossprod(disjoint), uplo='U'),
            'x'
        ))
)

# Row extraction through a transposed source matches direct subscripting for
# ungrouped sparse components, dense matrices, and grouped components.
row_source <- cdrgam:::.sparse_component_row_source
component_rows <- cdrgam:::.sparse_component_rows
ungrouped <- Matrix::rsparsematrix(500L, 40L, density=0.05)
dense_matrix <- matrix(stats::rnorm(500L * 3L), 500L)
grouped <- function(base) structure(list(
    base=base,
    group_index=rep(1:5, each=100L),
    group_count=5L,
    base_dimension=ncol(base)
), class='cdrgam_sparse_grouped_component')
same_rows <- function(component, rows) {
    expected <- as.matrix(component_rows(component, rows))
    observed <- as.matrix(component_rows(row_source(component), rows))
    identical(dim(expected), dim(observed)) && identical(expected, observed)
}
for (rows in list(1:120, 121:500, 250L)) {
    stopifnot(
        same_rows(ungrouped, rows),
        same_rows(dense_matrix, rows),
        same_rows(grouped(dense_matrix), rows)
    )
}

# A chunk assembled over its nonempty columns, with its cross product placed
# back at the global indices, matches the cross product of the full chunk.
set.seed(11)
components <- list(
    Matrix::rsparsematrix(500L, 30L, density=0.05),
    grouped(matrix(stats::rnorm(500L * 3L), 500L)),
    Matrix::Matrix(cbind(1, stats::rnorm(500L)), sparse=TRUE),
    grouped(matrix(stats::rnorm(500L * 2L), 500L))
)
offsets <- cumsum(c(0, vapply(
    components, cdrgam:::.sparse_component_ncol, numeric(1)
)))[seq_along(components)]
total_columns <- sum(vapply(components, cdrgam:::.sparse_component_ncol, numeric(1)))
sources <- lapply(components, row_source)
weights <- stats::runif(500L)
for (range in list(c(1L, 120L), c(180L, 260L), c(401L, 500L))) {
    rows <- range[[1L]]:range[[2L]]
    full <- do.call(cbind, lapply(components, component_rows, rows=rows))
    full <- Matrix::Diagonal(x=weights[rows]) %*% full
    reference <- as.matrix(Matrix::crossprod(full))
    chunk <- cdrgam:::.sparse_compact_chunk(
        sources, offsets, range[[1L]], range[[2L]], weights[rows]
    )
    expanded <- cdrgam:::.sparse_expand_symmetric(
        chunk_crossprod(chunk$X), chunk$columns, total_columns
    )
    stopifnot(
        ncol(chunk$X) < total_columns,
        max(abs(as.matrix(expanded) - reference)) < 1e-10 * max(1, abs(reference))
    )
}

# Row groups: rows that share a column pattern, as in by-subject IRF terms,
# multiply as dense blocks. Products, row subsets, and location-scale pairs
# must match the ungrouped products.
set.seed(3141)
group_rows <- 640L
subjects <- 8L
subject <- rep(seq_len(subjects), each=group_rows / subjects)
by_subject <- function(width) {
    blocks <- lapply(seq_len(subjects), function(g) {
        values <- matrix(0, group_rows, width)
        values[subject == g, ] <- stats::rnorm(sum(subject == g) * width)
        values
    })
    Matrix::Matrix(do.call(cbind, blocks), sparse=TRUE)
}
population <- Matrix::Matrix(
    matrix(stats::rnorm(group_rows * 40L), group_rows), sparse=TRUE
)
location <- cbind(population, by_subject(6L))
scale <- cbind(by_subject(4L), population[, 1:35])
grouped_location <- split_columns(location, row_groups=TRUE)
grouped_scale <- split_columns(scale, row_groups=TRUE)
plain_location <- split_columns(location)
plain_scale <- split_columns(scale)
weights <- stats::rnorm(group_rows)
subset <- c(5:150, 300:420)
pair <- cdrgam:::.sparse_split_crossprod_pair
stopifnot(
    !is.null(grouped_location$groups),
    length(grouped_location$groups$blocks) == subjects,
    identical(grouped_location$groups$row_group, grouped_scale$groups$row_group),
    same(chunk_crossprod(grouped_location, weights=weights),
        Matrix::crossprod(location, weights * location)),
    same(chunk_crossprod(grouped_scale, weights=weights),
        chunk_crossprod(plain_scale, weights=weights)),
    same(chunk_crossprod(split_rows(grouped_location, subset),
            weights=weights[subset]),
        Matrix::crossprod(location[subset, ],
            weights[subset] * location[subset, ])),
    same(pair(grouped_location, grouped_scale, weights=weights),
        Matrix::crossprod(location, weights * scale)),
    same(pair(split_rows(grouped_location, subset),
            split_rows(grouped_scale, subset), weights=weights[subset]),
        Matrix::crossprod(location[subset, ], weights[subset] * scale[subset, ])),
    # A grouped split paired with an ungrouped one.
    same(pair(grouped_location, plain_scale, weights=weights),
        Matrix::crossprod(location, weights * scale)),
    same(pair(plain_location, grouped_scale),
        Matrix::crossprod(location, scale)),
    # Rows with nearly unique patterns would give tiny groups, so the split
    # keeps the sparse product.
    is.null(split_columns(cbind(population, sparse[seq_len(400L), ][
        rep(seq_len(400L), length.out=group_rows), ]), row_groups=TRUE)$groups)
)
cat('row-group cross-product checks passed\n')
