library(cdrgam)

# The joint inner algorithm switches to direct Newton steps on the observed
# penalized Hessian. It must reach the same penalized optimum as the
# Fisher-scoring and coupled algorithms, in fewer iterations than Fisher
# scoring when heavy-tailed responses make the observed and expected scale
# curvature differ.
set.seed(4417)
impulses <- data.frame(
    time=sort(stats::runif(300L, 0, 60)),
    location_signal=stats::rnorm(300L),
    scale_signal=stats::rnorm(300L)
)
responses <- data.frame(
    time=sort(stats::runif(400L, 0.5, 60)),
    response=stats::rt(400L, df=3)
)
formulas <- list(
    location=response ~ irf(location_signal, window=c(0, 1), k_l=5),
    scale=~ irf(scale_signal, window=c(0, 1), k_l=5)
)
design <- prepare_cdrgam(
    formulas, impulses, responses, history='ragged', quiet=TRUE
)
assemblies <- lapply(design$parameters, function(parameter_design) {
    cdrgam:::.cdrgam_distributional_sparse_setup(parameter_design, list())
})
sp <- unlist(lapply(assemblies, cdrgam:::.cdrgam_sparse_initial_sp),
    use.names=FALSE)
b <- cdrgam:::.cdrgam_gaulss_b(cdrgam_family('gaulss'))
fit <- function(algorithm) {
    cdrgam:::.cdrgam_gaulss_sparse_fixed(
        assemblies, sp, b, tolerance=1e-8, relative_tolerance=1e-14,
        maxit=200L, algorithm=algorithm
    )
}
joint <- fit('joint')
alternating <- fit('alternating')
mixed <- fit('mixed')

close <- function(a, b, tolerance=1e-5) {
    max(abs(a - b)) <= tolerance * max(1, max(abs(b)))
}
cat(sprintf('iterations: joint=%d (newton=%d) alternating=%d mixed=%d\n',
    joint$iterations, joint$newton_steps, alternating$iterations,
    mixed$iterations))
stopifnot(
    isTRUE(joint$converged),
    joint$newton_steps > 0L,
    # The first two iterations take Fisher steps.
    joint$newton_steps <= joint$iterations - 2L,
    abs(joint$objective - alternating$objective) <=
        1e-6 * max(1, abs(alternating$objective)),
    abs(joint$objective - mixed$objective) <=
        1e-6 * max(1, abs(mixed$objective)),
    close(joint$coefficients, mixed$coefficients, 1e-3),
    joint$iterations < alternating$iterations
)

# A Newton step is refused without the cross block, for an indefinite
# Hessian, and for a non-descent step; the caller then uses Fisher scoring.
newton <- cdrgam:::.cdrgam_gaulss_newton_step
dimensions <- c(location=2L, scale=2L)
penalties <- list(location=Matrix::Diagonal(2L) * 0,
    scale=Matrix::Diagonal(2L) * 0)
definite <- list(information=list(
    location=Matrix::Matrix(diag(2), sparse=TRUE),
    scale=Matrix::Matrix(diag(2), sparse=TRUE),
    cross=Matrix::Matrix(0.1, 2L, 2L, sparse=TRUE)
))
indefinite <- definite
indefinite$information$cross <- Matrix::Matrix(2, 2L, 2L, sparse=TRUE)
gradients <- list(location=c(1, -1), scale=c(0.5, 0))
step <- newton(definite, penalties, gradients, dimensions)
hessian <- rbind(cbind(diag(2), matrix(0.1, 2, 2)),
    cbind(matrix(0.1, 2, 2), diag(2)))
stopifnot(
    close(unlist(step$steps), -solve(hessian, unlist(gradients)), 1e-10),
    is.null(newton(indefinite, penalties, gradients, dimensions)),
    is.null(newton(list(information=definite$information[1:2]),
        penalties, gradients, dimensions))
)

# A previous factor is updated numerically and gives the same step; a
# previous factor whose pattern lacks an entry of the new Hessian is replaced
# by a fresh factorization instead of giving a wrong step.
updated <- newton(definite, penalties, gradients, dimensions,
    previous=step$factor)
sparse_definite <- definite
sparse_definite$information$cross <- Matrix::Matrix(
    c(0.1, 0, 0, 0), 2L, 2L, sparse=TRUE
)
sparse_step <- newton(sparse_definite, penalties, gradients, dimensions)
dense_hessian <- rbind(cbind(diag(2), matrix(0.1, 2, 2)),
    cbind(matrix(0.1, 2, 2), diag(2)))
refactored <- newton(definite, penalties, gradients, dimensions,
    previous=sparse_step$factor)
stopifnot(
    close(unlist(updated$steps), unlist(step$steps), 1e-12),
    close(unlist(refactored$steps),
        -solve(dense_hessian, unlist(gradients)), 1e-10)
)

# The joint factor estimate counts at least the nonzeros of the Hessian's
# lower triangle and at most a dense triangle.
factor_bytes <- cdrgam:::.cdrgam_gaulss_joint_factor_bytes(assemblies)
dimension <- sum(vapply(assemblies, `[[`, integer(1), 'dimension'))
stopifnot(
    is.finite(factor_bytes),
    factor_bytes >= 12 * dimension,
    factor_bytes <= 12 * dimension * (dimension + 1) / 2
)

# Three consecutive Newton rejections pause Newton steps for a few Fisher
# iterations instead of disabling them for the rest of the solve. The first
# four attempts are forced to fail; later attempts must still be made and
# accepted, and the solve must reach the same optimum.
namespace <- asNamespace('cdrgam')
original <- get('.cdrgam_gaulss_newton_attempt', envir=namespace)
attempts <- 0L
utils::assignInNamespace('.cdrgam_gaulss_newton_attempt', function(...) {
    attempts <<- attempts + 1L
    if (attempts <= 4L) return(list(step=NULL, reason='forced'))
    original(...)
}, 'cdrgam')
backoff <- tryCatch(fit('joint'), finally=utils::assignInNamespace(
    '.cdrgam_gaulss_newton_attempt', original, 'cdrgam'
))
cat(sprintf('backoff: iterations=%d newton=%d attempts=%d\n',
    backoff$iterations, backoff$newton_steps, attempts))
stopifnot(
    isTRUE(backoff$converged),
    attempts > 4L,
    backoff$newton_steps > 0L,
    abs(backoff$objective - joint$objective) <=
        1e-6 * max(1, abs(joint$objective))
)

# When the observed Hessian is indefinite, the blended step moves its scale
# and cross curvature toward the expected information and uses the largest
# weight that factors and descends. It is NULL when no weight works.
blended_step <- cdrgam:::.cdrgam_gaulss_blended_newton_step
expected <- list(information=list(
    location=Matrix::Matrix(diag(2), sparse=TRUE),
    scale=Matrix::Matrix(diag(2), sparse=TRUE)
))
observed <- list(information=list(
    location=expected$information$location,
    scale=Matrix::Matrix(diag(c(-0.5, 1)), sparse=TRUE),
    cross=Matrix::Matrix(0.4, 2L, 2L, sparse=TRUE)
))
stopifnot(is.null(newton(observed, penalties, gradients, dimensions)))
attempt <- cdrgam:::.cdrgam_gaulss_newton_attempt(
    observed, penalties, gradients, dimensions
)
stopifnot(identical(attempt$reason, 'not positive definite'))
blended <- blended_step(observed, expected, penalties, gradients, dimensions)
blend <- blended$step
weight <- blended$weight
blended_hessian <- rbind(
    cbind(diag(2), matrix(0.4 * weight, 2, 2)),
    cbind(matrix(0.4 * weight, 2, 2), diag(c(1 - 1.5 * weight, 1)))
)
stopifnot(
    weight == 0.5,
    close(unlist(blend$steps), -solve(blended_hessian, unlist(gradients)),
        1e-10),
    sum(unlist(gradients) * unlist(blend$steps)) < 0
)
# A weight of 0.5 fails here, and 0.25 succeeds.
steep <- observed
steep$information$scale <- Matrix::Matrix(diag(c(-2, 1)), sparse=TRUE)
steep_blend <- blended_step(steep, expected, penalties, gradients, dimensions)
stopifnot(
    identical(steep_blend$weight, 0.25),
    identical(steep_blend$reasons, c('0.5'='not positive definite'))
)
hopeless <- steep
hopeless$information$scale <- Matrix::Matrix(diag(c(-20, 1)), sparse=TRUE)
hopeless_blend <- blended_step(hopeless, expected, penalties, gradients,
    dimensions)
stopifnot(
    is.null(hopeless_blend$step),
    identical(names(hopeless_blend$reasons), c('0.5', '0.25'))
)
# An accepted step has no refusal reason.
accepted <- cdrgam:::.cdrgam_gaulss_newton_attempt(
    definite, penalties, gradients, dimensions
)
stopifnot(is.na(accepted$reason), !is.null(accepted$step))

# A saddle step follows the most negative curvature direction downhill and
# lowers the objective; at a minimum, where no direction curves downward, it
# returns no step.
saddle_step <- cdrgam:::.cdrgam_gaulss_saddle_step
objective <- function(coefficients) {
    x <- c(coefficients$location, coefficients$scale)
    x[[1]]^2 / 2 - x[[2]]^2 / 2 + x[[2]]^4 / 4
}
start <- list(location=0.3, scale=0.05)
saddle_hessian <- Matrix::Matrix(diag(c(1, -1 + 3 * 0.05^2)), sparse=TRUE)
gradient <- c(0.3, -0.05 + 0.05^3)
escaped <- saddle_step(saddle_hessian, gradient, start, objective,
    objective(start))
stopifnot(
    !is.null(escaped$coefficients),
    escaped$eigenvalue < 0,
    escaped$improvement > 0,
    escaped$coefficients$scale > start$scale,
    abs(escaped$coefficients$location - start$location) < 1e-12
)
minimum <- saddle_step(Matrix::Matrix(diag(c(1, 2)), sparse=TRUE), c(0, 0),
    list(location=0, scale=0), objective, 0)
stopifnot(is.null(minimum$coefficients), minimum$eigenvalue > 0)

local({
    # The CHOLMOD wrapper factors positive definite systems, returns NULL
    # for indefinite ones, applies a diagonal shift, and reuses a previous
    # factor's analysis; the damped gaulss factorization still succeeds.
    core <- asNamespace('cdrgam')
    set.seed(3)
    A <- Matrix::rsparsematrix(60, 60, 0.1)
    positive <- Matrix::forceSymmetric(
        Matrix::crossprod(A) + Matrix::Diagonal(60, 1), uplo='U'
    )
    indefinite <- Matrix::forceSymmetric(
        positive - Matrix::Diagonal(60, 0.5 * stats::median(Matrix::diag(positive))),
        uplo='U'
    )
    rhs <- seq_len(60) / 60
    for (supernodal in c(TRUE, FALSE)) {
        factor <- core$.cdrgam_cholmod_factor(positive, supernodal)
        stopifnot(inherits(factor, 'CHMfactor'))
        stopifnot(max(abs(
            as.numeric(Matrix::solve(factor, rhs)) -
                as.numeric(solve(as.matrix(positive), rhs))
        )) < 1e-8)
        stopifnot(abs(
            as.numeric(Matrix::determinant(factor, sqrt=FALSE)$modulus) -
                as.numeric(determinant(as.matrix(positive))$modulus)
        ) < 1e-8)
        stopifnot(is.null(core$.cdrgam_cholmod_factor(indefinite, supernodal)))
        reused <- core$.cdrgam_cholmod_factor(
            positive * 2, supernodal, previous=factor
        )
        stopifnot(max(abs(
            as.numeric(Matrix::solve(reused, rhs)) -
                as.numeric(Matrix::solve(factor, rhs)) / 2
        )) < 1e-8)
        shift <- 3 * stats::median(Matrix::diag(positive))
        shifted <- core$.cdrgam_cholmod_factor(indefinite, supernodal, shift)
        stopifnot(max(abs(
            as.numeric(Matrix::solve(shifted, rhs)) -
                as.numeric(solve(as.matrix(indefinite) + diag(shift, 60), rhs))
        )) < 1e-8)
    }
    supernodal_factor <- core$.cdrgam_cholmod_factor(positive, TRUE)
    kept <- core$.cdrgam_cholmod_factor(
        positive, FALSE, previous=supernodal_factor
    )
    stopifnot(inherits(kept, 'dCHMsuper'))
    stopifnot(inherits(core$.cdrgam_cholmod_factor(positive, NA), 'CHMfactor'))
    stopifnot(length(indefinite@factors) == 0L)
    exact <- core$.cdrgam_gaulss_step_factor(positive, TRUE)
    stopifnot(exact$damping == 0)
    damped <- core$.cdrgam_gaulss_step_factor(indefinite, TRUE)
    stopifnot(damped$damping > 0, inherits(damped$factor, 'CHMfactor'))
})
