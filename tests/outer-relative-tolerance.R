library(cdrgam)

# With relative_tolerance the safeguarded outer optimizer applies mgcv's outer
# Newton test: projected score at most 5 * tol * |criterion| and a last
# accepted criterion change of at most tol * |criterion|.
optimize <- cdrgam:::.safeguarded_outer_bfgs
center <- c(1, -2, 0.5)
curvature <- c(1, 4, 0.25)
objective <- function(offset) function(x) offset + sum(curvature * (x - center)^2)
score <- function(x) 2 * curvature * (x - center)
lower <- rep(-10, 3L)
upper <- rep(10, 3L)
start <- c(5, 5, 5)

absolute <- optimize(start, objective(0), score, lower, upper,
    gradient_tolerance=1e-8)
large <- optimize(start, objective(1e6), score, lower, upper,
    gradient_tolerance=NULL, relative_tolerance=1e-6)
small <- optimize(start, objective(1), score, lower, upper,
    gradient_tolerance=NULL, relative_tolerance=1e-6)

stopifnot(
    absolute$convergence == 0L,
    max(abs(absolute$gradient)) <= 1e-8,
    identical(absolute$gradient_tolerance, 1e-8),
    large$convergence == 0L,
    small$convergence == 0L,
    grepl('relative', large$message),
    # The recorded tolerance is 5 * tol * |criterion| at the endpoint.
    isTRUE(all.equal(large$gradient_tolerance, 5e-6 * abs(large$value))),
    max(abs(large$gradient)) <= large$gradient_tolerance,
    max(abs(small$gradient)) <= small$gradient_tolerance,
    # A larger criterion scale stops earlier and further from the optimum.
    large$counts[['gradient']] <= small$counts[['gradient']],
    max(abs(small$par - center)) < 1e-5,
    inherits(try(optimize(start, objective(1), score, lower, upper,
        relative_tolerance=-1), silent=TRUE), 'try-error')
)
