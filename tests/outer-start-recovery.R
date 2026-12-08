library(cdrgam)

# A rejected first inner solve should move the outer start to an accepted
# point instead of stopping the fit.
recover <- cdrgam:::.cdrgam_gaulss_recover_start
upper <- rep(25, 2L)
seen <- list()
# Inner solves are accepted only once both log smoothing parameters reach 3.
evaluate <- function(log_sp) {
    seen[[length(seen) + 1L]] <<- log_sp
    if (all(log_sp >= 3)) {
        list(criterion=sum(log_sp^2), solution=list())
    } else {
        list(criterion=1e50, solution=NULL,
            invalid_reason=sprintf('rejected at %g', min(log_sp)))
    }
}

# An accepted start is returned unchanged after one evaluation.
stopifnot(identical(recover(c(5, 5), evaluate, upper), c(5, 5)),
    length(seen) == 1L)

# Heavier smoothing is tried in order: +2 is rejected, +4 is accepted.
seen <- list()
stopifnot(identical(recover(c(0, 1), evaluate, upper), c(4, 5)),
    length(seen) == 3L)

# The best earlier accepted point is tried before any shift.
seen <- list()
stopifnot(identical(
    recover(c(0, 0), evaluate, upper, best_parameters=c(3, 3)), c(3, 3)),
    length(seen) == 2L)

# Shifts respect the upper bound.
stopifnot(identical(recover(c(-1, 24), evaluate, upper), c(3, 25)))

# When nothing is accepted, the error lists every rejection reason.
never <- function(log_sp) list(criterion=1e50, solution=NULL,
    invalid_reason='iteration limit')
message <- tryCatch(recover(c(0, 0), never, upper), error=conditionMessage)
stopifnot(
    grepl('No starting smoothing parameters', message),
    grepl('start: iteration limit', message, fixed=TRUE),
    grepl('smoothing +8: iteration limit', message, fixed=TRUE)
)
cat('outer start recovery tests passed\n')
