library(cdrgam)

# A tensor IRF with a centered time or smooth-predictor margin warns when
# the formula lacks the lower-order term that carries what centering
# removes, and is silent once that term is present.
simulation <- simulate_cdr(
    list(A=function(lag) exp(-lag)),
    n_impulses=140, n_responses=120, duration=24, window=2, seed=812
)
warnings_of <- function(formula) {
    caught <- character()
    withCallingHandlers(
        prepare_cdrgam(formula, simulation$impulses, simulation$responses,
            window=c(0, 2), history='ragged', rescale_predictors=FALSE,
            quiet=TRUE),
        warning=function(condition) {
            caught <<- c(caught, conditionMessage(condition))
            invokeRestart('muffleWarning')
        }
    )
    caught
}
hierarchy <- function(messages) grep('constrained to zero', messages,
    value=TRUE)

time_only <- hierarchy(warnings_of(response ~ irf(A, k_l=5, k_t=3)))
stopifnot(length(time_only) == 1L, grepl('k_t=NULL', time_only))
stopifnot(!length(hierarchy(warnings_of(
    response ~ irf(A, k_l=5) + irf(A, k_l=5, k_t=3) + irf(1, k_l=5, k_t=3)
))))

smooth_only <- hierarchy(warnings_of(
    response ~ irf(A, k_l=5, k_p=3) - irf(1)
))
stopifnot(length(smooth_only) == 1L, grepl('matching irf(1)', smooth_only, fixed=TRUE))
stopifnot(!length(hierarchy(warnings_of(response ~ irf(A, k_l=5, k_p=3)))))

# The full tensor needs both lower-order terms.
both <- hierarchy(warnings_of(
    response ~ irf(A, k_l=5, k_t=3, k_p=3) - irf(1)
))
stopifnot(length(both) == 2L)
stopifnot(!length(hierarchy(warnings_of(
    response ~ irf(A, k_l=5, k_t=3, k_p=3) + irf(A, k_l=5, k_p=3) +
        irf(1, k_l=5, k_t=3)
))))

cat('irf hierarchy checks passed\n')
