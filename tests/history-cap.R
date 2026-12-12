library(cdrgam)

# max_events keeps only the latest impulses in each response's window.
impulses <- data.frame(
    series=rep(c('a', 'b'), each=6),
    time=c(0, 1, 2, 3, 4, 5, 0, 0.5, 1, 1.5, 2, 2.5),
    x=seq_len(12)
)
responses <- data.frame(series=c('a', 'a', 'b'), time=c(2, 5, 2.5))
links <- function(max_events=NULL) cdrgam:::.build_history_links(
    impulses, responses, 'series', 'time', 'time', c(0, 3), max_events
)
full <- links()
stopifnot(identical(full$counts, c(3L, 4L, 6L)))
stopifnot(identical(links(6L)[c('impulse_index', 'counts')],
    full[c('impulse_index', 'counts')]))
capped <- links(2L)
stopifnot(identical(capped$counts, c(2L, 2L, 2L)))
# The kept impulses are the latest two, including one at the response time.
stopifnot(identical(capped$impulse_index, c(2L, 3L, 5L, 6L, 11L, 12L)))
stopifnot(identical(capped$delay, c(1, 0, 1, 0, 0.5, 0)))
stopifnot(inherits(try(irf(x, max_events=0), silent=TRUE), 'try-error'))
stopifnot(inherits(try(irf(x, max_events=1.5), silent=TRUE), 'try-error'))

# The model-level cap reaches every term, including the implicit irf(1); a
# term-level cap overrides it. Prediction relinks with the stored cap.
simulation <- simulate_cdr(
    list(A=function(lag) exp(-lag)),
    n_impulses=300, n_responses=120, duration=24, window=3, seed=314
)
prepare <- function(formula) prepare_cdrgam(
    formula, simulation$impulses, simulation$responses, window=c(0, 3),
    max_events=3, k_l=5, rescale_predictors=FALSE, quiet=TRUE
)
caps <- function(design) sort(vapply(design$specification, function(spec) {
    if (is.null(spec$max_events)) NA_integer_ else spec$max_events
}, integer(1)), na.last=TRUE)
stopifnot(identical(unname(caps(prepare(response ~ irf(A)))), c(3L, 3L)))
stopifnot(identical(unname(caps(prepare(response ~ irf(A, max_events=5)))),
    c(3L, 5L)))
design <- prepare(response ~ irf(A))
fit <- cdrgam.fit(design)
stopifnot(max(abs(predict(fit, newdata=simulation) - fitted(fit))) < 1e-8)
uncapped <- cdrgam(
    response ~ irf(A), simulation$impulses, simulation$responses, window=c(0, 3),
    k_l=5, rescale_predictors=FALSE
)
stopifnot(abs(predict(uncapped, newdata=simulation)[1] - fitted(fit)[1]) > 0)
# A location-scale preparation passes the cap to both parameters.
distributional <- prepare_cdrgam(
    list(location=response ~ irf(A), scale=~ irf(A)),
    simulation$impulses, simulation$responses, window=c(0, 3),
    max_events=4, k_l=5, rescale_predictors=FALSE, quiet=TRUE
)
stopifnot(all(unlist(lapply(distributional$parameters, function(part) {
    vapply(part$specification, `[[`, integer(1), 'max_events')
})) == 4L))
cat('history cap checks passed\n')
