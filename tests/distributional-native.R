library(cdrgam)

# These checks compare designs with native-unit references, so they fit
# without predictor rescaling.

# These comparisons check solver agreement on models fitted before linear
# predictor centering became the default; they keep uncentered predictors.

set.seed(9341)
n_impulses <- 180L
n_responses <- 260L
impulses <- data.frame(
    time=sort(stats::runif(n_impulses, 0, 45)),
    location_signal=stats::rnorm(n_impulses),
    scale_signal=stats::rnorm(n_impulses)
)
responses <- data.frame(time=sort(stats::runif(n_responses, 0.5, 45)))
responses$response <- stats::rnorm(n_responses)

formulas <- list(
    location=response ~
        irf(location_signal, window=c(0, 1.5), k_l=6) - irf(1),
    scale=~ irf(scale_signal, window=c(0, 1.5), k_l=6) - irf(1)
)
design <- prepare_cdrgam(rescale_predictors=FALSE,
    center_predictors=FALSE,
    formulas,
    impulses,
    responses,
    history='ragged',
    chunk_size=47,
    quiet=TRUE
)
stopifnot(
    inherits(design, 'cdrgam_distributional_design'),
    identical(names(design$parameters), c('location', 'scale')),
    identical(design$response_name, 'response')
)

fit <- cdrgam.fit(
    design,
    family='gaulss',
    backend='mgcv',
    method='REML'
)
one_step <- cdrgam(rescale_predictors=FALSE,
    center_predictors=FALSE,
    formulas,
    impulses,
    responses,
    family='gaulss',
    backend='mgcv',
    method='REML',
    history='ragged',
    chunk_size=47
)
stopifnot(
    inherits(fit, 'cdrgam'),
    inherits(fit, 'gam'),
    isTRUE(fit$cdrgam$distributional),
    identical(fit$cdrgam$engine, 'gam'),
    identical(one_step$cdrgam$engine, 'gam'),
    max(abs(stats::coef(one_step) - stats::coef(fit))) < 1e-9,
    identical(
        fit$cdrgam$term_labels,
        c('location:location_signal', 'scale:scale_signal')
    )
)
# The effect catalog of a distributional fit names each term's predictor.
catalog <- effect_catalog(fit)
stopifnot(identical(
    lapply(catalog$predictors, as.character),
    list('location_signal', 'scale_signal')
))

block <- cdrgam.fit(
    design,
    family='gaulss',
    backend='block',
    method='REML'
)
sparse_progress <- list()
sparse <- cdrgam.fit(
    design,
    family='gaulss',
    backend='sparse',
    method='REML',
    solver_trace=function(record) {
        sparse_progress[[length(sparse_progress) + 1L]] <<- record
    }
)
hybrid_progress <- list()
hybrid_sparse <- cdrgam.fit(
    design,
    family='gaulss',
    backend='sparse',
    method='REML',
    solver_trace=function(record) {
        hybrid_progress[[length(hybrid_progress) + 1L]] <<- record
    },
    sparse_control=list(
        gradient='hybrid',
        warmup='stochastic',
        gradient_probes=8L,
        optimizer_maxit=1L,
        optimizer_gradient_tolerance=1e6
    )
)
sparse_diagnostics <- fit_diagnostics(sparse)
diagnostic_fit <- sparse
diagnostic_fit$converged <- FALSE
diagnostic_fit$optimizer$convergence <- 1L
diagnostic_fit$optimizer$message <- 'test nonconvergence'
diagnostic_fit$optimizer$gradient <- rep.int(0, length(diagnostic_fit$sp))
diagnostic_fit$optimizer$gradient[[length(diagnostic_fit$sp)]] <- -0.1
simplification_report <- suggest_simplifications(diagnostic_fit)
simplification_candidates <- as.data.frame(simplification_report)
report_text <- paste(capture.output(print(simplification_report)), collapse='\n')
block_simplification_report <- suggest_simplifications(block)
native_simplification_report <- suggest_simplifications(fit)
stopifnot(
    inherits(block, 'cdrgam_distributional_block'),
    isTRUE(block$converged),
    identical(block$cdrgam$parameter_names, c('location', 'scale')),
    max(abs(unname(stats::coef(block)) - unname(stats::coef(fit)))) < 2e-4,
    max(abs(unname(stats::vcov(block)) - unname(stats::vcov(fit)))) < 2e-4,
    abs(as.numeric(stats::logLik(block)) - as.numeric(stats::logLik(fit))) <
        5e-3,
    abs(stats::deviance(block) - stats::deviance(fit)) < 1e-4,
    inherits(sparse, 'cdrgam_distributional_sparse'),
    isTRUE(sparse$converged),
    isTRUE(sparse_diagnostics$converged),
    identical(sparse_diagnostics$code, 0L),
    is.finite(sparse_diagnostics$gradient_norm),
    inherits(simplification_report, 'cdrgam_simplification_report'),
    inherits(block_simplification_report, 'cdrgam_simplification_report'),
    inherits(native_simplification_report, 'cdrgam_simplification_report'),
    nrow(simplification_candidates) >= 1L,
    any(simplification_candidates$parameter == 'scale'),
    all(c(
        'action', 'automatable', 'patch_id', 'evidence_score', 'df_loss',
        'coefficient_loss', 'terms_touched', 'impact_fraction', 'score'
    ) %in% names(simplification_candidates)),
    identical(simplification_report$conservatism, 1),
    length(simplification_report$patches) >= 1L,
    all(vapply(simplification_report$patches, function(patch) {
        identical(patch$operation, 'replace_formula') &&
            is.character(patch$before) && is.character(patch$after) &&
            !identical(patch$before, patch$after)
    }, logical(1))),
    any(grepl('outer derivative', simplification_candidates$evidence, fixed=TRUE)),
    grepl('Recommendations are diagnostics', report_text, fixed=TRUE),
    identical(
        sparse$optimizer$optimizer_state$optimizer,
        'safeguarded_outer_bfgs'
    ),
    identical(sparse$sparse$control$optimizer_trust_radius, 2),
    sparse$sparse$control$cores >= 1L,
    sparse$sparse$control$inner_blas_threads ==
        sparse$sparse$control$cores,
    sparse$sparse$control$gradient_workers *
        sparse$sparse$control$gradient_blas_threads <=
        sparse$sparse$control$cores,
    sparse$distributional$score_evaluations <=
        sparse$distributional$evaluations,
    identical(sparse$sparse$control$gradient_worker_source, 'automatic'),
    identical(hybrid_sparse$sparse$control$gradient, 'hybrid'),
    hybrid_sparse$distributional$stochastic_score_evaluations > 0L,
    hybrid_sparse$distributional$score_evaluations > 0L,
    identical(
        hybrid_sparse$distributional$stochastic_score_plan$method,
        'stochastic matrix-free'
    ),
    any(vapply(sparse_progress, function(record) {
        identical(record$event, 'outer exact score complete') &&
            is.finite(suppressWarnings(as.numeric(record$criterion)))
    }, logical(1))),
    any(vapply(hybrid_progress, function(record) {
        identical(record$event, 'outer stochastic score complete') &&
            is.finite(suppressWarnings(as.numeric(record$criterion)))
    }, logical(1))),
    max(abs(unname(stats::coef(sparse)) - unname(stats::coef(block)))) < 2e-4,
    abs(as.numeric(stats::logLik(sparse)) - as.numeric(stats::logLik(block))) <
        5e-3
)

training_link <- predict(fit, type='link')
training_response <- predict(fit, type='response')
stream_data <- list(impulses=impulses, responses=responses['time'])
stream_link <- predict(fit, newdata=stream_data, type='link')
stream_response <- predict(fit, newdata=stream_data, type='response')
block_link <- predict(block, newdata=stream_data, type='link')
block_response <- predict(block, newdata=stream_data, type='response')
sparse_response <- predict(sparse, newdata=stream_data, type='response')
stopifnot(
    identical(dim(training_link), c(n_responses, 2L)),
    identical(dim(training_response), c(n_responses, 2L)),
    max(abs(training_link - stream_link)) < 1e-9,
    max(abs(training_response - stream_response)) < 1e-9,
    max(abs(block_link - stream_link)) < 1e-3,
    max(abs(block_response - stream_response)) < 1e-3,
    max(abs(sparse_response - block_response)) < 1e-3,
    all(stream_response[, 2L] > 0)
)

with_se <- predict(fit, newdata=stream_data, type='response', se.fit=TRUE)
stopifnot(
    identical(dim(with_se$fit), c(n_responses, 2L)),
    identical(dim(with_se$se.fit), c(n_responses, 2L)),
    all(is.finite(with_se$se.fit)),
    all(with_se$se.fit >= 0)
)
block_with_se <- predict(
    block, newdata=stream_data, type='response', se.fit=TRUE
)
sparse_with_se <- predict(
    sparse, newdata=stream_data, type='response', se.fit=TRUE
)
stopifnot(
    max(abs(block_with_se$fit - with_se$fit)) < 1e-3,
    max(abs(block_with_se$se.fit - with_se$se.fit)) < 1e-3,
    max(abs(sparse_with_se$fit - block_with_se$fit)) < 1e-3,
    max(abs(sparse_with_se$se.fit - block_with_se$se.fit)) < 1e-3
)
# Blocked standard errors match a single block, and the components derive the
# response scale from the link scale without changing the result.
sparse_blocked <- predict(
    sparse, newdata=stream_data, type='response', se.fit=TRUE, se_chunk_size=7L
)
sparse_components <- predict_components(sparse, stream_data)
stopifnot(
    max(abs(sparse_blocked$se.fit - sparse_with_se$se.fit)) < 1e-12,
    max(abs(sparse_components$response_parameters - sparse_with_se$fit)) < 1e-12,
    max(abs(sparse_components$response_parameter_se - sparse_with_se$se.fit)) <
        1e-12
)

exported_specification <- as_mgcv_spec(
    design,
    family=mgcv::gaulss(),
    method='REML'
)
reference <- do.call(mgcv::gam, exported_specification)
stopifnot(
    max(abs(stats::coef(fit) - stats::coef(reference))) < 1e-9,
    max(abs(stats::vcov(fit) - stats::vcov(reference))) < 1e-9,
    all(vapply(
        formula(fit, type='mgcv'),
        function(value) !grepl(
            'cdr_term_|bs = "cdr"',
            paste(deparse(value), collapse='')
        ),
        logical(1)
    ))
)

location_irf <- estimate_irf(
    fit, term='location:location_signal', n=11
)
scale_irf <- estimate_irf(fit, term='scale:scale_signal', n=11)
block_location_irf <- estimate_irf(
    block, term='location:location_signal', n=11
)
block_scale_irf <- estimate_irf(
    block, term='scale:scale_signal', n=11
)
sparse_location_irf <- estimate_irf(
    sparse, term='location:location_signal', n=11
)
sparse_scale_irf <- estimate_irf(
    sparse, term='scale:scale_signal', n=11
)
stopifnot(
    nrow(location_irf) == 11L,
    nrow(scale_irf) == 11L,
    all(is.finite(location_irf$estimate)),
    all(is.finite(scale_irf$estimate)),
    max(abs(block_location_irf$estimate - location_irf$estimate)) < 2e-4,
    max(abs(block_scale_irf$estimate - scale_irf$estimate)) < 2e-4,
    max(abs(sparse_location_irf$estimate - block_location_irf$estimate)) <
        2e-4,
    max(abs(sparse_scale_irf$estimate - block_scale_irf$estimate)) < 2e-4
)

fit_summary <- summary(fit)
block_summary <- summary(block)
sparse_summary <- summary(sparse)
sparse_summary_text <- paste(capture.output(print(sparse_summary)), collapse='\n')
stopifnot(
    inherits(fit_summary, 'summary.cdrgam'),
    is.null(fit_summary$r.sq),
    is.null(block_summary$r.sq),
    is.null(sparse_summary$r.sq),
    abs(block_summary$deviance - fit$deviance) < 1e-4,
    abs(sparse_summary$deviance - fit$deviance) < 1e-4,
    abs(block_summary$null.deviance - fit$null.deviance) < 1e-3,
    abs(sparse_summary$null.deviance - fit$null.deviance) < 1e-3,
    abs(block_summary$dev.expl - fit_summary$dev.expl) < 1e-4,
    abs(sparse_summary$dev.expl - fit_summary$dev.expl) < 1e-4,
    all(block_summary$s.test == 'Wood (2013)'),
    all(sparse_summary$s.test == 'Wood (2013)'),
    max(abs(block_summary$s.table[, 'p-value'] -
        fit_summary$s.table[, 'p-value'])) < 1e-3,
    max(abs(block_summary$s.table[, 'Ref.df'] -
        fit_summary$s.table[, 'Ref.df'])) < 1e-2,
    grepl('likelihood Hessian', summary(local({
        legacy <- block
        legacy$distributional$likelihood_hessian <- NULL
        legacy
    }))$s.test[[1L]], fixed=TRUE),
    identical(rownames(sparse_summary$s.table), rownames(fit_summary$s.table)),
    identical(
        names(fit_summary$formula_strings$raw),
        c('location', 'scale')
    ),
    identical(names(sparse_summary$formulas), c('raw', 'mgcv')),
    grepl('mgcv formula:', sparse_summary_text, fixed=TRUE),
    !grepl('Normalized formula:', sparse_summary_text, fixed=TRUE),
    !grepl('Effective formula:', sparse_summary_text, fixed=TRUE),
    identical(
        rownames(fit_summary$s.table),
        c('location:location_signal', 'scale:scale_signal')
    ),
    identical(rownames(block_summary$s.table), rownames(fit_summary$s.table)),
    identical(
        rownames(block_summary$p.table),
        c('location:(Intercept)', 'scale:(Intercept)')
    )
)

smooth_formulas <- list(
    location=response ~ stats::offset(location_offset) +
        s(time, k=5) +
        irf(location_signal, window=c(0, 1.5), k_l=6) - irf(1),
    scale=~ stats::offset(scale_offset) + s(time, k=5) +
        irf(scale_signal, window=c(0, 1.5), k_l=6) - irf(1)
)
responses$location_offset <- seq(-0.1, 0.1, length.out=n_responses)
responses$scale_offset <- seq(0.05, -0.05, length.out=n_responses)
smooth_design <- prepare_cdrgam(rescale_predictors=FALSE,
    center_predictors=FALSE,
    smooth_formulas,
    impulses,
    responses,
    history='ragged',
    chunk_size=47,
    quiet=TRUE
)
smooth_native <- cdrgam.fit(
    smooth_design,
    family='gaulss',
    backend='mgcv',
    engine='gam',
    method='REML'
)
smooth_block <- cdrgam.fit(
    smooth_design,
    family='gaulss',
    backend='block',
    method='REML'
)
smooth_sparse <- cdrgam.fit(
    smooth_design,
    family='gaulss',
    backend='sparse',
    method='REML'
)
smooth_streams <- list(
    impulses=impulses,
    responses=responses[c('time', 'location_offset', 'scale_offset')]
)
smooth_block_se <- predict(
    smooth_block, smooth_streams, type='response', se.fit=TRUE
)$se.fit
smooth_native_se <- predict(
    smooth_native, smooth_streams, type='response', se.fit=TRUE
)$se.fit
smooth_sparse_prediction <- predict(
    smooth_sparse, smooth_streams, type='response', se.fit=TRUE
)
stopifnot(
    isTRUE(smooth_block$converged),
    max(abs(
        unname(stats::coef(smooth_block)) -
            unname(stats::coef(smooth_native))
    )) < 6e-3,
    max(abs(
        unname(stats::vcov(smooth_block)) -
            unname(stats::vcov(smooth_native))
    )) < 5e-2,
    max(abs(
        predict(smooth_block, smooth_streams, type='response') -
            predict(smooth_native, smooth_streams, type='response')
    )) < 6e-3,
    max(abs(smooth_block_se - smooth_native_se)) < 6e-3,
    abs(
        as.numeric(stats::logLik(smooth_block)) -
            as.numeric(stats::logLik(smooth_native))
    ) < 2e-3,
    isTRUE(smooth_sparse$converged),
    max(abs(
        smooth_sparse_prediction$fit -
            predict(smooth_block, smooth_streams, type='response')
    )) < 6e-3,
    max(abs(smooth_sparse_prediction$se.fit - smooth_block_se)) < 6e-3,
    identical(
        rownames(summary(smooth_block)$s.table),
        c(
            'location:s(time)', 'location:location_signal',
            'scale:s(time)', 'scale:scale_signal'
        )
    )
)

expect_error <- function(expression, pattern) {
    message <- tryCatch(
        {
            force(expression)
            NA_character_
        },
        error=function(error) conditionMessage(error)
    )
    stopifnot(!is.na(message), grepl(pattern, message, fixed=TRUE))
}
expect_error(
    prepare_cdrgam(rescale_predictors=FALSE,
        center_predictors=FALSE,
        list(mean=formulas$location, scale=formulas$scale),
        impulses,
        responses,
        quiet=TRUE
    ),
    'requires formulas named location and scale'
)
expect_error(
    cdrgam.fit(design, family='gaussian', engine='gam'),
    'requires family="gaulss"'
)
scaled_design <- prepare_cdrgam(
    center_predictors=FALSE,
    formulas,
    impulses,
    responses,
    rescale_predictors=TRUE,
    history='ragged',
    chunk_size=47,
    quiet=TRUE
)
scaled_native <- cdrgam.fit(
    scaled_design,
    family='gaulss',
    backend='mgcv',
    engine='gam',
    method='REML'
)
scaled_sparse <- cdrgam.fit(
    scaled_design,
    family='gaulss',
    backend='sparse',
    method='REML'
)
scaled_native_prediction <- predict(
    scaled_native, newdata=stream_data, type='response'
)
scaled_sparse_prediction <- predict(
    scaled_sparse, newdata=stream_data, type='response'
)
stopifnot(
    isTRUE(scaled_design$configuration$rescale_predictors),
    all(vapply(
        scaled_design$parameters,
        function(parameter) isTRUE(parameter$scaling$enabled),
        logical(1)
    )),
    max(abs(scaled_native_prediction - stream_response)) < 2e-2,
    max(abs(scaled_sparse_prediction - scaled_native_prediction)) < 2e-2,
    max(abs(
        estimate_irf(
            scaled_sparse, term='location:location_signal', n=11
        )$estimate - location_irf$estimate
    )) < 2e-4
)
expect_error(
    cdrgam.fit(
        design,
        family='gaulss',
        backend='mgcv',
        weights=rep(c(1, 2), length.out=n_responses)
    ),
    'does not support non-unit prior weights'
)

cat('Native distributional regression checks passed.\n')

# A small rescaled location-scale fit whose inner gradient settles just above
# the absolute tolerance must still count as converged once its line search
# can no longer change the objective; otherwise the dense optimizer ends at an
# "invalid" fit that it had accepted moments earlier.
stalled <- simulate_cdr(
    list(x=function(lag) exp(-2 * lag)), n_impulses=80, n_responses=100,
    duration=12, window=1.5, noise_sd=0.5, seed=731
)
stalled_responses <- stalled$responses
stalled_responses$row_id <- seq_len(nrow(stalled_responses))
stalled_impulses <- stalled$impulses
for (column in c('document', 'sentence', 'position')) {
    values <- switch(column,
        document=function(n) rep(c('a', 'b'), length.out=n),
        sentence=function(n) rep(c(1L, 2L), each=2L, length.out=n),
        position=function(n) rep(1:3, length.out=n)
    )
    stalled_impulses[[column]] <- values(nrow(stalled_impulses))
    stalled_responses[[column]] <- values(nrow(stalled_responses))
}
stalled_responses <- stalled_responses[
    stalled_responses$row_id > 60 & stalled_responses$row_id <= 90,
]
stalled_responses$item_id <- interaction(
    stalled_responses$document, stalled_responses$sentence,
    stalled_responses$position, drop=TRUE
)
stalled_design <- prepare_cdrgam(
    list(
        location=response ~ s(item_id, bs='re') + irf(x) - irf(1),
        scale=~ irf(x) - irf(1)
    ),
    stalled_impulses, stalled_responses, window=c(0, 1.5),
    knots_l=c(0, 0.1, 0.3, 0.8, 1.5), k_l=5L, bs_l='cr',
    rescale_predictors=TRUE, quiet=TRUE
)
stalled_fit <- cdrgam.fit(stalled_design, family='gaulss', backend='block',
    method='REML')
stopifnot(isTRUE(stalled_fit$converged), is.finite(stalled_fit$reml))
