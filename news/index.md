# Changelog

## cdrgam 0.6.8

- The improvement bound of each negative-curvature direction that lies
  along one smoothing parameter is measured: the larger decrease of the
  criterion when that parameter alone moves to either end of its log
  range. The previous bound extrapolated a quadratic model across the
  whole range, which overstated it because the criterion levels off
  there. It costs two criterion evaluations per direction, applies to
  Gaussian, generalized, and gaulss fits, and is disabled with
  `sparse_control$direction_endpoints = FALSE`. Directions with a small
  measured bound are reported as `flat_outer_directions` notes. On eight
  Dundee gaulss fits that had warnings, every such direction measured as
  flat (largest decrease 0.06), and four fits that had warned ended
  without one. Gaulss curvature records now keep the outer gradient.
- The exact gaulss outer Hessian uses less memory. The dense traces keep
  one copy of each product instead of two, the likelihood-direction and
  blocked-trace workers are sized from measured memory, and each
  likelihood-direction worker handles one direction at a time. On a
  system with 2,522 coefficients and 96 smoothing parameters, the peak
  fell from 32 GB to 23 GB with dense traces and from 33 GB to 30 GB
  with blocked traces, and the Hessian took 347 s instead of 538 s and
  608 s instead of 1,099 s, with identical values. With 5,042
  coefficients and 192 smoothing parameters, the old dense traces alone
  needed 78 GB, and the Hessian peaked at 145 GB.
- `outer_hessian = "auto"` now estimates the least memory the Hessian
  needs, including the likelihood-direction matrices it holds, and
  computes it when that fits in three quarters of the available memory.
  The old estimate, 15 GB for the 145 GB Hessian above, omitted those
  matrices and the dense traces, so large fits ran out of memory.

## cdrgam 0.6.7

- The gaulss REML criterion uses the expected information in its Laplace
  term by default. `sparse_control$laplace_hessian = "observed"`
  restores the observed information, as in mgcv and earlier releases. On
  Dundee reading-time models where penalty-supported terms made the
  observed Hessian nearly singular (condition number about 2e10), six
  fits that ended with outer scores of 2e3 to 1.4e6 converged with
  scores of 0.07 to 2.8 under the expected form, and validation
  log-likelihood rose in each. Mean predictions and training deviance
  were essentially unchanged. The coefficient estimates at given
  smoothing parameters, their sensitivities, and effective degrees of
  freedom still use the observed Hessian. Checkpoints from earlier
  releases resume only with `laplace_hessian = "observed"`.

## cdrgam 0.6.6

- Forked workers run a minor garbage collection after each task. A
  forked worker inherits its parent’s collection threshold, which R
  raises after the parent allocates heavily, so the workers that form
  the likelihood derivatives of a second exact gaulss outer Hessian kept
  the garbage of several tasks each. On a system with 2,522 coefficients
  and 96 smoothing parameters, the job’s peak memory during those
  derivatives was 32 GB for the first Hessian of a fit and 104 GB for
  the second; it is now 28 GB and 36 GB. The Newton refinement computes
  up to ten such Hessians, so larger fits ran out of memory at 64 GB.

## cdrgam 0.6.5

- The gaulss Newton refinement at the end of a fit takes up to ten
  safeguarded Newton steps on the exact outer Hessian, recomputing it
  after each accepted step, and follows a direction of negative
  curvature when the Hessian is indefinite. Before, it took one step and
  only when the Hessian was positive definite, so a fit that stopped
  near a saddle point stayed there.

- Forked workers that form the likelihood derivatives of the exact
  gaulss outer Hessian, and the workers of its blocked trace path, use
  one BLAS thread each. With the parent’s BLAS threads, the workers
  oversubscribed the cores: on a system with 1,402 coefficients and 52
  smoothing parameters, the likelihood derivatives took 235 s on 8 cores
  and now take 20 s.

## cdrgam 0.6.4

- Sparse gaulss factorizations call CHOLMOD directly instead of through
  [`Matrix::Cholesky`](https://rdrr.io/pkg/Matrix/man/Cholesky-methods.html)
  and `Matrix::update`. In Matrix 1.7-6 to 1.7-8, those functions do not
  free the partial factor when they stop on a matrix that is not
  positive definite. The gaulss damping ladder fails such attempts
  routinely, so a fit grew by one to five gigabytes per inner solve and
  ran out of memory at 160 to 270 GB. A failed attempt now frees its
  factor.

- The gaulss Newton step keeps the supernodal type of the factor it
  reuses and lets CHOLMOD choose the type of a new factor. On the nearly
  dense gaulss systems, a supernodal factorization takes about a tenth
  of the time of a simplicial one, and inner iterations take about a
  third as long.

- Parallel gaulss moment passes measure the private memory of their
  forked workers and plan the number of workers from that measurement.
  Before, each worker was charged the parent’s whole resident memory,
  which limited a fit with an 18 GB parent to two workers in a 128 GB
  job.

## cdrgam 0.6.3

- A sparse gaulss inner solve that ends where the joint Hessian needs
  damping to factor steps once along its most negative eigenvector and
  resumes. If the Hessian still needs damping, the solve reports an
  indefinite Hessian instead of convergence. Before, the criterion used
  the damped log-determinant, which could shift it by several hundred.

- When a warm-started inner solve fails, the smoothing-parameter
  optimizer retries from the best evaluation’s solution before the
  default start, and reports the number of such retries next to the
  cold-start fallbacks.

- When the previous evaluation was not the best one so far, the inner
  solve also starts from the best evaluation’s solution and keeps the
  lower penalized objective. Before, the criterion could move to a worse
  inner minimum only because the previous evaluation had reached it.
  Fits report the number of comparisons and replacements as
  `best_comparisons` and `best_switches`.

- The inner solve reports its Newton decrement, smallest accepted step
  size, and final damping.

## cdrgam 0.6.2

- A sparse fit’s checkpoint no longer records the number of parallel
  gradient workers, and checkpoints that do record it resume with any
  count. Before, a fit resumed on a job that chose a different count
  from its memory and cores was rejected as written for a different
  model.

- A checkpoint written for a different model raises an error of class
  `cdrgam_checkpoint_mismatch`, with the differing signature fields in
  `fields`, so callers that use a checkpoint only as a warm start can
  fit from the beginning instead.

## cdrgam 0.6.1

- A smoothing-parameter optimizer that can no longer measure progress,
  at the criterion’s precision floor or after its trust radius
  collapses, reports convergence when the analytic Hessian bounds the
  remaining improvement below max(0.1, relative tolerance times the
  criterion). Along flat directions the bound is the unresolved gradient
  times the widest parameter range. Before, such fits were reported as
  nonconverged even when the remaining improvement was about 10^-8 of
  the criterion.

- [`fit_diagnostics()`](https://climblab.org/cdrgam/reference/fit_diagnostics.md)
  no longer reports `optimizer_stopped_short` for negative-curvature
  directions along which the criterion could fall by at most that
  threshold across the log smoothing-parameter range. It reports them in
  a `flat_outer_directions` note: those smoothing parameters are weakly
  identified. `hessian_negative_directions` records each direction’s
  `gradient` and `improvement_bound`. Before, eigenvalues of about
  -5e-10 were reported as a stop before the optimum.

## cdrgam 0.6.0

- The exact outer Hessian of a sparse `gaulss` fit computes its traces
  on a CUDA GPU when the suggested torch package sees one and the traces
  do not fit in memory as dense matrices. The option `cdrgam.device`
  selects `"auto"` (the default), `"cpu"`, or `"cuda"`. At 7,002
  coefficients the dense CPU traces took 93 s and the GPU traces about
  450 s, so the GPU replaces only the slower blocked CPU path. The
  Hessian records the seconds spent in each stage in
  `outer_curvature$timings`.

- [`irf()`](https://climblab.org/cdrgam/reference/irf.md),
  [`prepare_cdrgam()`](https://climblab.org/cdrgam/reference/prepare_cdrgam.md)
  and [`cdrgam()`](https://climblab.org/cdrgam/reference/cdrgam.md)
  accept `max_events`, which links only the most recent impulses of each
  response’s window, counting one at the response time. A model-level
  value is inherited by every IRF, including the implicit `irf(1)`, and
  prediction relinks new data with the stored cap. Without a cap, a
  linear IRF sums every impulse in its window, so a series with many
  impulses per window, such as fast self-paced reading, can receive
  predictions far from its training range.

- A sparse `gaulss` fit takes one Newton step with the exact outer
  Hessian after the outer optimizer stops, halving it until the -2 LAML
  criterion decreases and keeping it only then;
  `outer_curvature$newton_polish` records the result. The relative stop
  rule could end a fit in a flat valley, where a Newton step was
  predicted to lower the criterion by 0.25.

- [`fit_diagnostics()`](https://climblab.org/cdrgam/reference/fit_diagnostics.md)
  reports `optimizer_stopped_short` from the predicted Newton decrease
  only when it exceeds 0.1 and the optimizer’s relative stop tolerance
  times the criterion. The fixed 0.1 was stricter than the stop rule for
  criteria above 100,000 at the default tolerance.

- Preparing a formula warns when a tensor IRF lacks a lower-order term
  that its centering assumes. Smooth non-lag marginals are centered, so
  a response-time marginal needs the same IRF with `k_t=NULL`, and a
  smooth predictor marginal needs the IRF without that predictor, such
  as `irf(1)`; without them the stationary response, or the part
  constant in that predictor, is constrained to zero. A model-level
  `k_t` with no stationary copies of its IRFs fitted only time-varying
  deviations, and fitted its training data worse than the stationary
  model.

- Standard errors from
  [`predict()`](https://rdrr.io/r/stats/predict.html) on a sparse
  `gaulss` fit are solved in blocks of `se_chunk_size` rows (default
  2,000). Before, all rows were solved at once, so a dense
  coefficients-by-rows solution had to fit in memory; predicting a
  24,542-coefficient fit on a validation set ran for 25 minutes and
  exceeded 32 GB.
  [`predict_components()`](https://climblab.org/cdrgam/reference/predict_components.md)
  now derives the response-scale estimates and standard errors of a
  sparse `gaulss` fit from the link scale, so it solves once rather than
  twice.

- [`effect_catalog()`](https://climblab.org/cdrgam/reference/effect_catalog.md)
  lists the predictors of each term in a distributional fit. It listed
  none, because these fits store no preparation specification, so effect
  queries that set or referenced a predictor by name held it at its
  training mean and plotted IRFs close to zero.

- A sparse `gaulss` fit computes the exact outer Hessian of its -2 REML
  criterion after the optimizer stops and stores it in
  `fit$distributional$outer_curvature`.
  [`fit_diagnostics()`](https://climblab.org/cdrgam/reference/fit_diagnostics.md)
  now reports whether it is positive definite at the interior smoothing
  parameters, the predicted decrease of a Newton step, and directions of
  negative curvature, as for Gaussian sparse fits; these were missing
  before. The `sparse_control` option `outer_hessian` (`"auto"`,
  `"always"`, `"never"`) controls it; `"auto"` skips it when it would
  need more than half of the available memory.

- [`summary()`](https://rdrr.io/r/base/summary.html) of a sparse
  distributional fit forms its dense covariance when about four p x p
  matrices fit in half of the available memory. It refused above a fixed
  2e8 elements (about 14,000 coefficients) whatever the memory, which
  failed a 24,542-coefficient `gaulss` fit with 192 GB after it
  converged. An explicit `cdrgam.max_vcov_elements` still sets the
  limit.

- When the observed penalized Hessian of a sparse `gaulss` fit cannot be
  factored or gives no descent direction, the joint inner solver tries a
  modified Newton step before falling back to Fisher scoring. The
  observed scale and location-by-scale curvature is blended toward the
  expected information, with weight 0.5, then 0.25. Large
  smoothing-parameter steps in a full-size fit made the observed Hessian
  indefinite for whole inner solves, which then ran 200 or more Fisher
  iterations. A rejected Newton step’s log line records why the observed
  step and each blended step were refused: not positive definite, a
  non-finite step, or not a descent direction.

- Adjusted p-values from
  [`effect_inference()`](https://climblab.org/cdrgam/reference/effect_inference.md)
  no longer fall to the unadjusted p-value when the statistic is beyond
  every simulated maximum. The simulated tail area was zero there, so a
  single-step max-modulus p-value below about `1 / draws` was reported
  as the unadjusted one. With fewer than 10 simulated exceedances the
  Bonferroni bound is used, and no adjusted p-value exceeds it.

- The joint inner solver for sparse `gaulss` fits no longer stops trying
  Newton steps after three consecutive rejections. Rejections are common
  far from the optimum, so the old rule left cold or large-step solves
  on Fisher scoring alone; the cold start of a full-size fit ran 600
  iterations without converging. Newton steps now pause for 2, 4, 8,
  then at most 16 Fisher iterations before the next attempt.

- Checkpoints of sparse `gaulss` fits resume on another node. Their
  model signature nests numeric summaries inside per-parameter lists,
  which were compared exactly, so rounding differences from another CPU
  or BLAS rejected the checkpoint as belonging to a different model.
  Nested summaries now get the same relative tolerance as top-level
  ones.

- The solver line in summaries of sparse `gaulss` fits names the warm-up
  that ran. It said “matrix-free stochastic warm-up” for every fit with
  hybrid gradients, including those warmed up with extended
  Fellner-Schall updates, the default since that warm-up was added.
  Solver labels and the solver trace also describe the `"joint"` inner
  algorithm as Fisher scoring with Newton steps, which it has used since
  direct Newton steps were added.

- Sparse `gaulss` fits cache their design when 1.25 times its projected
  size fits in a quarter of available memory, instead of a tenth. On the
  full Natural Stories training set (171 subjects, 386,249 responses), a
  nonlinear, nonstationary location-scale model projected 17.5 GB
  against 187 GB available and ran uncached, taking 60 seconds per
  moments pass; a smaller cached model took 3 seconds.

- Sparse `gaulss` fits with a cached design build each moment worker’s
  row-range split once and keep it for later Newton iterations, compute
  the moment gradients from that split, and form linear predictors in
  one product. Previously every iteration cut its rows out of the cached
  design, its column split, and its row groups again. On a 32-subject
  Natural Stories location-scale model with by-subject IRFs, one moments
  pass took 1.5 instead of 1.9 seconds and the fit 1,320 instead of
  1,559 seconds, with the same criterion. The kept splits hold one more
  copy of the cached design while workers are used.

- Cached designs of sparse `gaulss` fits group the rows of their sparse
  columns by column pattern and store each group’s columns as a dense
  block, so weighted cross products multiply group by group with BLAS.
  In grouped designs every row of one subject touches the same
  by-subject IRF columns. Groups are used only when there are at most
  one per 32 rows. On a 32-subject Natural Stories location-scale model
  with by-subject IRFs (57 groups), one moments pass took 2.6 instead of
  4.4 seconds and the fit 2,232 instead of 2,676 seconds, with the same
  criterion. The design cache grew from 364 to 461 MB.

- The extended Fellner-Schall warm-up of sparse `gaulss` fits computes
  the traces of all penalty derivatives in one selected-inverse pass
  instead of one penalty at a time. On a 32-subject Natural Stories
  location-scale model with by-subject IRFs, each update’s ratios took
  14 instead of 25 seconds and the warm-up 1,718 instead of 2,023
  seconds, with the same criterion.

- The exact REML score of sparse `gaulss` fits no longer forms one
  likelihood Hessian direction matrix per smoothing parameter. Each
  direction’s trace against the inverse penalized Hessian is a weighted
  sum over rows of three per-row quadratic forms, computed once per
  score from inverse columns on each row chunk’s support, so all
  directions share one pass over the data. The selected-inverse pass
  then covers only the penalty supports. On a 32-subject Natural Stories
  location-scale model with by-subject IRFs (5,346 coefficients, 26
  smoothing parameters, 4 cores), one exact score fell from about 94 to
  29 seconds and the whole fit from 3,737 to 2,869 seconds, with the
  same criterion and evaluation count. When the shared inverse columns
  would exceed a quarter of available memory, the score uses the
  direction matrices as before.

- When the first inner solve of a sparse `gaulss` fit is rejected, the
  outer optimizer no longer stops with “Initial trust-optimizer
  objective is invalid”. It retries from the best earlier accepted
  point, then from heavier smoothing (log smoothing parameters raised by
  2, 4, and 8, capped at the upper bound), and reports each attempt in
  the solver trace. If no start is accepted, the error lists the
  rejection reason for every attempt.

- The automatic inner algorithm for sparse `gaulss` fits is now
  `"joint"`, which factors the full penalized Hessian, unless the
  estimated Cholesky factor would need more than a quarter of the
  available memory; then it is the matrix-free `"mixed"` algorithm. The
  estimate comes from one symbolic factorization of the Hessian’s
  sparsity pattern at setup and is reported in the solver trace.
  Previously models with 256 or more coefficients always used `"mixed"`.
  On Natural Stories subsets with by-subject IRFs, `"joint"` was about
  1.1 times faster per inner solve at 1,458 coefficients and about 1.5
  times faster at 5,346. Newton steps also reuse the previous factor’s
  symbolic analysis, with a residual check that refactors when the
  Hessian pattern changes.

- Sparse distributional fits stop the outer smoothing-parameter
  optimizer with the convergence test of mgcv’s outer Newton method: the
  largest projected score is at most 5 \* `optimizer_relative_tolerance`
  *\|criterion\| and the last accepted step changed the criterion by at
  most `optimizer_relative_tolerance`* \|criterion\|. The new
  `sparse_control$optimizer_relative_tolerance` defaults to mgcv’s
  `conv.tol`, `1e-6`. The previous default was an absolute score
  tolerance of `2e-3`, which on a criterion near 39,000 kept refining
  for about 90 evaluations that changed the criterion by less than 0.2.
  An eight-subject Natural Stories location-scale model now fits in 48
  instead of 139 outer evaluations. Supplying
  `optimizer_gradient_tolerance` restores an absolute test. Fits under
  the new default select slightly different smoothing parameters, and
  checkpoints written under the old default do not resume.

- Sparse `gaulss` fits with fewer than 256 coefficients, which use the
  `"joint"` inner algorithm, now take direct Newton steps on the
  observed penalized Hessian, including the location-by-scale block,
  after two Fisher-scoring steps. A Hessian that cannot be factored, or
  a step that does not descend, falls back to Fisher scoring. On Natural
  Stories subsets the mean inner solve fell from 20 to 4.6 iterations
  (two subjects) and from 11.7 to 4.1 (32 subjects), with the same
  fitted criterion.

- Sparse `gaulss` fits form their weighted cross products with dense
  BLAS products for design columns that most rows touch, such as
  population IRF terms. This applies to the inner Fisher-scoring
  moments, the final observed Hessian, and the Hessian derivatives in
  the exact smoothing-parameter score. Fitted values are unchanged; on
  Natural Stories subsets a two-subject model fits about 13 times faster
  and a 32-subject model about 4 times faster. The design cache also
  stores a dense copy of those columns, and its memory check counts that
  copy.

## cdrgam 0.5.3

- Printed summaries list why each untested smooth term was not tested,
  such as the memory a random-effect test needs, with the terms that
  share a reason on one line.

## cdrgam 0.5.2

- [`methods_facts()`](https://climblab.org/cdrgam/reference/methods_facts.md)
  cites Wood (2026, *Statistical Science*) for the neighbourhood
  cross-validation criteria `"NCV"` and `"QNCV"`, which it previously
  attributed to Wood (2017).

## cdrgam 0.5.1

- [`summary()`](https://rdrr.io/r/base/summary.html) of a block or
  sparse fit no longer crashes R in a random-effect test that integrates
  out other random terms. The test forms its dense correction only for
  the coefficients coupled to those terms. When that correction would
  exceed a quarter of the available memory, the term’s test status
  reports that it was not computed and how much memory it needs, and the
  other tests are still reported;
  [`test_effect()`](https://climblab.org/cdrgam/reference/test_effect.md)
  stops with the same reason. Whether a large model’s summary includes
  these tests therefore depends on the memory available when it is
  computed.

## cdrgam 0.5.0

- [`methods_facts()`](https://climblab.org/cdrgam/reference/methods_facts.md)
  describes the estimation procedure for a backend, engine, smoothing
  criterion, and family. It resolves the default criterion, such as
  `"fREML"` for `bam()`, and lists the term tests with their reference
  keys.

- Smooth-term tests of sparse fits hold one dense matrix of the tested
  term’s columns at a time, computed in column chunks, instead of about
  sixteen. Grouped deviations of large models no longer exhaust memory.
  `cdrgam.test_chunk_elements` (2.5e7) bounds the chunk size.

- [`AIC()`](https://rdrr.io/r/stats/AIC.html) and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html) of block and sparse fits
  correct the effective degrees of freedom for smoothing-parameter
  uncertainty, as mgcv’s `logLik.gam()` does (Wood, Pya, and Saefken
  2016), and reproduce the native criteria. The correction needs dense
  matrices of the model’s size, one per smoothing parameter, so fits
  with more coefficients than
  `getOption("cdrgam.edf2_max_coefficients", 3000)`, GCV fits, and
  distributional fits give an error with the reason instead of an
  uncorrected value. Gaussian
  [`logLik()`](https://rdrr.io/r/stats/logLik.html) now evaluates the
  likelihood at the maximum-likelihood scale, as mgcv does, rather than
  at the REML estimate.

- [`summary()`](https://rdrr.io/r/base/summary.html) of block, sparse,
  and distributional fits reports `pTerms.table`, mgcv’s per-term Wald
  tests of parametric terms: a factor is tested jointly over its
  coefficients, with an F reference when the scale is estimated.
  [`fit_report()`](https://climblab.org/cdrgam/reference/fit_report.md)
  returns it as `parametric_terms`.

- New
  [`effect_inference()`](https://climblab.org/cdrgam/reference/effect_inference.md)
  estimates, interval-estimates, and tests summary statistics of one or
  more fitted effects on one joint distribution of their coefficients.
  Linear estimands, given as weights or a matrix, get exact Wald
  inference; function estimands, such as peak lags, use coefficient
  simulation or, optionally, the delta method. Results include
  simultaneous intervals and max-modulus adjusted p-values across the
  call’s estimands, and a joint Wald test. The new
  [`simultaneous_critical_value()`](https://climblab.org/cdrgam/reference/simultaneous_critical_value.md)
  gives the same max-modulus critical value from a covariance matrix or
  from posterior draws, per group.

- `test_effect(method = "wood")` tests whole functionals as
  [`summary()`](https://rdrr.io/r/base/summary.html) tests smooth terms.
  It uses Wood’s (2013) statistic over every coefficient the functional
  uses, with their summed edf1 as the reference rank, so a
  `composition = "total"` effect or a conditional group effect is tested
  as one function. A grouped deviation is tested over all levels with
  the random-effect test. A test of a single term reproduces its row of
  the smooth table on native, block, and sparse fits. Requests the test
  cannot serve, such as one level of a fully penalized term, fail
  instead of falling back. It is the default; the grid Wald test is used
  when `method = "wald"` is given or when `axes`, `reference`, or
  `points` define a grid without a method. Results gain `method`,
  `residual_df`, and `coefficients` columns.

- [`summary()`](https://rdrr.io/r/base/summary.html) of block, sparse,
  and distributional fits tests each smooth term with Wood’s (2013)
  statistic and edf1 as its reference rank, as
  [`mgcv::summary.gam()`](https://rdrr.io/pkg/mgcv/man/summary.gam.html)
  does. Fully penalized terms, such as random effects and grouped IRF
  deviations, get mgcv’s random-effect test (Wood 2013b) instead of
  being left untested, with other random effects integrated out. Block
  and sparse fits reproduce the native `mgcv` smooth table. The
  random-effect test uses sparse factorizations and solves only for the
  tested coefficients, so it does not form dense whole-model matrices.
  These tests previously used a full-rank Wald statistic referred to the
  edf, which tends to give smaller p-values; that fallback is removed.
  When a test cannot be computed, its `s.test` entry gives the reason:
  for example, distributional fits do not yet test fully penalized
  terms, and distributional fits saved without the stored likelihood
  Hessian must be refitted.

- `estimate_effect(covariance = TRUE)` returns the joint covariance of
  the result’s rows as attribute `covariance`, one row and column per
  result row. Rows of different terms or groups are covariant when they
  share coefficients. Simultaneous bands and other joint inferences can
  use it instead of one evaluation per point.

- `composition = "total"` again adds a term’s hierarchy in fits where
  boundary reduction removed whole terms, such as zero-variance
  by-subject deviations. Their term specifications were no longer
  aligned with the fitted terms, so totals silently equaled the term
  alone. Fits now drop the removed terms’ specifications, and fits saved
  earlier are aligned by predictors and grouping factor when effects are
  computed.

- [`sample_effect_coefficients()`](https://climblab.org/cdrgam/reference/sample_effect_coefficients.md)
  draws coefficients once for selected terms, and
  `simulate_effect(coefficients=)` evaluates on those draws, so
  simulations from separate calls are joint.

- [`estimate_effect()`](https://climblab.org/cdrgam/reference/estimate_effect.md),
  [`simulate_effect()`](https://climblab.org/cdrgam/reference/simulate_effect.md),
  and
  [`test_effect()`](https://climblab.org/cdrgam/reference/test_effect.md)
  accept `points`, a data frame of evaluation points whose columns pair
  values of the axes they name, one result row per point. Use it to
  evaluate along a path through the axes, such as each predictor value
  at its own peak lag, without evaluating the crossed grid.

## cdrgam 0.4.0

- New
  [`simulate_effect()`](https://climblab.org/cdrgam/reference/simulate_effect.md)
  draws coefficient vectors from the approximate posterior and evaluates
  the same functionals as
  [`estimate_effect()`](https://climblab.org/cdrgam/reference/estimate_effect.md)
  for each draw. Use it for uncertainty in nonlinear summaries of an
  effect, such as the lag at which a response peaks.

## cdrgam 0.3.0

- Sparse Gaussian REML diagnostics report `newton_step_max`, the largest
  coordinate of the Newton step on the log smoothing-parameter scale,
  and `predicted_decrease_floor`, the smallest criterion change the
  practical convergence test treats as resolvable. In a reading-time
  model the largest gradient component was 0.033 against a tolerance of
  1e-4, while the predicted decrease was 1.2e-5 against a floor of
  3.6e-3.

- Boundary reduction treats a smoothing parameter that the outer Hessian
  classifies as an upper or lower boundary like one at the optimizer’s
  box limit: only a score favoring less smoothing, at an upper boundary,
  blocks reduction. Such a parameter is flat along its own direction, so
  the optimizer can stop short of the limit with a score that still
  points past it. In a reading-time model, one penalty of a by-subject
  interaction IRF stopped at log smoothing parameter 24.04 with a score
  of -3.3e-4, three times the gradient tolerance; the fit ended without
  converging, and autosimplification removed the whole term instead of
  the one inactive subspace.

- Chunked cross products assemble each chunk’s design over its nonempty
  columns only, slicing rows from transposed components through their
  column pointers, and place the chunk’s product back at the global
  indices. A chunk touches a few groups, so work proportional to every
  column grew with columns times chunks. On 988 subjects of a
  reading-time model (111,238 coefficients, 354 chunks), accumulation
  fell from 939 to 524 s, with row extraction and assembly falling from
  701 to 229 s and an identical cross product.

- Sparse Gaussian fits log their full named smoothing-parameter vector
  at the end of each optimizer restart and at the final solution, and
  while the criterion improves at most every 15 minutes, so that an
  interrupted run leaves a recent best in its log. The reporter
  previously showed only the first six values.

- Sparse Gaussian setup builds the stored system pattern with one merge
  of the cross product instead of one per penalty, and extracts each
  chunk’s design rows from a transposed copy of every ungrouped sparse
  component, so a chunk no longer scans the whole column-compressed
  matrix. On 200 subjects of a reading-time model with 52 penalties,
  system assembly fell from 145 to 42 s and cross-product accumulation
  from 106 to 97 s, with an identical pattern and identical
  coefficients.

- Automatic sparse gradient selection now measures before choosing
  finite differences. When its estimate favors them, a fit times one
  warm objective evaluation and one exact gradient at the starting point
  and decides from those times. The estimate scaled the first
  evaluation, which includes one-time setup, by a Schur cost ratio that
  assumes an evaluation costs about one core factorization. On 200
  subjects of a reading-time model with 200 subject blocks around a
  580-coefficient core, it predicted 620 s per exact gradient against a
  measured 5 to 10 s, so finite differences were chosen at about 50 to
  100 s per gradient.

- Chunked cross products no longer store the exact zeros of their dense
  blocks. When a chunk held rows of several subjects, the dense block
  stored a zero for every pair of coefficients from different subjects;
  on 20 subjects of a reading-time model that added 389,312 stored
  zeros. These zeros coupled the subject blocks in the stored system
  pattern and caused every Schur factorization to fail.

- The sparse Schur factorization accepts explicit zeros between
  coefficient blocks in the stored system pattern, and its block layout
  is validated against that stored pattern. Previously every Schur
  factorization of a model whose pattern held such zeros failed, and
  each evaluation silently fell back to a full Cholesky factorization
  with a fresh symbolic analysis. On a 111,238-coefficient model this
  made every evaluation far more expensive in memory than the Schur
  path. A fallback from Schur to a full factorization is now reported in
  the fit log.

- Sparse Gaussian fits handle smoothing parameters at which the
  penalized system is not numerically positive definite, as happens when
  penalties on terms with nearly overlapping column spaces approach
  zero. Such a system no longer triggers a fresh full Cholesky
  factorization, which failed in the same way and allocated a second
  factor. The factorization is instead retried with a relative diagonal
  ridge of 1e-12, 1e-10, or 1e-8; the log reports each stabilized
  evaluation, and a fit whose final solution needed a ridge warns that
  terms are likely confounded there. L-BFGS-B now always receives
  cdrgam’s finite-difference gradient, including with one worker, and
  that gradient is not evaluated at a point whose objective has just
  failed. On a 111,238-coefficient model, the first L-BFGS-B step
  reached the smoothing-parameter bounds; one evaluation there failed,
  and about 100 more failed while the gradient was computed around it
  before the job exceeded its memory.

- When a sparse Gaussian factorization fails, the fit log now reports
  the solver’s message and the log smoothing parameters of the failing
  evaluation, so the point can be reproduced outside the fit.

- Memory-limited parallel plans now charge each forked worker the parent
  process’s full resident memory in addition to its own allocations,
  because R’s garbage collector marks every live object and so causes a
  child to copy nearly all inherited pages. A sparse fit also measures
  how far resident memory rises during its first objective evaluation
  and charges each gradient worker at least that much. For a
  111,238-coefficient model, the earlier estimate of about 40 GB per
  worker allowed two finite-difference workers, and the job exceeded a
  256 GB allocation. The sparse fit log reports the selected gradient
  workers and the memory charged to each.

- Chunked cross products now multiply columns that are nonzero in most
  rows of a chunk, such as population IRF terms, as a dense block with
  BLAS, and only the remaining active columns with the sparse product.
  For a 200-subject version of a 126,058-coefficient reading model, one
  10,000-row chunk took 0.48 s instead of 9.7 s, with results equal to
  within 4e-15 relative. This is the dominant cost of forming the
  penalized system for such models.

- The dense location-scale inner fit now counts a stalled line search as
  converged when even its smallest step could not change the objective
  by more than its numerical floor. Its absolute gradient tolerance
  could lie below that floor after predictor rescaling, so small
  rescaled fits ended with “Dense gaulss LAML optimization ended at an
  invalid fit”.

- Sparse backends now add chunked cross products pairwise when forming
  the penalized system and the PIRLS and location-scale information
  matrices. Adding each chunk to a running total rewrote the whole
  accumulated matrix once per chunk; for a 155,698-coefficient model
  with 205 million system nonzeros and 355 chunks, cross-product
  accumulation took about 2.7 hours. On a smaller model with the same
  structure, pairwise accumulation was 7.4 times faster.

- A sparse location-scale fit keeps its optimizer endpoint unless an
  earlier evaluation is lower by more than `1e-9` times the criterion.
  Previously any lower evaluation, including one that differed only by
  inner-solve noise, replaced an endpoint that had met the gradient
  tolerance and marked the fit as nonconverged.

- `rescale_predictors` now defaults to `TRUE` in
  [`prepare_cdrgam()`](https://climblab.org/cdrgam/reference/prepare_cdrgam.md)
  and [`cdrgam()`](https://climblab.org/cdrgam/reference/cdrgam.md), so
  continuous predictors and lag coordinates are divided by their
  training standard deviations unless `rescale_predictors = FALSE`.
  Effect estimates and plots are still reported in native units.
  `center_predictors` already defaulted to `TRUE`.

- The exact phase of sparse location-scale fits now solves inner fits to
  `sparse_control$exact_inner_relative_tolerance` (default the tighter
  of `1e-11` and `inner_relative_tolerance`). At the previous `1e-8`
  relative tolerance, inner-fit error of about 0.002 on a criterion near
  10^6 exceeded the remaining trust-region improvements, so fits stalled
  and were reported as nonconverged.

- The safeguarded trust-region optimizer used by the sparse backends
  starts assessing convergence as soon as three successive rejected
  steps, each no longer than `1e-5` times the largest absolute parameter
  (at least `1e-5`), lose more criterion than the model predicted. When
  the caller supplies a curvature assessment, it certifies the result as
  it did after the radius collapsed; otherwise the optimizer reports
  “converged to criterion precision”. It previously kept shrinking the
  radius until it reported “trust radius became too small”.

- Sparse Gaussian location-scale REML fits warm up with extended
  Fellner-Schall smoothing-parameter updates (Wood and Fasiolo, 2017)
  instead of stochastic scores whenever the hybrid gradient is selected.
  Each update needs one inner fit and penalty traces but no outer score
  or line search, and smoothing parameters still moving toward a limit
  start the exact phase on the search bound, where the projected trust
  region treats them as inactive. `sparse_control$warmup` chooses
  `"efs"`, `"stochastic"`, or `"none"`, and `efs_maxit` limits the
  updates.

- Generalized sparse REML fits now compute an outer Hessian by central
  differences of their exact score after optimization
  (`sparse_control$hessian = "gradient"`, the default; `"none"` skips
  it). It enables the boundary classification and profile bounds, the
  `optimizer_stopped_short` and `indefinite_outer_hessian` diagnostics,
  and unconditional inference for generalized fits, which previously had
  no outer Hessian. The cost is two score evaluations per outer
  parameter.

- The exact generalized GCV gradient now streams batches of inverse
  columns through the same routine as the Gaussian analytic Hessian. It
  previously stored a dense selected inverse over the union of penalty
  supports, whose memory grew with the square of that union.

- [`fit_diagnostics()`](https://climblab.org/cdrgam/reference/fit_diagnostics.md)
  distinguishes an optimizer that stopped short from a genuinely
  indefinite outer Hessian. Negative curvature along a single smoothing
  parameter, or a Newton step that would still lower the -2 REML
  criterion by more than 0.1, is reported as `optimizer_stopped_short`,
  with the parameters in `hessian_negative_directions` and the estimate
  in `predicted_decrease`; the fit warning suggests
  `final_newton = TRUE`. Negative curvature that mixes several smoothing
  parameters is still reported as `indefinite_outer_hessian`.

- Sparse Gaussian REML fits accept `sparse_control$final_newton = TRUE`,
  which refines the smoothing-parameter optimum with safeguarded Newton
  steps using the exact gradient and analytic outer Hessian after the
  outer optimizer stops. It holds boundary smoothing parameters fixed,
  descends along negative curvature, and stops at a positive-definite
  optimum or after `newton_max_steps`. It is on by default; it is
  skipped, and recorded as `skipped_memory`, when the analytic Hessian
  does not fit the automatic memory budget. Set `final_newton = FALSE`
  to keep the outer optimizer’s result.

- The penalty log pseudo-determinant and its derivatives now use a
  stable reparameterization (Wood 2011) within each penalty block.
  Penalties are grouped by scaled size, each group’s range is fixed from
  its unit-normalized sum, and smaller penalties are carried into the
  remaining null space. The previous single eigendecomposition dropped
  the eigenvalues of a penalty more than about 10^14 times smaller than
  another in the same block, which changed the computed rank and made
  the criterion discontinuous.

- Unconditional sparse inference (`unconditional = TRUE` in
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`estimate_effect()`](https://climblab.org/cdrgam/reference/estimate_effect.md),
  and
  [`test_effect()`](https://climblab.org/cdrgam/reference/test_effect.md))
  now stops with an error when the outer Hessian is not positive
  definite after boundary smoothing parameters are excluded. It
  previously inverted an indefinite block whenever the inversion
  succeeded numerically, which could add negative or unbounded
  smoothing-parameter variance to the covariance without warning.

- The sparse condition indicator now measures collinearity rather than
  scale. It is `min_i L_ii^2 / A_ii` over the Cholesky pivots of the
  penalized system `A`, which is one minus the largest squared multiple
  correlation of a coefficient with those eliminated before it. It
  previously squared the ratio of the smallest to the largest pivot, so
  a single very large smoothing parameter could trigger
  `ill_conditioned_penalized_system` with no collinearity present.
  Gaussian REML fits also leave out the coefficients of penalties
  classified as on the boundary, because a very large rank-deficient
  penalty makes its own coefficients nearly dependent;
  `fit$sparse$condition_indicator_full` keeps the value over all
  coefficients. For one 3.5-million-observation fit the reported
  indicator moved from 1.8e-16 to 3.9e-4.

- Saved sparse fits no longer contain a copy of the prepared design. The
  stored expanded `mgcv` formula took its environment from the function
  that built it, which held the design, so
  [`saveRDS()`](https://rdrr.io/r/base/readRDS.html) wrote the full
  design with every fit. For a 3.5-million-observation fit this was 6.1
  of 6.6 GB. The formula now uses the environment of the design’s
  ordinary formula.

- Sparse Gaussian REML fits now separate smoothing parameters on the
  boundary of their range from genuine outer-Hessian problems. A
  parameter is on the boundary when its absolute log value is at least
  `sparse_control$boundary_hessian_log_sp` (default `8`) and its whole
  outer-Hessian row is at most `boundary_curvature_tolerance` (default
  `0.05`). Such parameters are listed in
  `fit$sparse$convergence$hessian_boundary`, excluded from the
  positive-definiteness check and from unconditional covariance, and
  reported as a `boundary_variance_components` note in
  [`fit_diagnostics()`](https://climblab.org/cdrgam/reference/fit_diagnostics.md)
  that does not change `outcome`. Previously they made the Hessian
  indefinite and produced a warning. Flat directions that mix several
  smoothing parameters are still reported as an indefinite Hessian.
  `hessian_min_eigenvalue` now refers to the interior block;
  `hessian_full_min_eigenvalue` keeps the full-matrix value.

- For each smoothing parameter at its upper boundary, a variance
  component estimated as zero, the fit records a profile bound: the
  smallest log smoothing parameter whose -2 REML criterion stays within
  `qchisq(2 * boundary_profile_level - 1, 1)` of the optimum, with the
  other smoothing parameters fixed. With
  `sparse_control$boundary_sensitivity = TRUE`, the fit at the bounds is
  stored, and
  [`estimate_effect()`](https://climblab.org/cdrgam/reference/estimate_effect.md)
  and
  [`test_effect()`](https://climblab.org/cdrgam/reference/test_effect.md)
  accept `boundary = "bound"` to check whether conclusions depend on
  treating those components as zero.

- The sparse backend’s analytic outer Hessian and exact GCV gradient use
  much less memory. They previously kept `A^{-1} S_j` for every
  smoothing parameter at once, which took memory proportional to the
  number of penalized coefficients times the summed penalty supports.
  They now solve for one batch of inverse columns at a time, accumulate
  every trace that uses the batch, and discard it. Batches follow the
  block structure of the penalties, so grouped penalties are split by
  group, and penalties that share a support share one solve. Peak memory
  scales with the number of penalized coefficients times the batch
  width, which is usually `trace_chunk_size` or the size of the largest
  penalty block. `cdrgam.max_analytic_hessian_elements` now counts the
  elements of one batch. The `hessian = "auto"` memory estimate counts
  every array the batched computation allocates, and the analytic
  Hessian is selected when that estimate is at most 75% of available
  memory and leaves at least 1 GiB free. The previous rule allowed at
  most half of available memory.

- `estimate_effect(composition = "total")` now sums the full hierarchy
  of ungrouped terms below the selected term: terms on the same `by`
  covariate whose predictors are a subset of its predictors, with the
  same linear or smooth treatment. Previously only a single-predictor
  smooth term or a time-varying term found a parent, so
  `irf(x, z, k_p = list(NULL, 3))` was returned without `irf(x)`,
  `irf(z)`, or `irf(1)`. The total effect of a linear single-predictor
  term now includes `irf(1)`, as it already did for a smooth one. Under
  `grouping = "conditional"`, the grouped deviations of the hierarchy
  terms are added at the same level.

- [`estimate_effect()`](https://climblab.org/cdrgam/reference/estimate_effect.md)
  gains `reference`, which subtracts the functional at reference axis
  values and carries the joint covariance into the standard errors. A
  reference value of a linear predictor gives the effect of changing
  that predictor at each value of its moderators; a reference value of a
  moderator gives differences between interaction curves. A predictor
  set to `NA` or `"default"` is left at the model default, so the terms
  that involve it drop out of the reference.

- The `deviation` composition is removed. It returned the same values as
  `term`; grouped deviations remain available through `grouping`.

- New
  [`test_effect()`](https://climblab.org/cdrgam/reference/test_effect.md)
  computes joint Wald tests that an
  [`estimate_effect()`](https://climblab.org/cdrgam/reference/estimate_effect.md)
  functional is zero over its grid, using a rank-truncated
  pseudo-inverse.

- The sparse backend now reports exactly collinear IRF terms as rank
  deficient regardless of rounding. Its identifiability check previously
  passed whenever CHOLMOD returned a factor, including after warning
  that the system was not positive definite or when rounding left a
  near-zero positive pivot, so some rank-deficient models were fitted
  without error. A CHOLMOD warning now counts as a failed factorization,
  and a pivot that is a negligible fraction of its diagonal entry, below
  `rank_tol`, is reported as rank deficiency. The ratio does not depend
  on predictor scaling.

- Linear IRF predictors, including binary ones, are now centered by
  default at their means over the training history links. `irf(1)` is
  then the response to an event with average linear predictors, linear
  terms are deviations from it, and removing `irf(1)` removes the
  average-event response. Previously `irf(1)` was the response at zero
  on the coded scale, which for a strictly positive predictor is an
  extrapolation, and the two terms were strongly collinear. New fits of
  existing formulas therefore estimate a different `irf(1)` and
  different lower-order interaction terms; total predicted responses are
  essentially unchanged, except in models that omit `irf(1)` or
  lower-order interaction terms, whose meaning changes. Use
  `center_predictors = FALSE` to restore uncentered predictors, or
  `irf(center = )` per term. Fits made before this change keep their
  uncentered meaning.
  [`effect_catalog()`](https://climblab.org/cdrgam/reference/effect_catalog.md)
  reports the stored centers.

- Solver checkpoints resume when the stored floating-point summaries of
  the model differ from the current ones only by rounding error, as
  happens when a fit resumes on a node with a different CPU or BLAS
  configuration. Structural fields must still match exactly, and the
  mismatch error now names the fields that differ.

- The sparse backend builds `ti()` terms with one random-effect factor
  margin, such as `ti(time, subject, bs=c("cr", "re"))`, as sparse
  per-level blocks. These terms were previously expanded to a dense
  design, which could exhaust memory with many factor levels. The design
  and penalties equal those of
  [`mgcv::ti()`](https://rdrr.io/pkg/mgcv/man/te.html) up to column
  order. Other `ti()` forms still use the dense ordinary design.

## cdrgam 0.2.0

- Establishes the first public development release of the current
  CDR-GAM implementation.
- Provides native, dense block, and sparse fitting backends for
  continuous-time deconvolutional generalized additive models.
- Supports Gaussian, generalized, and Gaussian location-scale models
  with stream-aware prediction, inference, diagnostics, and effect
  estimation.
- Adds bounded-memory history construction, checkpointed optimization,
  and resource-aware parallel execution.
