/*
 * Sparse Cholesky factorization through CHOLMOD, called directly instead of
 * through Matrix::Cholesky and Matrix::update. Those wrappers raise an R
 * error when the matrix is not positive definite before freeing the partial
 * CHOLMOD factor, so each failed attempt leaks the factor's memory (Matrix
 * 1.7-6 to 1.7-8). Here CHOLMOD reports failure through its status, and the
 * factor is freed before returning.
 */
#include <Rinternals.h>
#include <Matrix/Matrix.h>
#include <Matrix/stubs.c>

/*
 * Factors A + shift * I, where A is a dsCMatrix. `supernodal` is TRUE, FALSE,
 * or NA to let CHOLMOD choose. With a previous CHMfactor of a matrix with the
 * same pattern, its ordering, symbolic analysis, and type are reused and the
 * previous factor is left unchanged. Returns the factor as a
 * CHMfactor, or NULL when the matrix is not positive definite.
 */
SEXP cdrgam_cholmod_factor(SEXP matrix, SEXP supernodal, SEXP shift,
                           SEXP previous)
{
    double beta[2] = {asReal(shift), 0.0};
    int super = asLogical(supernodal);
    if (!R_FINITE(beta[0]))
        error("The CHOLMOD diagonal shift must be finite");

    cholmod_common common;
    M_cholmod_start(&common);
    /* Report failures through common.status instead of an R condition,
       which would leave CHOLMOD's allocations unfreed. */
    common.error_handler = NULL;
    common.supernodal = (super == NA_LOGICAL) ? CHOLMOD_AUTO :
        (super ? CHOLMOD_SUPERNODAL : CHOLMOD_SIMPLICIAL);
    common.quick_return_if_not_posdef = 1;
    common.final_asis = 0;
    common.final_ll = 1;
    common.final_pack = 1;
    common.final_monotonic = 1;

    cholmod_sparse matrix_header;
    cholmod_sparse *A = M_sexp_as_cholmod_sparse(
        &matrix_header, matrix, FALSE, FALSE);

    cholmod_factor *L = NULL;
    if (previous != R_NilValue) {
        cholmod_factor previous_header;
        cholmod_factor *P = M_sexp_as_cholmod_factor(
            &previous_header, previous);
        L = M_cholmod_copy_factor(P, &common);
    } else {
        L = M_cholmod_analyze(A, &common);
    }
    if (L == NULL) {
        int status = common.status;
        M_cholmod_finish(&common);
        error("CHOLMOD analysis failed with status %d", status);
    }

    /* Keep the type the analysis or the previous factor chose: converting a
       supernodal factor to simplicial form costs more than refactoring. */
    common.final_super = L->is_super;
    int factored = M_cholmod_factorize_p(A, beta, NULL, 0, L, &common);
    int positive = factored && common.status == CHOLMOD_OK &&
        L->minor == L->n;
    if (!positive) {
        int status = common.status;
        M_cholmod_free_factor(&L, &common);
        M_cholmod_finish(&common);
        if (factored && (status == CHOLMOD_OK ||
                status == CHOLMOD_NOT_POSDEF))
            return R_NilValue;
        error("CHOLMOD factorization failed with status %d", status);
    }

    M_cholmod_finish(&common);
    /* The conversion copies the factor into R memory and frees it. */
    return M_cholmod_factor_as_sexp(L, 1);
}
