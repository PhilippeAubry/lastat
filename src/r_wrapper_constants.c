/*
 * r_wrapper_constants.c
 *
 * Exposes to R the current values of constants defined in the C kernel,
 * so that the R-facing objects (see criterion.R, random.R) always
 * reflect the kernel's actual values rather than a hardcoded copy that
 * could go stale if the kernel's internal numbering changes (e.g. the
 * per-module error code offsets in common.h).
 */

#include <R.h>
#include <Rinternals.h>
#include "stopping_criteria.h"
#include "random.h"

/* Called from R as:
       .Call("R_GetConstants")
   Returns a named integer vector with the current values of the
   constants exposed to R: criterion.sae, criterion.jm, criterion.max,
   rng.default, rng.mrg32k3a. Called once, from .onLoad, when the
   package is loaded. */

SEXP R_GetConstants(void)
{
    SEXP result;
    SEXP names;

    result = PROTECT(Rf_allocVector(INTSXP, 5));
    INTEGER(result)[0] = C_SumOfAbsoluteErrors;
    INTEGER(result)[1] = C_SquareDistanceJeffreysMatusita;
    INTEGER(result)[2] = C_MaxCriterion;
    INTEGER(result)[3] = C_RNG_Default;
    INTEGER(result)[4] = C_RNG_MRG32k3a;

    names = PROTECT(Rf_allocVector(STRSXP, 5));
    SET_STRING_ELT(names, 0, Rf_mkChar("criterion.sae"));
    SET_STRING_ELT(names, 1, Rf_mkChar("criterion.jm"));
    SET_STRING_ELT(names, 2, Rf_mkChar("criterion.max"));
    SET_STRING_ELT(names, 3, Rf_mkChar("rng.default"));
    SET_STRING_ELT(names, 4, Rf_mkChar("rng.mrg32k3a"));
    Rf_setAttrib(result, R_NamesSymbol, names);

    UNPROTECT(2);
    return result;
}
