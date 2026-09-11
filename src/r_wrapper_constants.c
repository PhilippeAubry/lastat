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
#include "mathematics.h"
#include "random.h"
#include "stopping_criteria.h"
#include "sampling.h"


#define C_NumberOfConstants    13

/* Called from R as:
       .Call("R_GetConstants")
   Returns a named integer vector with the current values of the
   constants exposed to R.
   Called once, from .onLoad, when the package is loaded. */

SEXP R_GetConstants(void)
{
    SEXP result;
    SEXP names;

    result = PROTECT(Rf_allocVector(INTSXP, C_NumberOfConstants));
    INTEGER(result)[0] = C_SumOfAbsoluteErrors;
    INTEGER(result)[1] = C_SquareDistanceJeffreysMatusita;
    INTEGER(result)[2] = C_MaxCriterion;
    INTEGER(result)[3] = C_RNG_Default;
    INTEGER(result)[4] = C_RNG_MRG32k3a;
    INTEGER(result)[5] = C_QuadraticSolver;
    INTEGER(result)[6] = C_ClosedForm;
    INTEGER(result)[7] = C_RootFindingAlgorithm;
    INTEGER(result)[8] = C_FinitePopulationFramework;
    INTEGER(result)[9] = C_SuperpopulationFramework;
    INTEGER(result)[10] = C_IID;
    INTEGER(result)[11] = C_SRSWR;
    INTEGER(result)[12] = C_SRSWOR;


    names = PROTECT(Rf_allocVector(STRSXP, C_NumberOfConstants));
    SET_STRING_ELT(names, 0, Rf_mkChar("criterion.sae"));
    SET_STRING_ELT(names, 1, Rf_mkChar("criterion.jm"));
    SET_STRING_ELT(names, 2, Rf_mkChar("criterion.max"));
    SET_STRING_ELT(names, 3, Rf_mkChar("rng.default"));
    SET_STRING_ELT(names, 4, Rf_mkChar("rng.mrg32k3a"));
    SET_STRING_ELT(names, 5, Rf_mkChar("computation.quadratic_solver"));
    SET_STRING_ELT(names, 6, Rf_mkChar("computation.closed_form"));
    SET_STRING_ELT(names, 7, Rf_mkChar("computation.root_finding_algorithm"));
    SET_STRING_ELT(names, 8, Rf_mkChar("sampling.framework.finite"));
    SET_STRING_ELT(names, 9, Rf_mkChar("sampling.framework.superpop"));
    SET_STRING_ELT(names, 10, Rf_mkChar("sampling.method.iid"));
    SET_STRING_ELT(names, 11, Rf_mkChar("sampling.method.srswr"));
    SET_STRING_ELT(names, 12, Rf_mkChar("sampling.method.srswor"));

    Rf_setAttrib(result, R_NamesSymbol, names);

    UNPROTECT(2);
    return result;
}