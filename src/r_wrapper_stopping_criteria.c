/*
 * r_shim_stopping_criteria.c
 *
 * This file is the R-facing interface layer. It converts R objects (SEXP)
 * to and from plain C types, and calls the pure C kernel defined in
 * stopping_criteria.c / stopping_criteria.h. The kernel itself has no
 * knowledge of R.
 */

#include <R.h>
#include <Rinternals.h>
#include "stopping_criteria.h"

/* R-facing wrapper for StoppingCriterion.
   Called from R as:
       .Call("R_StoppingCriterion", x, y, criterion)
   where x and y are numeric vectors of the same length, and criterion
   is an integer scalar matching one of C_SumOfAbsoluteErrors,
   C_SquareDistanceJeffreysMatusita, C_MaxCriterion.

   Returns a numeric scalar. If an error occurred (invalid input, division
   by zero, unknown criterion), an R error is raised via Rf_error(), which
   the pure C kernel itself never calls directly. */

SEXP R_StoppingCriterion(SEXP x, SEXP y, SEXP criterion)
{
    const double* iX;
    const double* iY;
    long          iSize;
    long          iCriterion;
    long          oErrorCode;
    double        result;
    SEXP          out;

    /* Basic type checks on the R side before touching the kernel */
    if (!Rf_isReal(x) || !Rf_isReal(y)) {
        Rf_error("x and y must be numeric vectors");
    }
    if (Rf_length(x) != Rf_length(y)) {
        Rf_error("x and y must have the same length");
    }

    iX = REAL(x);
    iY = REAL(y);
    iSize = (long) Rf_length(x);
    iCriterion = (long) Rf_asInteger(criterion);

    result = StoppingCriterion(iX, iY, iSize, iCriterion, &oErrorCode);

    if (oErrorCode != C_OK) {
        switch (oErrorCode) {
            case C_ErrNullPointer:
                Rf_error("internal error: null pointer passed to kernel");
                break;
            case C_ErrInvalidSize:
                Rf_error("x and y must have at least one element");
                break;
            case C_ErrDivisionByZero:
                Rf_error("division by zero encountered (some x(i) == 0)");
                break;
            case C_ErrUnknownCriterion:
                Rf_error("unknown criterion code: %ld", iCriterion);
                break;
            default:
                Rf_error("unknown error code: %ld", oErrorCode);
        }
    }

    out = Rf_ScalarReal(result);
    return out;
}
