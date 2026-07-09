#include <stdlib.h>
#include "r_helpers.h"

long* AllocLongFromRVector(SEXP x)
{
    long   size;
    long   i;
    long*  result;
    int*   pInt;
    double* pReal;

    if (!Rf_isNumeric(x)) {
        Rf_error("expected a numeric vector");
    }

    size = (long) Rf_length(x);
    result = (long*) malloc((size_t) size * sizeof(long));
    if (result == NULL) {
        Rf_error("memory allocation failed");
    }

    if (Rf_isInteger(x)) {
        pInt = INTEGER(x);
        for (i = 0; i < size; i = i + 1) {
            result[i] = (long) pInt[i];
        }
    } else {
        pReal = REAL(x);
        for (i = 0; i < size; i = i + 1) {
            result[i] = (long) pReal[i];
        }
    }

    return result;
}

SEXP RIntegerVectorFromLong(const long* arr, const long size)
{
    SEXP result;
    long i;

    result = PROTECT(Rf_allocVector(INTSXP, size));
    for (i = 0; i < size; i = i + 1) {
        INTEGER(result)[i] = (int) arr[i];
    }
    UNPROTECT(1);

    return result;
}

SEXP RLogicalVectorFromLong(const long* arr, const long size)
{
    SEXP result;
    long i;

    result = PROTECT(Rf_allocVector(LGLSXP, size));
    for (i = 0; i < size; i = i + 1) {
        LOGICAL(result)[i] = (arr[i] != 0);
    }
    UNPROTECT(1);

    return result;
}
