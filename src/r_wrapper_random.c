/*
 * r_wrapper_random.c
 *
 * R-facing wrapper functions for the pseudo-random number generator
 * module (random.h).
 */

#include <R.h>
#include <Rinternals.h>
#include "random.h"

/* Called from R as:
       .Call("R_InitializeRNGStream", streamIndex, seed)
   Called for its side effect (initializes the given stream); returns
   NULL invisibly. */

SEXP R_InitializeRNGStream(SEXP streamIndex, SEXP seed)
{
    long   iStreamIndex;
    double iSeed;

    iStreamIndex = (long) Rf_asInteger(streamIndex);
    if (iStreamIndex < 1 || iStreamIndex > C_NumberOfRNGStreams) {
        Rf_error("streamIndex must be between 1 and %d", C_NumberOfRNGStreams);
    }
    iSeed = Rf_asReal(seed);

    InitializeRNGStream(iStreamIndex, iSeed);

    return R_NilValue;
}

/* Called from R as:
       .Call("R_InitializeRNGType", streamIndex, type)
   Called for its side effect (sets the generator type of the given
   stream); returns NULL invisibly. */

SEXP R_InitializeRNGType(SEXP streamIndex, SEXP type)
{
    long iStreamIndex;
    long iType;

    iStreamIndex = (long) Rf_asInteger(streamIndex);
    if (iStreamIndex < 1 || iStreamIndex > C_NumberOfRNGStreams) {
        Rf_error("streamIndex must be between 1 and %d", C_NumberOfRNGStreams);
    }
    iType = (long) Rf_asInteger(type);

    InitializeRNGType(iStreamIndex, iType);

    return R_NilValue;
}

/* Called from R as:
       .Call("R_RandomUniform", streamIndex)
   Returns a numeric scalar. */

SEXP R_RandomUniform(SEXP streamIndex)
{
    long iStreamIndex;

    iStreamIndex = (long) Rf_asInteger(streamIndex);
    if (iStreamIndex < 1 || iStreamIndex > C_NumberOfRNGStreams) {
        Rf_error("streamIndex must be between 1 and %d", C_NumberOfRNGStreams);
    }

    return Rf_ScalarReal(RandomUniform(iStreamIndex));
}

/* Called from R as:
       .Call("R_RandomUniformVector", streamIndex, n)
   Returns a numeric vector of n draws. The loop runs in C rather than in
   R, since repeated .Call invocations from an R-level loop would carry
   significant overhead for a large n. */

SEXP R_RandomUniformVector(SEXP streamIndex, SEXP n)
{
    long    iStreamIndex;
    long    count;
    long    i;
    SEXP    result;
    double* pResult;

    iStreamIndex = (long) Rf_asInteger(streamIndex);
    if (iStreamIndex < 1 || iStreamIndex > C_NumberOfRNGStreams) {
        Rf_error("streamIndex must be between 1 and %d", C_NumberOfRNGStreams);
    }
    count = (long) Rf_asInteger(n);
    if (count <= 0) {
        Rf_error("n must be strictly positive");
    }

    result = PROTECT(Rf_allocVector(REALSXP, count));
    pResult = REAL(result);
    for (i = 0; i < count; i = i + 1) {
        pResult[i] = RandomUniform(iStreamIndex);
    }

    UNPROTECT(1);
    return result;
}

/* Called from R as:
       .Call("R_RandomIndex", upperBound, streamIndex)
   Returns an integer scalar in [1, upperBound]. */

SEXP R_RandomIndex(SEXP upperBound, SEXP streamIndex)
{
    long iUpperBound;
    long iStreamIndex;

    iUpperBound = (long) Rf_asInteger(upperBound);
    if (iUpperBound <= 0) {
        Rf_error("upperBound must be strictly positive");
    }
    iStreamIndex = (long) Rf_asInteger(streamIndex);
    if (iStreamIndex < 1 || iStreamIndex > C_NumberOfRNGStreams) {
        Rf_error("streamIndex must be between 1 and %d", C_NumberOfRNGStreams);
    }

    return Rf_ScalarInteger((int) RandomIndex(iUpperBound, iStreamIndex));
}
