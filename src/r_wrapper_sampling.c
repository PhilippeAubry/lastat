/*
 * r_wrapper_sampling.c
 *
 * R-facing wrapper functions for the sampling module (sampling.h). Each
 * wrapper converts R objects (SEXP) to and from plain C types, and calls
 * the pure C kernel. The kernel itself has no knowledge of R.
 */

#include <stdlib.h>
#include <R.h>
#include <Rinternals.h>
#include "sampling.h"
#include "r_helpers.h"

/* Called from R as:
       .Call("R_ComputeDrawingProbabilitiesRobust_CPS", n, w)
   n: sample size (integer scalar)
   w: vector of odds, length gives the population size
   Returns a list(b = integer vector, p = numeric vector). */

SEXP R_ComputeDrawingProbabilitiesRobust_CPS(SEXP n, SEXP w)
{
    long    iPn;
    long    igN;
    long    card;
    long    errCode;
    long*   oB;
    double* oPRaw;
    SEXP    oP;
    SEXP    oBR;
    SEXP    result;
    SEXP    resultNames;

    if (!Rf_isReal(w)) {
        Rf_error("w must be a numeric vector");
    }
    iPn = (long) Rf_asInteger(n);
    igN = (long) Rf_length(w);

    card = CardinalityOfDrawingProbabilitiesTable(iPn, igN, &errCode);
    if (errCode != C_OK) {
        Rf_error("invalid sample size or population size");
    }

    oB = (long*) malloc((size_t) iPn * sizeof(long));
    if (oB == NULL) {
        Rf_error("memory allocation failed");
    }

    oP = PROTECT(Rf_allocVector(REALSXP, card));
    oPRaw = REAL(oP);

    ComputeDrawingProbabilitiesRobust_CPS(iPn, igN, REAL(w), oB, oPRaw, &errCode);
    if (errCode != C_OK) {
        free(oB);
        UNPROTECT(1);
        Rf_error("ComputeDrawingProbabilitiesRobust_CPS failed with error code %ld", errCode);
    }

    oBR = PROTECT(RIntegerVectorFromLong(oB, iPn));
    free(oB);

    result = PROTECT(Rf_allocVector(VECSXP, 2));
    SET_VECTOR_ELT(result, 0, oBR);
    SET_VECTOR_ELT(result, 1, oP);

    resultNames = PROTECT(Rf_allocVector(STRSXP, 2));
    SET_STRING_ELT(resultNames, 0, Rf_mkChar("b"));
    SET_STRING_ELT(resultNames, 1, Rf_mkChar("p"));
    Rf_setAttrib(result, R_NamesSymbol, resultNames);

    UNPROTECT(4);
    return result;
}

/* Called from R as:
       .Call("R_ComputeCIPFromDrawingProbabilities_CPS", pn, gN, b, p)
   Returns a numeric vector of length gN. */

SEXP R_ComputeCIPFromDrawingProbabilities_CPS(SEXP pn, SEXP gN, SEXP b, SEXP p)
{
    long    iPn;
    long    igN;
    long    errCode;
    long*   iB;
    SEXP    oCIP;

    if (!Rf_isReal(p)) {
        Rf_error("p must be a numeric vector");
    }
    iPn = (long) Rf_asInteger(pn);
    igN = (long) Rf_asInteger(gN);

    iB = AllocLongFromRVector(b);

    oCIP = PROTECT(Rf_allocVector(REALSXP, igN));

    ComputeCIPFromDrawingProbabilities_CPS(iPn, igN, iB, REAL(p), REAL(oCIP), &errCode);
    free(iB);
    if (errCode != C_OK) {
        UNPROTECT(1);
        Rf_error("ComputeCIPFromDrawingProbabilities_CPS failed with error code %ld", errCode);
    }

    UNPROTECT(1);
    return oCIP;
}

/* Called from R as:
       .Call("R_ComputeCIP_CPS", w, sampleSize, epsilon)
   Returns a list(cip = numeric vector, isAborted = logical scalar). */

SEXP R_ComputeCIP_CPS(SEXP w, SEXP sampleSize, SEXP epsilon)
{
    long    iPopulationSize;
    long    iSampleSize;
    long    isAborted;
    long    errCode;
    double  iEpsilon;
    SEXP    oCIP;
    SEXP    result;
    SEXP    resultNames;

    if (!Rf_isReal(w)) {
        Rf_error("w must be a numeric vector");
    }
    iPopulationSize = (long) Rf_length(w);
    iSampleSize = (long) Rf_asInteger(sampleSize);
    iEpsilon = Rf_asReal(epsilon);

    oCIP = PROTECT(Rf_allocVector(REALSXP, iPopulationSize));

    ComputeCIP_CPS(REAL(w), iPopulationSize, iSampleSize, REAL(oCIP), &isAborted, iEpsilon, &errCode);
    if (errCode != C_OK) {
        UNPROTECT(1);
        Rf_error("ComputeCIP_CPS failed with error code %ld", errCode);
    }

    result = PROTECT(Rf_allocVector(VECSXP, 2));
    SET_VECTOR_ELT(result, 0, oCIP);
    SET_VECTOR_ELT(result, 1, Rf_ScalarLogical(isAborted != 0));

    resultNames = PROTECT(Rf_allocVector(STRSXP, 2));
    SET_STRING_ELT(resultNames, 0, Rf_mkChar("cip"));
    SET_STRING_ELT(resultNames, 1, Rf_mkChar("isAborted"));
    Rf_setAttrib(result, R_NamesSymbol, resultNames);

    UNPROTECT(3);
    return result;
}

/* Called from R as:
       .Call("R_ComputeUIP_CPS", pi, sampleSize, criterion, epsilon)
   Returns a list(tildePi = numeric vector, numberOfIterations = integer
   scalar, isAborted = logical scalar). */

SEXP R_ComputeUIP_CPS(SEXP pi, SEXP sampleSize, SEXP criterion, SEXP epsilon)
{
    long    iPopulationSize;
    long    iSampleSize;
    long    iCriterion;
    long    numberOfIterations;
    long    isAborted;
    long    errCode;
    double  iEpsilon;
    SEXP    oTildePi;
    SEXP    result;
    SEXP    resultNames;

    if (!Rf_isReal(pi)) {
        Rf_error("pi must be a numeric vector");
    }
    iPopulationSize = (long) Rf_length(pi);
    iSampleSize = (long) Rf_asInteger(sampleSize);
    iCriterion = (long) Rf_asInteger(criterion);
    iEpsilon = Rf_asReal(epsilon);

    oTildePi = PROTECT(Rf_allocVector(REALSXP, iPopulationSize));

    ComputeUIP_CPS(REAL(pi), iPopulationSize, iSampleSize, REAL(oTildePi), iCriterion,
               &numberOfIterations, &isAborted, iEpsilon, &errCode);
    if (errCode != C_OK) {
        UNPROTECT(1);
        Rf_error("ComputeUIP_CPS failed with error code %ld", errCode);
    }

    result = PROTECT(Rf_allocVector(VECSXP, 3));
    SET_VECTOR_ELT(result, 0, oTildePi);
    SET_VECTOR_ELT(result, 1, Rf_ScalarInteger((int) numberOfIterations));
    SET_VECTOR_ELT(result, 2, Rf_ScalarLogical(isAborted != 0));

    resultNames = PROTECT(Rf_allocVector(STRSXP, 3));
    SET_STRING_ELT(resultNames, 0, Rf_mkChar("tildePi"));
    SET_STRING_ELT(resultNames, 1, Rf_mkChar("numberOfIterations"));
    SET_STRING_ELT(resultNames, 2, Rf_mkChar("isAborted"));
    Rf_setAttrib(result, R_NamesSymbol, resultNames);

    UNPROTECT(3);
    return result;
}

/* Called from R as:
       .Call("R_ComputeJointCIP_CPS", pi, w, sampleSize)
   Returns an N x N numeric matrix. The underlying table is symmetric
   (Pij = Pji), so its row-major C layout and R's column-major matrix
   layout coincide: the flat buffer can be copied directly into the R
   matrix without transposition. */

SEXP R_ComputeJointCIP_CPS(SEXP pi, SEXP w, SEXP sampleSize)
{
    long    iPopulationSize;
    long    iSampleSize;
    long    errCode;
    SEXP    oPij;
    SEXP    dim;

    if (!Rf_isReal(pi) || !Rf_isReal(w)) {
        Rf_error("pi and w must be numeric vectors");
    }
    if (Rf_length(pi) != Rf_length(w)) {
        Rf_error("pi and w must have the same length");
    }
    iPopulationSize = (long) Rf_length(pi);
    iSampleSize = (long) Rf_asInteger(sampleSize);

    oPij = PROTECT(Rf_allocVector(REALSXP, iPopulationSize * iPopulationSize));

    ComputeJointCIP_CPS(REAL(pi), REAL(w), iPopulationSize, iSampleSize, REAL(oPij), &errCode);
    if (errCode != C_OK) {
        UNPROTECT(1);
        Rf_error("ComputeJointCIP_CPS failed with error code %ld", errCode);
    }

    dim = PROTECT(Rf_allocVector(INTSXP, 2));
    INTEGER(dim)[0] = (int) iPopulationSize;
    INTEGER(dim)[1] = (int) iPopulationSize;
    Rf_setAttrib(oPij, R_DimSymbol, dim);

    UNPROTECT(2);
    return oPij;
}

/* Called from R as:
       .Call("R_GenerateSampleIndicatorSequential_CPS", sampleSize, populationSize, b, p, streamIndex)
   Returns a list(sampleIndicator = logical vector, count = integer scalar). */

SEXP R_GenerateSampleIndicatorSequential_CPS(SEXP sampleSize, SEXP populationSize,
                                             SEXP b, SEXP p, SEXP streamIndex)
{
    long    iSampleSize;
    long    iPopulationSize;
    long    iStreamIndex;
    long    errCode;
    long*   iB;
    long*   oSampleIndicator;
    long    oCount;
    SEXP    oSampleIndicatorR;
    SEXP    result;
    SEXP    resultNames;

    if (!Rf_isReal(p)) {
        Rf_error("p must be a numeric vector");
    }
    iSampleSize = (long) Rf_asInteger(sampleSize);
    iPopulationSize = (long) Rf_asInteger(populationSize);
    iStreamIndex = (long) Rf_asInteger(streamIndex);

    iB = AllocLongFromRVector(b);

    oSampleIndicator = (long*) malloc((size_t) iPopulationSize * sizeof(long));
    if (oSampleIndicator == NULL) {
        free(iB);
        Rf_error("memory allocation failed");
    }

    GenerateSampleIndicatorSequential_CPS(iSampleSize, iPopulationSize, iB, REAL(p),
                                          oSampleIndicator, &oCount, iStreamIndex, &errCode);
    free(iB);
    if (errCode != C_OK) {
        free(oSampleIndicator);
        Rf_error("GenerateSampleIndicatorSequential_CPS failed with error code %ld", errCode);
    }

    oSampleIndicatorR = PROTECT(RLogicalVectorFromLong(oSampleIndicator, iPopulationSize));
    free(oSampleIndicator);

    result = PROTECT(Rf_allocVector(VECSXP, 2));
    SET_VECTOR_ELT(result, 0, oSampleIndicatorR);
    SET_VECTOR_ELT(result, 1, Rf_ScalarInteger((int) oCount));

    resultNames = PROTECT(Rf_allocVector(STRSXP, 2));
    SET_STRING_ELT(resultNames, 0, Rf_mkChar("sampleIndicator"));
    SET_STRING_ELT(resultNames, 1, Rf_mkChar("count"));
    Rf_setAttrib(result, R_NamesSymbol, resultNames);

    UNPROTECT(3);
    return result;
}

/* Called from R as:
       .Call("R_MonteCarloJointInclusionMatrix", sampleSize, populationSize, b, p, streamIndex, numberOfReplications)
   Runs the full Monte Carlo loop in C: draws numberOfReplications sample
   indicators via GenerateSampleIndicatorSequential_CPS, and accumulates
   pairwise inclusion counts directly into an N x N matrix (only the
   selected units of each replication are compared pairwise, not the
   full population, for efficiency). Returns the matrix of estimated
   joint inclusion probabilities (counts divided by numberOfReplications).
   Only the final matrix is returned to R, not the individual draws. */

SEXP R_MonteCarloJointInclusionMatrix(SEXP sampleSize, SEXP populationSize, SEXP b, SEXP p,
                                       SEXP streamIndex, SEXP numberOfReplications)
{
    long    iSampleSize;
    long    iPopulationSize;
    long    iStreamIndex;
    long    iNumberOfReplications;
    long*   iB;
    long*   sampleIndicator;
    long*   selected;
    long    nSelected;
    long*   counts;
    long    rep;
    long    i;
    long    j;
    long    errCode;
    long    oCount;
    long    total;
    SEXP    result;
    SEXP    dim;
    double* pResult;

    if (!Rf_isReal(p)) {
        Rf_error("p must be a numeric vector");
    }
    iSampleSize = (long) Rf_asInteger(sampleSize);
    iPopulationSize = (long) Rf_asInteger(populationSize);
    iStreamIndex = (long) Rf_asInteger(streamIndex);
    iNumberOfReplications = (long) Rf_asInteger(numberOfReplications);
    if (iNumberOfReplications <= 0) {
        Rf_error("numberOfReplications must be strictly positive");
    }

    iB = AllocLongFromRVector(b);

    sampleIndicator = (long*) malloc((size_t) iPopulationSize * sizeof(long));
    selected        = (long*) malloc((size_t) iSampleSize * sizeof(long));
    counts          = (long*) calloc((size_t) iPopulationSize * (size_t) iPopulationSize, sizeof(long));
    if (sampleIndicator == NULL || selected == NULL || counts == NULL) {
        free(iB);
        free(sampleIndicator);
        free(selected);
        free(counts);
        Rf_error("memory allocation failed");
    }

    for (rep = 0; rep < iNumberOfReplications; rep = rep + 1) {
        GenerateSampleIndicatorSequential_CPS(iSampleSize, iPopulationSize, iB, REAL(p),
                                              sampleIndicator, &oCount, iStreamIndex, &errCode);
        if (errCode != C_OK) {
            free(iB);
            free(sampleIndicator);
            free(selected);
            free(counts);
            Rf_error("GenerateSampleIndicatorSequential_CPS failed with error code %ld", errCode);
        }

        nSelected = 0;
        for (i = 0; i < iPopulationSize; i = i + 1) {
            if (sampleIndicator[i]) {
                selected[nSelected] = i;
                nSelected = nSelected + 1;
            }
        }

        for (i = 0; i < nSelected; i = i + 1) {
            counts[selected[i] * iPopulationSize + selected[i]] =
                counts[selected[i] * iPopulationSize + selected[i]] + 1;
            for (j = i + 1; j < nSelected; j = j + 1) {
                counts[selected[i] * iPopulationSize + selected[j]] =
                    counts[selected[i] * iPopulationSize + selected[j]] + 1;
                counts[selected[j] * iPopulationSize + selected[i]] =
                    counts[selected[j] * iPopulationSize + selected[i]] + 1;
            }
        }
    }

    free(iB);
    free(sampleIndicator);
    free(selected);

    total = iPopulationSize * iPopulationSize;
    result = PROTECT(Rf_allocVector(REALSXP, total));
    pResult = REAL(result);
    for (i = 0; i < total; i = i + 1) {
        pResult[i] = (double) counts[i] / (double) iNumberOfReplications;
    }
    free(counts);

    dim = PROTECT(Rf_allocVector(INTSXP, 2));
    INTEGER(dim)[0] = (int) iPopulationSize;
    INTEGER(dim)[1] = (int) iPopulationSize;
    Rf_setAttrib(result, R_DimSymbol, dim);

    UNPROTECT(2);
    return result;
}


/* Called from R as:
       .Call("R_ComputeInclusionProbabilitiesFromSizeVariable", sizeVariable, sampleSize)
   sizeVariable: size variable z, sorted in non-decreasing order, with all
       values strictly positive; its length gives the population size
   sampleSize: sample size n
   Returns a list(lowerBound, upperBound, actualPopulationSize,
   actualSampleSize, pi, isAborted), where pi is the numeric vector of
   proportional-to-size inclusion probabilities. */

SEXP R_ComputeInclusionProbabilitiesFromSizeVariable(SEXP sizeVariable, SEXP sampleSize)
{
    long    iPopulationSize;
    long    iSampleSize;
    long    oLowerBound;
    long    oUpperBound;
    long    oActualPopulationSize;
    long    oActualSampleSize;
    long    isAborted;
    long    errCode;
    SEXP    oPi;
    SEXP    result;
    SEXP    resultNames;

    if (!Rf_isReal(sizeVariable)) {
        Rf_error("sizeVariable must be a numeric vector");
    }
    iPopulationSize = (long) Rf_length(sizeVariable);
    iSampleSize = (long) Rf_asInteger(sampleSize);

    oPi = PROTECT(Rf_allocVector(REALSXP, iPopulationSize));

    ComputeInclusionProbabilitiesFromSizeVariable(REAL(sizeVariable), iPopulationSize, iSampleSize,
                                                   &oLowerBound, &oUpperBound,
                                                   &oActualPopulationSize, &oActualSampleSize,
                                                   REAL(oPi), &isAborted, &errCode);
    if (errCode != C_OK) {
        UNPROTECT(1);
        Rf_error("ComputeInclusionProbabilitiesFromSizeVariable failed with error code %ld", errCode);
    }

    result = PROTECT(Rf_allocVector(VECSXP, 6));
    SET_VECTOR_ELT(result, 0, Rf_ScalarInteger((int) oLowerBound));
    SET_VECTOR_ELT(result, 1, Rf_ScalarInteger((int) oUpperBound));
    SET_VECTOR_ELT(result, 2, Rf_ScalarInteger((int) oActualPopulationSize));
    SET_VECTOR_ELT(result, 3, Rf_ScalarInteger((int) oActualSampleSize));
    SET_VECTOR_ELT(result, 4, oPi);
    SET_VECTOR_ELT(result, 5, Rf_ScalarLogical(isAborted != 0));

    resultNames = PROTECT(Rf_allocVector(STRSXP, 6));
    SET_STRING_ELT(resultNames, 0, Rf_mkChar("lowerBound"));
    SET_STRING_ELT(resultNames, 1, Rf_mkChar("upperBound"));
    SET_STRING_ELT(resultNames, 2, Rf_mkChar("actualPopulationSize"));
    SET_STRING_ELT(resultNames, 3, Rf_mkChar("actualSampleSize"));
    SET_STRING_ELT(resultNames, 4, Rf_mkChar("pi"));
    SET_STRING_ELT(resultNames, 5, Rf_mkChar("isAborted"));
    Rf_setAttrib(result, R_NamesSymbol, resultNames);

    UNPROTECT(3);
    return result;
}
