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
#include "math.h"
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

/* -----------------------------------------------------------*/

/* ------------------------------------------------------------------
 * Argument helpers and domain checks
 * ------------------------------------------------------------------ */

/* Extracts a real scalar from an R SEXP and rejects NA. */

static double RGetRealChecked(SEXP iX, const char* iArgName)
{
    double value = Rf_asReal(iX);
    if (ISNAN(value)) {
        Rf_error("%s must not be NA", iArgName);
    }
    return value;
}

/* R-side counterpart of CheckDomain_IID (sampling.c). Pass NULL for
   iSampleSize, iThresholdCV, or iMu2 to skip the corresponding optional
   check, exactly as in the C kernel. Raises Rf_error() on the first
   violated constraint instead of returning an error code. */

static void RCheckDomain_IID(const double* iSampleSize,
                             const double  iKurtosis,
                             const double* iThresholdCV,
                             const double* iMu2)
{
    if (iSampleSize != NULL) {
        if (*iSampleSize < 2.0) {
            Rf_error("sample size must be >= 2");
        }
    }
    if (iKurtosis < 1.0) {
        Rf_error("kurtosis must be >= 1");
    }
    if (iThresholdCV != NULL) {
        if (*iThresholdCV <= 0.0) {
            Rf_error("threshold CV must be > 0");
        }
    }
    if (iMu2 != NULL) {
        if (*iMu2 <= 0.0) {
            Rf_error("second central moment must be > 0");
        }
    }
}

/* R-side counterpart of CheckDomain_FinitePopulation (sampling.c).
   Pass NULL for iSampleSize, iThresholdCV, or iMu2 to skip the
   corresponding optional check. Raises Rf_error() on the first
   violated constraint instead of returning an error code. */

static void RCheckDomain_FinitePopulation(const double  iPopulationSize,
                                          const double* iSampleSize,
                                          const double  iKurtosis,
                                          const double* iThresholdCV,
                                          const double* iMu2,
                                          const long    iCodeSamplingMethod,
                                          const long    iCodeFramework)
{
    double b2Max;

    if (iPopulationSize != floor(iPopulationSize) || iPopulationSize < 4.0) {
        Rf_error("population size must be an integer value >= 4");
    }
    if (iSampleSize != NULL) {
        if (*iSampleSize < 2.0) {
            Rf_error("sample size must be >= 2");
        }
        if (iCodeSamplingMethod == C_SRSWOR) {
            if (*iSampleSize > iPopulationSize) {
                Rf_error("sample size must be between 2 and population size");
            }
        }
    }
    if (iCodeFramework == C_FinitePopulationFramework) {
        b2Max = (iPopulationSize * iPopulationSize - 3.0 * iPopulationSize + 3.0) / (iPopulationSize - 1.0);
        if (iKurtosis < 1.0 || iKurtosis > b2Max) {
            Rf_error("kurtosis must be between 1 and %g for this population size", b2Max);
        }
    } else {
        if (iKurtosis < 1.0) {
            Rf_error("kurtosis must be >= 1");
        }
    }
    if (iThresholdCV != NULL) {
        if (*iThresholdCV <= 0.0) {
            Rf_error("threshold CV must be > 0");
        }
    }
    if (iMu2 != NULL) {
        if (*iMu2 <= 0.0) {
            Rf_error("second central moment must be > 0");
        }
    }
}

/* Called from R as:
       .Call("R_SampleSizeVarQuadraticSolver_IID", kurtosis, thresholdCV, epsilon)
   kurtosis:    infinite-population kurtosis (numeric scalar), kurtosis >= 1
   thresholdCV: target threshold on the coefficient of variation (numeric
               scalar), thresholdCV > 0
   epsilon:     tolerance for the quadratic solver (numeric scalar);
               epsilon <= 0 requests the kernel's default tolerance
   Returns the theoretical (real-valued) sample size n0 (numeric scalar). */

SEXP R_SampleSizeVarQuadraticSolver_IID(SEXP kurtosis, SEXP thresholdCV, SEXP epsilon)
{
    double iKurtosis;
    double iThresholdCV;
    double iEpsilon;
    long   errCode;
    double n0;

    iKurtosis = RGetRealChecked(kurtosis, "kurtosis");
    iThresholdCV = RGetRealChecked(thresholdCV, "thresholdCV");
    iEpsilon = Rf_asReal(epsilon);

    RCheckDomain_IID(NULL, iKurtosis, &iThresholdCV, NULL);

    n0 = SampleSizeVarQuadraticSolver_IID(iKurtosis, iThresholdCV, iEpsilon, &errCode);
    if (errCode != C_OK) {
        Rf_error("SampleSizeVarQuadraticSolver_IID failed with error code %ld", errCode);
    }

    return Rf_ScalarReal(n0);
}

/* Called from R as:
       .Call("R_SampleSizeVarQuadraticSolver_SRSWR", populationSize, kurtosis, thresholdCV, epsilon)
   populationSize: finite population size (numeric scalar), integer-valued, >= 4
   kurtosis:       finite-population kurtosis (numeric scalar),
                   1 <= kurtosis <= (populationSize^2 - 3*populationSize + 3) / (populationSize - 1)
   thresholdCV:    target threshold on the coefficient of variation (numeric
                   scalar), thresholdCV > 0
   epsilon:        tolerance for the quadratic solver (numeric scalar);
                   epsilon <= 0 requests the kernel's default tolerance
   Returns the theoretical (real-valued) sample size n0 (numeric scalar). */

SEXP R_SampleSizeVarQuadraticSolver_SRSWR(SEXP populationSize, SEXP kurtosis, SEXP thresholdCV, SEXP epsilon)
{
    double iPopulationSize;
    double iKurtosis;
    double iThresholdCV;
    double iEpsilon;
    long   errCode;
    double n0;

    iPopulationSize = RGetRealChecked(populationSize, "populationSize");
    iKurtosis = RGetRealChecked(kurtosis, "kurtosis");
    iThresholdCV = RGetRealChecked(thresholdCV, "thresholdCV");
    iEpsilon = Rf_asReal(epsilon);

    RCheckDomain_FinitePopulation(iPopulationSize, NULL, iKurtosis, &iThresholdCV, NULL, C_SRSWR, C_FinitePopulationFramework);

    n0 = SampleSizeVarQuadraticSolver_SRSWR(iPopulationSize, iKurtosis, iThresholdCV, iEpsilon, &errCode);
    if (errCode != C_OK) {
        Rf_error("SampleSizeVarQuadraticSolver_SRSWR failed with error code %ld", errCode);
    }

    return Rf_ScalarReal(n0);
}

/* Called from R as:
       .Call("R_SampleSizeVarQuadraticSolver_SRSWOR", populationSize, kurtosis, thresholdCV, epsilon)
   populationSize: finite population size (numeric scalar), integer-valued, >= 4
   kurtosis:       finite-population kurtosis (numeric scalar),
                   1 <= kurtosis <= (populationSize^2 - 3*populationSize + 3) / (populationSize - 1)
   thresholdCV:    target threshold on the coefficient of variation (numeric
                   scalar), thresholdCV > 0
   epsilon:        tolerance for the quadratic solver (numeric scalar);
                   epsilon <= 0 requests the kernel's default tolerance
   Returns the theoretical (real-valued) sample size n0 (numeric scalar). */

SEXP R_SampleSizeVarQuadraticSolver_SRSWOR(SEXP populationSize, SEXP kurtosis, SEXP thresholdCV, SEXP epsilon)
{
    double iPopulationSize;
    double iKurtosis;
    double iThresholdCV;
    double iEpsilon;
    long   errCode;
    double n0;

    iPopulationSize = RGetRealChecked(populationSize, "populationSize");
    iKurtosis = RGetRealChecked(kurtosis, "kurtosis");
    iThresholdCV = RGetRealChecked(thresholdCV, "thresholdCV");
    iEpsilon = Rf_asReal(epsilon);

    RCheckDomain_FinitePopulation(iPopulationSize, NULL, iKurtosis, &iThresholdCV, NULL, C_SRSWOR, C_FinitePopulationFramework);

    n0 = SampleSizeVarQuadraticSolver_SRSWOR(iPopulationSize, iKurtosis, iThresholdCV, iEpsilon, &errCode);
    if (errCode != C_OK) {
        Rf_error("SampleSizeVarQuadraticSolver_SRSWOR failed with error code %ld", errCode);
    }

    return Rf_ScalarReal(n0);
}

/* Called from R as:
       .Call("R_SampleSizeVarSuperpopQuadraticSolver_SRSWR", populationSize, kurtosis, thresholdCV, epsilon)
   populationSize: finite population size (numeric scalar), integer-valued, >= 4
   kurtosis:       superpopulation kurtosis (numeric scalar), kurtosis >= 1
   thresholdCV:    target threshold on the coefficient of variation (numeric
                   scalar), thresholdCV > 0
   epsilon:        tolerance for the quadratic solver (numeric scalar);
                   epsilon <= 0 requests the kernel's default tolerance
   Returns the theoretical (real-valued) sample size n0 (numeric scalar). */

SEXP R_SampleSizeVarSuperpopQuadraticSolver_SRSWR(SEXP populationSize, SEXP kurtosis, SEXP thresholdCV, SEXP epsilon)
{
    double iPopulationSize;
    double iKurtosis;
    double iThresholdCV;
    double iEpsilon;
    long   errCode;
    double n0;

    iPopulationSize = RGetRealChecked(populationSize, "populationSize");
    iKurtosis = RGetRealChecked(kurtosis, "kurtosis");
    iThresholdCV = RGetRealChecked(thresholdCV, "thresholdCV");
    iEpsilon = Rf_asReal(epsilon);

    RCheckDomain_FinitePopulation(iPopulationSize, NULL, iKurtosis, &iThresholdCV, NULL, C_SRSWR, C_SuperpopulationFramework);

    n0 = SampleSizeVarSuperpopQuadraticSolver_SRSWR(iPopulationSize, iKurtosis, iThresholdCV, iEpsilon, &errCode);
    if (errCode != C_OK) {
        Rf_error("SampleSizeVarSuperpopQuadraticSolver_SRSWR failed with error code %ld", errCode);
    }

    return Rf_ScalarReal(n0);
}

/* Called from R as:
       .Call("R_SampleSizeVarSuperpopQuadraticSolver_SRSWOR", populationSize, kurtosis, thresholdCV, epsilon)
   populationSize: finite population size (numeric scalar), integer-valued, >= 4
   kurtosis:       superpopulation kurtosis (numeric scalar), kurtosis >= 1
   thresholdCV:    target threshold on the coefficient of variation (numeric
                   scalar), thresholdCV > 0
   epsilon:        tolerance for the quadratic solver (numeric scalar);
                   epsilon <= 0 requests the kernel's default tolerance
   Returns the theoretical (real-valued) sample size n0 (numeric scalar). */

SEXP R_SampleSizeVarSuperpopQuadraticSolver_SRSWOR(SEXP populationSize, SEXP kurtosis, SEXP thresholdCV, SEXP epsilon)
{
    double iPopulationSize;
    double iKurtosis;
    double iThresholdCV;
    double iEpsilon;
    long   errCode;
    double n0;

    iPopulationSize = RGetRealChecked(populationSize, "populationSize");
    iKurtosis = RGetRealChecked(kurtosis, "kurtosis");
    iThresholdCV = RGetRealChecked(thresholdCV, "thresholdCV");
    iEpsilon = Rf_asReal(epsilon);

    RCheckDomain_FinitePopulation(iPopulationSize, NULL, iKurtosis, &iThresholdCV, NULL, C_SRSWOR, C_SuperpopulationFramework);

    n0 = SampleSizeVarSuperpopQuadraticSolver_SRSWOR(iPopulationSize, iKurtosis, iThresholdCV, iEpsilon, &errCode);
    if (errCode != C_OK) {
        Rf_error("SampleSizeVarSuperpopQuadraticSolver_SRSWOR failed with error code %ld", errCode);
    }

    return Rf_ScalarReal(n0);
}

/* Called from R as:
       .Call("R_SampleSizeVar_IID", kurtosis, thresholdCV, epsilon, computation)
   kurtosis:     infinite-population kurtosis (numeric scalar), kurtosis >= 1
   thresholdCV : target threshold on the coefficient of variation
                 (numeric scalar), thresholdCV > 0
   epsilon:      tolerance for the quadratic solver (numeric scalar);
                 epsilon <= 0 requests the kernel's default tolerance
   computation:  code identifying how n0 is computed (integer scalar);
                 not validated -- an unrecognized value falls back to
                 the kernel's default computation method
   Returns the theoretical (real-valued) sample size n0 (numeric scalar) for estimating
   the population variance under i.i.d. of an infinite population */

SEXP R_SampleSizeVar_IID(SEXP kurtosis, SEXP thresholdCV, SEXP epsilon, SEXP computation)
{
    double iKurtosis;
    double iThresholdCV;
    double iEpsilon;
    long   iComputation;
    long   errCode;
    double n0;

    iKurtosis = RGetRealChecked(kurtosis, "kurtosis");
    iThresholdCV = RGetRealChecked(thresholdCV, "thresholdCV");
    iEpsilon = Rf_asReal(epsilon);

    RCheckDomain_IID(NULL, iKurtosis, &iThresholdCV, NULL);

    iComputation = (long) Rf_asInteger(computation);

    n0 = SampleSizeVar_IID(iKurtosis, iThresholdCV, iEpsilon, iComputation, &errCode);
    if (errCode != C_OK) {
        Rf_error("SampleSizeVar_IID failed with error code %ld", errCode);
    }

    return Rf_ScalarReal(n0);
}

/* Called from R as:
       .Call("R_SampleSizeVar", populationSize, kurtosis, thresholdCV, epsilon, computation, samplingMethod, framework)
   populationSize: finite population size (numeric scalar), integer-valued, >= 4
   kurtosis:       kurtosis (numeric scalar); constraints depend on
                   framework, see below
   thresholdCV:    target threshold on the coefficient of variation
                   (numeric scalar), thresholdCV > 0
   epsilon:        tolerance for the quadratic solver (numeric scalar);
                   epsilon <= 0 requests the kernel's default tolerance
   computation:    code identifying how n0 is computed (integer scalar);
                   not validated -- an unrecognized value falls back to
                   the kernel's default computation method
   samplingMethod: code identifying the sampling design (integer
                   scalar); must be C_SRSWR or C_SRSWOR -- any other
                   value (including IID, which this function does not
                   handle -- see R_SampleSizeVar_IID) is rejected here
                   with an explicit error
   framework:      code identifying the inference framework (integer
                   scalar); must be C_FinitePopulationFramework or
                   C_SuperpopulationFramework -- any other value is
                   rejected here with an explicit error
   Returns the theoretical (real-valued) sample size n0 (numeric scalar) for estimating the finite-population variance
   under SRSWR or SRSWOR, and finite or superpopulation framework (approximated or exact). */

SEXP R_SampleSizeVar(SEXP populationSize, SEXP kurtosis, SEXP thresholdCV, SEXP epsilon,
                     SEXP computation, SEXP samplingMethod, SEXP framework)
{
    double iPopulationSize;
    double iKurtosis;
    double iThresholdCV;
    double iEpsilon;
    long   iComputation;
    long   iSamplingMethod;
    long   iFramework;
    long   errCode;
    double n0;

    iComputation = (long) Rf_asInteger(computation);
    iSamplingMethod = (long) Rf_asInteger(samplingMethod);
    iFramework = (long) Rf_asInteger(framework);

    if (iSamplingMethod != C_SRSWR && iSamplingMethod != C_SRSWOR) {
        Rf_error("sampling method not recognized by R_SampleSizeVar; use R_SampleSizeVar_IID for the IID case, or pass C_SRSWR/C_SRSWOR here");
    }
    if (iFramework != C_FinitePopulationFramework && iFramework != C_SuperpopulationFramework) {
        Rf_error("framework not recognized by R_SampleSizeVar; pass C_FinitePopulationFramework or C_SuperpopulationFramework");
    }

    iPopulationSize = RGetRealChecked(populationSize, "populationSize");
    iKurtosis = RGetRealChecked(kurtosis, "kurtosis");
    iThresholdCV = RGetRealChecked(thresholdCV, "thresholdCV");
    iEpsilon = Rf_asReal(epsilon);

    RCheckDomain_FinitePopulation(iPopulationSize, NULL, iKurtosis, &iThresholdCV, NULL, iSamplingMethod, iFramework);

    n0 = SampleSizeVar(iPopulationSize, iKurtosis, iThresholdCV, iEpsilon, iComputation, iSamplingMethod, iFramework, &errCode);
    if (errCode != C_OK) {
        Rf_error("SampleSizeVar failed with error code %ld", errCode);
    }

    return Rf_ScalarReal(n0);
}

/* Called from R as:
       .Call("R_VarS2_IID", sampleSize, kurtosis, mu2)
   sampleSize: sample size (numeric scalar), >= 2 (not necessarily
               integer -- allows evaluating at the real-valued n0
               solution)
   kurtosis:   infinite-population kurtosis (numeric scalar), kurtosis >= 1
   mu2:        second central moment (numeric scalar), mu2 > 0
   Returns the variance of the sample variance S^2_n for an i.i.d. sample (numeric scalar). */

SEXP R_VarS2_IID(SEXP sampleSize, SEXP kurtosis, SEXP mu2)
{
    double iSampleSize;
    double iKurtosis;
    double iMu2;
    long   errCode;
    double result;

    iSampleSize = RGetRealChecked(sampleSize, "sampleSize");
    iKurtosis = RGetRealChecked(kurtosis, "kurtosis");
    iMu2 = RGetRealChecked(mu2, "mu2");

    RCheckDomain_IID(&iSampleSize, iKurtosis, NULL, &iMu2);

    result = VarS2_IID(iSampleSize, iKurtosis, iMu2, &errCode);
    if (errCode != C_OK) {
        Rf_error("VarS2_IID failed with error code %ld", errCode);
    }

    return Rf_ScalarReal(result);
}

/* Called from R as:
       .Call("R_VarS2_SRSWR", populationSize, sampleSize, kurtosis, mu2)
   populationSize: finite population size (numeric scalar), integer-valued, >= 4
   sampleSize:     sample size (numeric scalar), >= 2 (not necessarily
                   integer -- allows evaluating at the real-valued n0
                   solution)
   kurtosis:       finite-population kurtosis (numeric scalar),
                   1 <= kurtosis <= (populationSize^2 - 3*populationSize + 3) / (populationSize - 1)
   mu2:            second central moment (numeric scalar), mu2 > 0
   Returns the design variance of S^2_n under SRSWR, for a finite population (numeric scalar).

   NB: populationSize does not appear in the formula itself, but is
   required to validate the finite-population bound on kurtosis */

SEXP R_VarS2_SRSWR(SEXP populationSize, SEXP sampleSize, SEXP kurtosis, SEXP mu2)
{
    double iPopulationSize;
    double iSampleSize;
    double iKurtosis;
    double iMu2;
    long   errCode;
    double result;

    iPopulationSize = RGetRealChecked(populationSize, "populationSize");
    iSampleSize = RGetRealChecked(sampleSize, "sampleSize");
    iKurtosis = RGetRealChecked(kurtosis, "kurtosis");
    iMu2 = RGetRealChecked(mu2, "mu2");

    RCheckDomain_FinitePopulation(iPopulationSize, &iSampleSize, iKurtosis, NULL, &iMu2, C_SRSWR, C_FinitePopulationFramework);

    result = VarS2_SRSWR(iPopulationSize, iSampleSize, iKurtosis, iMu2, &errCode);
    if (errCode != C_OK) {
        Rf_error("VarS2_SRSWR failed with error code %ld", errCode);
    }

    return Rf_ScalarReal(result);
}

/* Called from R as:
       .Call("R_VarS2_SRSWOR", populationSize, sampleSize, kurtosis, mu2)
   populationSize: finite population size (numeric scalar), integer-valued, >= 4
   sampleSize:     sample size (numeric scalar, not necessarily integer
                   -- allows evaluating at the real-valued n0 solution),
                   2 <= sampleSize <= populationSize
   kurtosis:       finite-population kurtosis (numeric scalar),
                   1 <= kurtosis <= (populationSize^2 - 3*populationSize + 3) / (populationSize - 1)
   mu2:            second central moment (numeric scalar), mu2 > 0
   Returns the design variance of S^2_n under SRSWOR, for a finite population (numeric scalar). */

SEXP R_VarS2_SRSWOR(SEXP populationSize, SEXP sampleSize, SEXP kurtosis, SEXP mu2)
{
    double iPopulationSize;
    double iSampleSize;
    double iKurtosis;
    double iMu2;
    long   errCode;
    double result;

    iPopulationSize = RGetRealChecked(populationSize, "populationSize");
    iSampleSize = RGetRealChecked(sampleSize, "sampleSize");
    iKurtosis = RGetRealChecked(kurtosis, "kurtosis");
    iMu2 = RGetRealChecked(mu2, "mu2");

    RCheckDomain_FinitePopulation(iPopulationSize, &iSampleSize, iKurtosis, NULL, &iMu2, C_SRSWOR, C_FinitePopulationFramework);

    result = VarS2_SRSWOR(iPopulationSize, iSampleSize, iKurtosis, iMu2, &errCode);
    if (errCode != C_OK) {
        Rf_error("VarS2_SRSWOR failed with error code %ld", errCode);
    }

    return Rf_ScalarReal(result);
}

/* Called from R as:
       .Call("R_SuperpopVarS2_SRSWR", populationSize, sampleSize, kurtosis, mu2)
   populationSize: finite population size (numeric scalar), integer-valued, >= 4
   sampleSize:     sample size (numeric scalar), >= 2 (not necessarily
                   integer -- allows evaluating at the real-valued n0
                   solution), <= populationSize
   kurtosis:       superpopulation kurtosis (numeric scalar), kurtosis >= 1
   mu2:            superpopulation second central moment (numeric scalar), mu2 > 0
   Returns the superpopulation variance of the sample variance S^2_n under SRSWR (numeric scalar). */

SEXP R_SuperpopVarS2_SRSWR(SEXP populationSize, SEXP sampleSize, SEXP kurtosis, SEXP mu2)
{
    double iPopulationSize;
    double iSampleSize;
    double iKurtosis;
    double iMu2;
    long   errCode;
    double result;

    iPopulationSize = RGetRealChecked(populationSize, "populationSize");
    iSampleSize = RGetRealChecked(sampleSize, "sampleSize");
    iKurtosis = RGetRealChecked(kurtosis, "kurtosis");
    iMu2 = RGetRealChecked(mu2, "mu2");

    RCheckDomain_FinitePopulation(iPopulationSize, &iSampleSize, iKurtosis, NULL, &iMu2, C_SRSWR, C_SuperpopulationFramework);

    result = SuperpopVarS2_SRSWR(iPopulationSize, iSampleSize, iKurtosis, iMu2, &errCode);
    if (errCode != C_OK) {
        Rf_error("SuperpopVarS2_SRSWR failed with error code %ld", errCode);
    }

    return Rf_ScalarReal(result);
}

/* Called from R as:
       .Call("R_SuperpopVarS2_SRSWOR", populationSize, sampleSize, kurtosis, mu2)
   populationSize: finite population size (numeric scalar), integer-valued, >= 4
   sampleSize:     sample size (numeric scalar), >= 2 (not necessarily
                   integer -- allows evaluating at the real-valued n0
                   solution), <= populationSize
   kurtosis:       superpopulation kurtosis (numeric scalar), kurtosis >= 1
   mu2:            superpopulation second central moment (numeric scalar), mu2 > 0
   Returns the superpopultion variance of the sample variance S^2_n under SRSWOR (numeric scalar).

   NB. Coincides exactly with VarS2_IID: the population size does not appear in the formula
   -- since this superpopultion variance does not depend on N -- but populationSize is still
   required here to validate sampleSize <= populationSize */

SEXP R_SuperpopVarS2_SRSWOR(SEXP populationSize, SEXP sampleSize, SEXP kurtosis, SEXP mu2)
{
    double iPopulationSize;
    double iSampleSize;
    double iKurtosis;
    double iMu2;
    long   errCode;
    double result;

    iPopulationSize = RGetRealChecked(populationSize, "populationSize");
    iSampleSize = RGetRealChecked(sampleSize, "sampleSize");
    iKurtosis = RGetRealChecked(kurtosis, "kurtosis");
    iMu2 = RGetRealChecked(mu2, "mu2");

    RCheckDomain_FinitePopulation(iPopulationSize, &iSampleSize, iKurtosis, NULL, &iMu2, C_SRSWOR, C_SuperpopulationFramework);

    result = SuperpopVarS2_SRSWOR(iPopulationSize, iSampleSize, iKurtosis, iMu2, &errCode);
    if (errCode != C_OK) {
        Rf_error("SuperpopVarS2_SRSWOR failed with error code %ld", errCode);
    }

    return Rf_ScalarReal(result);
}

/* Called from R as:
       .Call("R_SuperpopExpDesignVarS2_SRSWR", populationSize, sampleSize, kurtosis, mu2)
   populationSize: finite population size (numeric scalar), integer-valued, >= 4
   sampleSize:     sample size (numeric scalar, not necessarily
                   integer -- allows evaluating at the real-valued n0
                   solution), 2 <= sampleSize <= populationSize
   kurtosis:       superpopulation kurtosis (numeric scalar), kurtosis >= 1
   mu2:            superpopulation second central moment (numeric scalar), mu2 > 0
   Returns the superpopulation expectation of the design variance of the sample variance S^2_n under SRSWR (numeric scalar). */

SEXP R_SuperpopExpDesignVarS2_SRSWR(SEXP populationSize, SEXP sampleSize, SEXP kurtosis, SEXP mu2)
{
    double iPopulationSize;
    double iSampleSize;
    double iKurtosis;
    double iMu2;
    long   errCode;
    double result;

    iPopulationSize = RGetRealChecked(populationSize, "populationSize");
    iSampleSize = RGetRealChecked(sampleSize, "sampleSize");
    iKurtosis = RGetRealChecked(kurtosis, "kurtosis");
    iMu2 = RGetRealChecked(mu2, "mu2");

    RCheckDomain_FinitePopulation(iPopulationSize, &iSampleSize, iKurtosis, NULL, &iMu2, C_SRSWR, C_SuperpopulationFramework);

    result = SuperpopExpDesignVarS2_SRSWR(iPopulationSize, iSampleSize, iKurtosis, iMu2, &errCode);
    if (errCode != C_OK) {
        Rf_error("SuperpopExpDesignVarS2_SRSWR failed with error code %ld", errCode);
    }

    return Rf_ScalarReal(result);
}

/* Called from R as:
       .Call("R_SuperpopExpDesignVarS2_SRSWOR", populationSize, sampleSize, kurtosis, mu2)
   populationSize: finite population size (numeric scalar), integer-valued, >= 4
   sampleSize:     sample size (numeric scalar, not necessarily
                   integer -- allows evaluating at the real-valued n0
                   solution), 2 <= sampleSize <= populationSize
   kurtosis:       superpopulation kurtosis (numeric scalar), kurtosis >= 1
   mu2:            superpopulation second central moment (numeric scalar), mu2 > 0
   Returns the superpopulation expectation of the design variance of the sample variance S^2_n under SRSWOR (numeric scalar). */

SEXP R_SuperpopExpDesignVarS2_SRSWOR(SEXP populationSize, SEXP sampleSize, SEXP kurtosis, SEXP mu2)
{
    double iPopulationSize;
    double iSampleSize;
    double iKurtosis;
    double iMu2;
    long   errCode;
    double result;

    iPopulationSize = RGetRealChecked(populationSize, "populationSize");
    iSampleSize = RGetRealChecked(sampleSize, "sampleSize");
    iKurtosis = RGetRealChecked(kurtosis, "kurtosis");
    iMu2 = RGetRealChecked(mu2, "mu2");

    RCheckDomain_FinitePopulation(iPopulationSize, &iSampleSize, iKurtosis, NULL, &iMu2, C_SRSWOR, C_SuperpopulationFramework);

    result = SuperpopExpDesignVarS2_SRSWOR(iPopulationSize, iSampleSize, iKurtosis, iMu2, &errCode);
    if (errCode != C_OK) {
        Rf_error("SuperpopExpDesignVarS2_SRSWOR failed with error code %ld", errCode);
    }

    return Rf_ScalarReal(result);
}

/* Called from R as:
       .Call("R_CV_S2_IID", sampleSize, kurtosis)
   sampleSize: sample size (numeric scalar), >= 2 (not necessarily
               integer -- allows evaluating at the real-valued n0
               solution)
   kurtosis:   infinite-population kurtosis (numeric scalar), kurtosis >= 1
   Returns the theoretical coefficient of variation of the sample variance S^2_n  achieved by an i.i.d. sample (numeric scalar). */

SEXP R_CV_S2_IID(SEXP sampleSize, SEXP kurtosis)
{
    double iSampleSize;
    double iKurtosis;
    long   errCode;
    double result;

    iSampleSize = RGetRealChecked(sampleSize, "sampleSize");
    iKurtosis = RGetRealChecked(kurtosis, "kurtosis");

    RCheckDomain_IID(&iSampleSize, iKurtosis, NULL, NULL);

    result = CV_S2_IID(iSampleSize, iKurtosis, &errCode);
    if (errCode != C_OK) {
        Rf_error("CV_S2_IID failed with error code %ld", errCode);
    }

    return Rf_ScalarReal(result);
}

/* Called from R as:
       .Call("R_CV_S2_SRSWR", populationSize, sampleSize, kurtosis)
   populationSize: finite population size (numeric scalar), integer-valued, >= 4
   sampleSize:     sample size (numeric scalar), >= 2 (not necessarily
                   integer -- allows evaluating at the real-valued n0
                   solution)
   kurtosis:       finite-population kurtosis (numeric scalar),
                   1 <= kurtosis <= (populationSize^2 - 3*populationSize + 3) / (populationSize - 1)
   Returns the theoretical coefficient of variation of the sample variance S^2_n  achieved by a sample
   of size sampleSize under SRSWR, for a finite population (numeric scalar). */

SEXP R_CV_S2_SRSWR(SEXP populationSize, SEXP sampleSize, SEXP kurtosis)
{
    double iPopulationSize;
    double iSampleSize;
    double iKurtosis;
    long   errCode;
    double result;

    iPopulationSize = RGetRealChecked(populationSize, "populationSize");
    iSampleSize = RGetRealChecked(sampleSize, "sampleSize");
    iKurtosis = RGetRealChecked(kurtosis, "kurtosis");

    RCheckDomain_FinitePopulation(iPopulationSize, &iSampleSize, iKurtosis, NULL, NULL, C_SRSWR, C_FinitePopulationFramework);

    result = CV_S2_SRSWR(iPopulationSize, iSampleSize, iKurtosis, &errCode);
    if (errCode != C_OK) {
        Rf_error("CV_S2_SRSWR failed with error code %ld", errCode);
    }

    return Rf_ScalarReal(result);
}



/* Called from R as:
       .Call("R_CV_S2_SRSWOR", populationSize, sampleSize, kurtosis)
   populationSize: finite population size (numeric scalar), integer-valued, >= 4
   sampleSize:     sample size (numeric scalar, not necessarily integer
                   -- allows evaluating at the real-valued n0 solution),
                   2 <= sampleSize <= populationSize
   kurtosis:       finite-population kurtosis (numeric scalar),
                   1 <= kurtosis <= (populationSize^2 - 3*populationSize + 3) / (populationSize - 1)
   Returns the theoretical coefficient of variation of the sample variance S^2_n
   achieved by a sample of size sampleSize under SRSWOR, for a finite population
   (numeric scalar). */

SEXP R_CV_S2_SRSWOR(SEXP populationSize, SEXP sampleSize, SEXP kurtosis)
{
    double iPopulationSize;
    double iSampleSize;
    double iKurtosis;
    long   errCode;
    double result;

    iPopulationSize = RGetRealChecked(populationSize, "populationSize");
    iSampleSize = RGetRealChecked(sampleSize, "sampleSize");
    iKurtosis = RGetRealChecked(kurtosis, "kurtosis");

    RCheckDomain_FinitePopulation(iPopulationSize, &iSampleSize, iKurtosis, NULL, NULL, C_SRSWOR, C_FinitePopulationFramework);

    result = CV_S2_SRSWOR(iPopulationSize, iSampleSize, iKurtosis, &errCode);
    if (errCode != C_OK) {
        Rf_error("CV_S2_SRSWOR failed with error code %ld", errCode);
    }

    return Rf_ScalarReal(result);
}

/* Called from R as:
       .Call("R_CV_SuperpopExpDesignVar_SRSWR", populationSize, sampleSize, kurtosis)
   populationSize: finite population size (numeric scalar), integer-valued, >= 4
   sampleSize:     sample size (numeric scalar, not necessarily integer
                   -- allows evaluating at the real-valued n0 solution),
                   2 <= sampleSize <= populationSize
   kurtosis:       superpopulation kurtosis (numeric scalar), kurtosis >= 1
   Returns the theoretical coefficient of variation of the sample variance S^2_n
   achieved by a sample of size sampleSize under SRSWR, in the superpopulation
   framework (numeric scalar). */

SEXP R_CV_SuperpopExpDesignVar_SRSWR(SEXP populationSize, SEXP sampleSize, SEXP kurtosis)
{
    double iPopulationSize;
    double iSampleSize;
    double iKurtosis;
    long   errCode;
    double result;

    iPopulationSize = RGetRealChecked(populationSize, "populationSize");
    iSampleSize = RGetRealChecked(sampleSize, "sampleSize");
    iKurtosis = RGetRealChecked(kurtosis, "kurtosis");

    RCheckDomain_FinitePopulation(iPopulationSize, &iSampleSize, iKurtosis, NULL, NULL, C_SRSWR, C_SuperpopulationFramework);

    result = CV_SuperpopExpDesignVar_SRSWR(iPopulationSize, iSampleSize, iKurtosis, &errCode);
    if (errCode != C_OK) {
        Rf_error("CV_SuperpopExpDesignVar_SRSWR failed with error code %ld", errCode);
    }

    return Rf_ScalarReal(result);
}

/* Called from R as:
       .Call("R_CV_SuperpopExpDesignVar_SRSWOR", populationSize, sampleSize, kurtosis)
   populationSize: finite population size (numeric scalar), integer-valued, >= 4
   sampleSize:     sample size (numeric scalar, not necessarily integer
                   -- allows evaluating at the real-valued n0 solution),
                   2 <= sampleSize <= populationSize
   kurtosis:       superpopulation kurtosis (numeric scalar), kurtosis >= 1
   Returns the theoretical coefficient of variation of the sample variance S^2_n
   achieved by a sample of size sampleSize under SRSWOR, in the superpopulation
   framework (numeric scalar). */

SEXP R_CV_SuperpopExpDesignVar_SRSWOR(SEXP populationSize, SEXP sampleSize, SEXP kurtosis)
{
    double iPopulationSize;
    double iSampleSize;
    double iKurtosis;
    long   errCode;
    double result;

    iPopulationSize = RGetRealChecked(populationSize, "populationSize");
    iSampleSize = RGetRealChecked(sampleSize, "sampleSize");
    iKurtosis = RGetRealChecked(kurtosis, "kurtosis");

    RCheckDomain_FinitePopulation(iPopulationSize, &iSampleSize, iKurtosis, NULL, NULL, C_SRSWOR, C_SuperpopulationFramework);

    result = CV_SuperpopExpDesignVar_SRSWOR(iPopulationSize, iSampleSize, iKurtosis, &errCode);
    if (errCode != C_OK) {
        Rf_error("CV_SuperpopExpDesignVar_SRSWOR failed with error code %ld", errCode);
    }

    return Rf_ScalarReal(result);
}

/* Called from R as:
       .Call("R_SuperpopExpB2_Approx", populationSize, kurtosis)
   populationSize: finite population size (numeric scalar), integer-valued, >= 4
   kurtosis:       superpopulation kurtosis (numeric scalar), kurtosis >= 1
   Returns an approximation of the superpopulation expectation of the
   finite-population kurtosis (E_xi[B2]) (numeric scalar). */

SEXP R_SuperpopExpB2_Approx(SEXP populationSize, SEXP kurtosis)
{
    double iPopulationSize;
    double iKurtosis;
    long   errCode;
    double result;

    iPopulationSize = RGetRealChecked(populationSize, "populationSize");
    iKurtosis = RGetRealChecked(kurtosis, "kurtosis");

    RCheckDomain_FinitePopulation(iPopulationSize, NULL, iKurtosis, NULL, NULL, C_SRSWR, C_SuperpopulationFramework);

    result = SuperpopExpB2_Approx(iPopulationSize, iKurtosis, &errCode);
    if (errCode != C_OK) {
        Rf_error("SuperpopExpB2_Approx failed with error code %ld", errCode);
    }

    return Rf_ScalarReal(result);
}