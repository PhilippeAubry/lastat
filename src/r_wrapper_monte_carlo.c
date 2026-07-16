/*
 * r_wrapper_monte_carlo.c
 *
 * R-facing wrapper functions for the generic Monte Carlo sampling
 * distribution engine (monte_carlo.h). Each concrete statistic gets its
 * own wrapper, since R cannot pass a C function pointer directly; the
 * function pointer itself stays internal to C.
 */

#include <stdlib.h>
#include <R.h>
#include <Rinternals.h>
#include "monte_carlo.h"
#include "sampling.h"
#include "statistics.h"
#include "random.h"
#include "r_helpers.h"

/* Called from R as:
       .Call("R_MonteCarloSampleMeanDistribution_CPS", sampleSize, populationSize, b, p, y, streamIndex, numberOfReplications)
   Returns a numeric vector of numberOfReplications sample means, one per
   CPS replication. */

SEXP R_MonteCarloSampleMeanDistribution_CPS(SEXP sampleSize, SEXP populationSize,
                                         SEXP b, SEXP p, SEXP y,
                                         SEXP streamIndex, SEXP numberOfReplications)
{
    long    iSampleSize;
    long    iPopulationSize;
    long    iStreamIndex;
    long    iNumberOfReplications;
    long    errCode;
    long*   iB;
    SEXP    oValues;

    if (!Rf_isReal(p) || !Rf_isReal(y)) {
        Rf_error("p and y must be numeric vectors");
    }
    iSampleSize = (long) Rf_asInteger(sampleSize);
    iPopulationSize = (long) Rf_asInteger(populationSize);
    iStreamIndex = (long) Rf_asInteger(streamIndex);
    iNumberOfReplications = (long) Rf_asInteger(numberOfReplications);
    if (iNumberOfReplications <= 0) {
        Rf_error("numberOfReplications must be strictly positive");
    }
    if (Rf_length(y) != iPopulationSize) {
        Rf_error("y must have length populationSize");
    }

    iB = AllocLongFromRVector(b);

    oValues = PROTECT(Rf_allocVector(REALSXP, iNumberOfReplications));

    ComputeSamplingDistribution_CPS(iSampleSize, iPopulationSize, iB, REAL(p), iStreamIndex,
                                 iNumberOfReplications, SampleMean, (void*) REAL(y),
                                 REAL(oValues), &errCode);
    free(iB);
    if (errCode != C_OK) {
        UNPROTECT(1);
        Rf_error("ComputeSamplingDistribution_CPS failed with error code %ld", errCode);
    }

    UNPROTECT(1);
    return oValues;
}

/* Called from R as:
       .Call("R_MonteCarloRIyDistribution_CPS", sampleSize, populationSize, b, p, y, streamIndex, numberOfReplications)
   Returns a numeric vector of numberOfReplications point-biserial
   correlations (between the sample indicator and y), one per CPS
   replication. */

SEXP R_MonteCarloRIyDistribution_CPS(SEXP sampleSize, SEXP populationSize,
                                  SEXP b, SEXP p, SEXP y,
                                  SEXP streamIndex, SEXP numberOfReplications)
{
    long       iSampleSize;
    long       iPopulationSize;
    long       iStreamIndex;
    long       iNumberOfReplications;
    long       errCode;
    long       isAborted;
    long*      iB;
    RIyContext context;
    SEXP       oValues;

    if (!Rf_isReal(p) || !Rf_isReal(y)) {
        Rf_error("p and y must be numeric vectors");
    }
    iSampleSize = (long) Rf_asInteger(sampleSize);
    iPopulationSize = (long) Rf_asInteger(populationSize);
    iStreamIndex = (long) Rf_asInteger(streamIndex);
    iNumberOfReplications = (long) Rf_asInteger(numberOfReplications);
    if (iNumberOfReplications <= 0) {
        Rf_error("numberOfReplications must be strictly positive");
    }
    if (Rf_length(y) != iPopulationSize) {
        Rf_error("y must have length populationSize");
    }

    BuildRIyContext(REAL(y), iPopulationSize, iSampleSize, &context, &isAborted);
    if (isAborted) {
        Rf_error("y has zero variance over the population: the point-biserial correlation is undefined");
    }

    iB = AllocLongFromRVector(b);

    oValues = PROTECT(Rf_allocVector(REALSXP, iNumberOfReplications));

    ComputeSamplingDistribution_CPS(iSampleSize, iPopulationSize, iB, REAL(p), iStreamIndex,
                                 iNumberOfReplications, RIy, (void*) &context,
                                 REAL(oValues), &errCode);
    free(iB);
    if (errCode != C_OK) {
        UNPROTECT(1);
        Rf_error("ComputeSamplingDistribution_CPS failed with error code %ld", errCode);
    }

    UNPROTECT(1);
    return oValues;
}
