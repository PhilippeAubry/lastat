/*
 * ---------------------------------------------------------------------------
 * Coding conventions used throughout this file and, more generally, in the
 * C kernel of this library:
 *
 * The purpose of this code is to expose algorithms, not to demonstrate
 * idiomatic C. Language-specific shortcuts are deliberately avoided so
 * that the code can be read, understood, and ported to another procedural
 * language without requiring knowledge of C-specific syntax conventions.
 * In particular:
 *   - No increment/decrement shortcuts (++, --, +=, -=, etc.). Assignments
 *     are always written in full, e.g. i = i + 1, sum = sum + x.
 *   - Array indexing is 1-based, via the AT(array, index) macro, rather
 *     than the native 0-based indexing of C arrays.
 *   - No enum types for constants; simple #define constants are used.
 * None of this affects performance: an optimizing compiler produces
 * identical machine code regardless of which of these equivalent forms
 * is used.
 * ---------------------------------------------------------------------------
 *
 * This module gathers computations on random variables (correlation,
 * and similar statistics), independent of any particular sampling
 * design.
 */

#ifndef STATISTICS_H
#define STATISTICS_H

/* 1-based array access */
#define AT(arr, i) ((arr)[(i) - 1])

/* Computes the Pearson correlation coefficient between iX and iY, given
   their means (precomputed by the caller, to avoid recomputing them on
   repeated calls with the same data).

   REQUIRE: iX != NULL, iY != NULL, both of size iVectorSize
            iVectorSize > 0
            oIsAborted != NULL
   ENSURE:  *oIsAborted == 0 => return value = Pearson correlation
                coefficient between iX and iY
            *oIsAborted == 1 => iX or iY has zero variance (the
                correlation is undefined); return value is undefined */
double PearsonCorrelation(const double* iX,
                           const double* iY,
                           const long    iVectorSize,
                           const double  iMeanX,
                           const double  iMeanY,
                           long*         oIsAborted);

/* Mean of iY over all iVectorSize entries.

   REQUIRE: iY != NULL, of size iVectorSize
            iVectorSize > 0
   ENSURE:  return value = mean of iY */
double MeanOfVector(const double* iY, const long iVectorSize);

/* Mean of iVector restricted to the entries where iIndicator is nonzero.
   Returns 0 (the neutral element of the sum) if iVectorSize is 0, or if
   no entry has iIndicator(i) != 0.

   REQUIRE: iVector != NULL, iIndicator != NULL, both of size iVectorSize
   ENSURE:  return value = mean of iVector(i) over the entries where
                iIndicator(i) != 0, or 0 in the degenerate cases above */
double MeanOfVectorConditional(const double* iVector,
                                const long*   iIndicator,
                                const long    iVectorSize);

/* Point-biserial correlation between a binary indicator iX (0/1) and a
   variable iY, given the mean of iY precomputed by the caller (iMeanY),
   following the same efficiency-oriented convention as
   PearsonCorrelation.

   REQUIRE: iX != NULL, iY != NULL, both of size iVectorSize
            iVectorSize > 0
            oIsAborted != NULL
   ENSURE:  *oIsAborted == 0  => return value = point-biserial correlation
                between iX and iY
            *oIsAborted == 1  => iX is constant (all 0 or all 1), or iY
                has zero variance (the correlation is undefined); return
                value is undefined */
double PointBiserialCorrelation(const long*   iX,
                                 const double* iY,
                                 const long    iVectorSize,
                                 const double  iMeanY,
                                 long*         oIsAborted);

/* Sample mean of iY over the drawn units, matching the StatisticFunction
   signature (see monte_carlo.h) so it can be used directly with
   ComputeSamplingDistribution_CPS. iUserData must be a (const double*)
   pointing to a population vector of size iPopulationSize.

   REQUIRE: iUserData != NULL, castable to (const double*) of size
                iPopulationSize
   ENSURE:  return value = mean of iY(i) over the drawn units */
double SampleMean(const long* iSampleIndicator,
                   const long  iPopulationSize,
                   void*       iUserData);

/* Context for RIy (point-biserial correlation between the sample
   indicator and a population variable y), holding everything that can
   be precomputed once, outside the Monte Carlo loop, since it does not
   depend on which sample was drawn. */
typedef struct {
    const double* y;
    double        meanY;
    double        constant;
    long          sampleSize;
} RIyContext;

/* Precomputes the RIyContext for a given population variable iY. Must be
   called once before running ComputeSamplingDistribution_CPS with RIy as
   the statistic function.

   REQUIRE: iY != NULL, of size iPopulationSize
            iPopulationSize > 0, iSampleSize > 0, iSampleSize < iPopulationSize
            oContext != NULL, oIsAborted != NULL
   ENSURE:  *oIsAborted == 0 => *oContext ready to be passed as iUserData to RIy
            *oIsAborted == 1 => iY has zero variance over the population
                (the correlation is undefined); *oContext is undefined */
void BuildRIyContext(const double* iY,
                      const long    iPopulationSize,
                      const long    iSampleSize,
                      RIyContext*   oContext,
                      long*         oIsAborted);

/* Point-biserial correlation between the sample indicator and the
   population variable held in the RIyContext pointed to by iUserData
   (built beforehand by BuildRIyContext), matching the StatisticFunction
   signature (see monte_carlo.h).

   REQUIRE: iUserData != NULL, castable to (const RIyContext*), built by
                BuildRIyContext for this same iPopulationSize
   ENSURE:  return value = point-biserial correlation between the drawn
                sample indicator and the population variable y */
double RIy(const long* iSampleIndicator,
           const long  iPopulationSize,
           void*       iUserData);

#endif /* STATISTICS_H */
