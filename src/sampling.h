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
 *
 * Parameter naming convention:
 *   Parameter names are prefixed to indicate their passing mode:
 *   "i" for input (IN), "o" for output (OUT), and "io" for
 *   input/output (INOUT).
 * ---------------------------------------------------------------------------
 *
 * This module gathers algorithms for probability sampling: computation of
 * inclusion probabilities, drawing procedures, and related quantities,
 * across the various sampling designs covered by this library (currently
 * conditional Poisson sampling; further designs to be added over time).
 */

#ifndef SAMPLING_H
#define SAMPLING_H

#include "mathematics.h"

/* Computes the number of entries needed to store the table of drawing
   probabilities produced by ComputeDrawingProbabilitiesRobust_CPS, for a
   given sample size and population size.

   REQUIRE: iSampleSize > 0, iPopulationSize > 0, iSampleSize <= iPopulationSize
   ENSURE:  *oErrorCode == C_OK  => return value = iSampleSize * (2*iPopulationSize - iSampleSize + 1) / 2,
            the number of entries needed in the oP array of
            ComputeDrawingProbabilitiesRobust_CPS for the same iSampleSize, iPopulationSize */

long CardinalityOfDrawingProbabilitiesTable(const long  iSampleSize,
                                            const long  iPopulationSize,
                                            long*       oErrorCode);

/* Computes, for the sequential conditional Poisson sampling algorithm, the
   table of column bounds (oB) and drawing probabilities (oP), from the
   vector of odds iW, using a log-scale for numerical stability.

   REQUIRE: iSampleSize > 0, iPopulationSize > 0, iSampleSize <= iPopulationSize
            iW  != NULL, of size iPopulationSize, with iW(i) > 0 for all i in 1..iPopulationSize
            oB  != NULL, pre-allocated by the caller with size iSampleSize
            oP  != NULL, pre-allocated by the caller with size
                  CardinalityOfDrawingProbabilitiesTable(iSampleSize, iPopulationSize)
   ENSURE:  *oErrorCode == C_OK  => oB and oP are filled with the table of
            bounds and drawing probabilities
            *oErrorCode != C_OK  => contents of oB and oP are undefined */

/* REFERENCES
   Aubry, P., 2026. On the implementation of maximum entropy sampling with
   unequal probabilities and without replacement. MethodsX 16, 103780.
   Algorithm 22. */

void ComputeDrawingProbabilitiesRobust_CPS(const long    iSampleSize,
                                           const long    iPopulationSize,
                                           const double* iW,
                                           long*         oB,
                                           double*       oP,
                                           long*         oErrorCode);

/* Computes the conditional inclusion probability (CIP) of each unit of the
   population, from the table of column bounds (iB) and drawing
   probabilities (iP) produced by ComputeDrawingProbabilitiesRobust_CPS for a
   conditional Poisson sampling design.
   Uses a vector-based representation rather than an N x n table.

   REQUIRE: iSampleSize > 0, iPopulationSize > 0, iSampleSize <= iPopulationSize
            iB   != NULL, of size iSampleSize
            iP   != NULL, of size CardinalityOfDrawingProbabilitiesTable(iSampleSize, iPopulationSize)
            oCIP != NULL, pre-allocated by the caller with size iPopulationSize
   ENSURE:  *oErrorCode == C_OK  => oCIP(i) filled for i = 1..iPopulationSize
            *oErrorCode != C_OK  => contents of oCIP are undefined */

/* REFERENCES
   Aubry, P., 2026. On the implementation of maximum entropy sampling with
   unequal probabilities and without replacement. MethodsX 16, 103780.
   Algorithm 24. */

void ComputeCIPFromDrawingProbabilities_CPS(const long    iSampleSize,
                                            const long    iPopulationSize,
                                            const long*   iB,
                                            const double* iP,
                                            double*       oCIP,
                                            long*         oErrorCode);

/* Computes the conditional inclusion probability (CIP) of each unit of the
   population for a sample of size iSampleSize drawn from a population of
   size iPopulationSize with odds iW, under the sequential conditional
   Poisson sampling algorithm. Also validates the result: oIsAborted is
   set to 1 if any computed probability falls outside [0, 1], or if the
   probabilities do not sum to iSampleSize within tolerance iEpsilon.

   REQUIRE: iW   != NULL, of size iPopulationSize, with iW(i) > 0 for all i
            iPopulationSize > 0, iSampleSize > 0, iSampleSize <= iPopulationSize
            oCIP != NULL, pre-allocated by the caller with size iPopulationSize
            oIsAborted != NULL
   ENSURE:  *oErrorCode == C_OK  => oCIP filled, *oIsAborted set to 0 or 1
            *oErrorCode != C_OK  => contents of oCIP and *oIsAborted undefined */

void ComputeCIP_CPS(const double* iW,
                    const long    iPopulationSize,
                    const long    iSampleSize,
                    double*       oCIP,
                    long*         oIsAborted,
                    const double  iEpsilon,
                    long*         oErrorCode);

/* Computes the unconditional inclusion probabilities (UIP) by fixed-point
   iteration, starting from the target inclusion probabilities iPi,
   until the chosen stopping criterion (iCriterion, see
   stopping_criteria.h) is close enough to zero, or ComputeCIP_CPS reports
   that the computation should be aborted.

   A two-slot buffer technique avoids the need to copy the full array at
   every iteration; it is implemented here through pointer swapping
   between two allocated arrays.

   REQUIRE: iPi != NULL, of size iPopulationSize
            iPopulationSize > 0, iSampleSize > 0, iSampleSize <= iPopulationSize
            oTildePi != NULL, pre-allocated by the caller with size iPopulationSize
            oNumberOfIterations != NULL
            oIsAborted != NULL
   ENSURE:  *oErrorCode == C_OK && *oIsAborted == 0 => oTildePi filled
            *oErrorCode == C_OK && *oIsAborted == 1 => oTildePi undefined
            *oErrorCode == C_ErrInternalInconsistency => the inclusion
                probabilities returned by ComputeCIP_CPS did not sum to
                iSampleSize within tolerance iEpsilon (internal consistency
                check failure) */

/* REFERENCES
   Aubry, P., 2026. On the implementation of maximum entropy sampling with
   unequal probabilities and without replacement. MethodsX 16, 103780.
   Algorithm 16. */

void ComputeUIP_CPS(const double* iPi,
                    const long    iPopulationSize,
                    const long    iSampleSize,
                    double*       oTildePi,
                    const long    iCriterion,
                    long*         oNumberOfIterations,
                    long*         oIsAborted,
                    const double  iEpsilon,
                    long*         oErrorCode);

/* Computes the matrix of joint inclusion probabilities (oPij) from the
   individual inclusion probabilities iPi and the odds iW.
   Pairs of units with equal odds make that formula indeterminate
   (0/0); for those pairs, a common value is instead derived from the
   identity sum_{j != i} Pij(i,j) = (iSampleSize - 1) * iPi(i).

   oPij is stored as a row-major iPopulationSize x iPopulationSize table,
   accessed via AT2(oPij, i, j, iPopulationSize).

   REQUIRE: iPi  != NULL, of size iPopulationSize
            iW   != NULL, of size iPopulationSize
            iPopulationSize > 0, iSampleSize > 0
            oPij != NULL, pre-allocated by the caller with size
                  iPopulationSize * iPopulationSize
   ENSURE:  *oErrorCode == C_OK  => oPij(i,i) = iPi(i) for all i, and
            oPij(i,j) = oPij(j,i) = joint inclusion probability for i != j */

/* REFERENCES
   Aubry, P., 2026. On the implementation of maximum entropy sampling with
   unequal probabilities and without replacement. MethodsX 16, 103780.
   Algorithm 14. */

void ComputeJointCIP_CPS(const double* iPi,
                         const double* iW,
                         const long    iPopulationSize,
                         const long    iSampleSize,
                         double*       oPij,
                         long*         oErrorCode);

/* Draws one sample indicator vector using the sequential conditional
   Poisson sampling algorithm, from the table of column bounds (iB) and
   drawing probabilities (iP) produced by ComputeDrawingProbabilitiesRobust_CPS.
   oSampleIndicator(i) is set to 1 if unit i is drawn, 0 otherwise.
   oCount is the number of iterations required to obtain the sample.

   Depends on RandomUniform (see random.h).

   REQUIRE: iB   != NULL, of size iSampleSize
            iP   != NULL, of size CardinalityOfDrawingProbabilitiesTable(iSampleSize, iPopulationSize)
            oSampleIndicator != NULL, pre-allocated by the caller with size iPopulationSize
            oCount != NULL
            iSampleSize > 0, iPopulationSize > 0, iSampleSize <= iPopulationSize
   ENSURE:  *oErrorCode == C_OK => oSampleIndicator and oCount filled */


void GenerateSampleIndicatorSequential_CPS(const long    iSampleSize,
                                           const long    iPopulationSize,
                                           const long*   iB,
                                           const double* iP,
                                           long*         oSampleIndicator,
                                           long*         oCount,
                                           const long    iStreamIndex,
                                           long*         oErrorCode);

/* Computes proportional-to-size inclusion probabilities from a size
   variable, with the usual rescaling for units whose naive
   proportional probability would exceed 1: such units are set to
   certain inclusion (probability 1), removed from the proportional
   pool, and the remaining probabilities are recomputed for the reduced
   sample size and reduced pool, iterating until no probability in the
   pool exceeds 1 (or the whole sample has been allocated to certain
   units).

   iSizeVariable must be sorted in non-decreasing order: the search for
   the lower bound (first strictly positive size) and the identification
   of the largest probability in the current pool (always at the current
   upper bound) both rely on this ordering.

   Units with indices below the lower bound get probability 0;
   if the sample cannot be reached, oIsAborted is set to 1 and
   oPi is left unchanged.

   REQUIRE: iSizeVariable != NULL, of size iPopulationSize, sorted in
                 non-decreasing order, with at least one strictly
                 positive entry
            iPopulationSize > 0, 0 < iSampleSize <= iPopulationSize
            oLowerBound, oUpperBound, oActualPopulationSize,
                 oActualSampleSize, oIsAborted all != NULL
            oPi != NULL, pre-allocated by the caller with size iPopulationSize
   ENSURE:  *oErrorCode == C_OK && *oIsAborted == 0 =>
                 oLowerBound, oUpperBound, oActualPopulationSize,
                 oActualSampleSize, and oPi all filled
            *oErrorCode == C_OK && *oIsAborted == 1 =>
                 oLowerBound and oUpperBound filled, oPi undefined */

void ComputeInclusionProbabilitiesFromSizeVariable(const double* iSizeVariable,
                                                   const long    iPopulationSize,
                                                   const long    iSampleSize,
                                                   long*         oLowerBound,
                                                   long*         oUpperBound,
                                                   long*         oActualPopulationSize,
                                                   long*         oActualSampleSize,
                                                   double*       oPi,
                                                   long*         oIsAborted,
                                                   long*         oErrorCode);

/* Sampling variance of the sample mean estimator, under a fixed sample
   size design with first- and second-order inclusion probabilities (iPik,
   iPikl), expressed in the pairwise Sen-Yates-Grundy form.

   iPikl is stored as a row-major iPopulationSize x iPopulationSize
   table, accessed via AT2(iPikl, i, j, iPopulationSize).

   REQUIRE: iY   != NULL, of size iPopulationSize
            iPik != NULL, of size iPopulationSize
            iPikl != NULL, of size iPopulationSize * iPopulationSize
            iSampleSize > 0, iPopulationSize > 1
            oErrorCode != NULL
   ENSURE:  *oErrorCode == C_OK => return value =
                sum_{i<j} (iPik(i)*iPik(j) - iPikl(i,j)) * (iY(i)-iY(j))^2
                / iSampleSize^2 */

double SamplingVarianceMean(const long    iSampleSize,
                            const long    iPopulationSize,
                            const double* iY,
                            const double* iPik,
                            const double* iPikl,
                            long*         oErrorCode);

#endif /* SAMPLING_H */
