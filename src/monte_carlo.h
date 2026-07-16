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
 * This module provides a generic engine for approximating the sampling
 * distribution of any statistic under severa sampling designs:
 * it repeatedly draws a sample indicator and evaluates
 * a caller-supplied statistic function on it. The engine itself has no
 * knowledge of what the statistic computes; new statistics are added by
 * writing a new function matching the StatisticFunction signature, not
 * by modifying this module.
 */

#ifndef MONTE_CARLO_H
#define MONTE_CARLO_H

#include "sampling.h"
#include "statistics.h"

/* A statistic function computes a single value from one drawn sample.
   iSampleIndicator(i) is 1 if population unit i was drawn, 0 otherwise
   (1-based, accessed via AT(), size iPopulationSize). iUserData is an
   opaque pointer to whatever data the statistic needs (population
   values, etc.); the engine passes it through unchanged, without
   interpreting it. Ready-to-use statistic functions (SampleMean, RIy)
   live in statistics.h, alongside the general-purpose statistical
   formulas they build on. */

typedef double (*StatisticFunction)(const long* iSampleIndicator,
                                     const long  iPopulationSize,
                                     void*       iUserData);

/* Approximates the sampling distribution of a statistic under the
   conditional Poisson sampling design, by repeatedly drawing
   a sample (via GenerateSampleIndicatorSequential_CPS, using the table of
   column bounds iB and drawing probabilities iP) and evaluating iStatFunc
   on each drawn sample.

   REQUIRE: iB != NULL, of size iSampleSize
            iP != NULL, of size CardinalityOfDrawingProbabilitiesTable(iSampleSize, iPopulationSize)
            iStatFunc != NULL
            iNumberOfReplications > 0
            oValues != NULL, pre-allocated by the caller with size iNumberOfReplications
   ENSURE:  *oErrorCode == C_OK => oValues(k) = iStatFunc applied to the
             k-th drawn sample, for k = 1..iNumberOfReplications */

void ComputeSamplingDistribution_CPS(const long        iSampleSize,
                                  const long        iPopulationSize,
                                  const long*       iB,
                                  const double*     iP,
                                  const long        iStreamIndex,
                                  const long        iNumberOfReplications,
                                  StatisticFunction iStatFunc,
                                  void*             iUserData,
                                  double*           oValues,
                                  long*             oErrorCode);

#endif /* MONTE_CARLO_H */
