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
 * conditional Poisson sampling; further designs to be added over time). It
 * also gathers sample size determination functions for estimating
 * population parameters (currently the population variance; further
 * parameters to be added over time), under an infinite-population or
 * finite-population framework, the latter itself either treated as fixed
 * or random, under a superpopulation model -- currently a probability distribution
 * over the population values.
 */

#ifndef SAMPLING_H
#define SAMPLING_H

#include "mathematics.h"

#define C_FinitePopulationFramework  (C_Base_Sampling + 0)
#define C_SuperpopulationFramework   (C_Base_Sampling + 1)
#define C_IID                        (C_Base_Sampling + 2)
#define C_SRSWR                      (C_Base_Sampling + 3)
#define C_SRSWOR                     (C_Base_Sampling + 4)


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

 /* REFERENCES
   Aubry, P., Quaintenne, G., Guillemain, M., Matutini, F., 2026.
   When $n$ is not enough: Assessing the interplay of spatial sampling error
   and sample selection in abundance estimation. Ecological Modelling 522, 111793.
   Eq. 16 */

double SamplingVarianceMean(const long    iSampleSize,
                            const long    iPopulationSize,
                            const double* iY,
                            const double* iPik,
                            const double* iPikl,
                            long*         oErrorCode);

/* -----------------------------------------------------------*/
/* -----------------------------------------------------------*/
/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation. */
/* -----------------------------------------------------------*/
/* -----------------------------------------------------------*/

/* Computes the variance of the sample variance S^2_n for an i.i.d.
   sample of size iSampleSize drawn from an infinite population
   with kurtosis iBeta2 and second central moments iMu2.
   REQUIRE: iSampleSize >= 2
            iBeta2 >= 1
            iMu2 > 0
   ENSURE:  *oErrorCode == C_OK => return value = the variance of S^2_n
                   under i.i.d. sampling
            *oErrorCode != C_OK => return value = NAN */

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 2 */

double VarS2_IID(const double iSampleSize,
                 const double iBeta2,
                 const double iMu2,
                 long*        oErrorCode);

/* -----------------------------------------------------------*/

/* Computes the theoretical coefficient of variation of the sample
   variance S^2_n achieved by an i.i.d. sample of size iSampleSize
   drawn from an infinite population with kurtosis iBeta2.
   REQUIRE: iSampleSize >= 2
            iBeta2 >= 1
   ENSURE:  *oErrorCode == C_OK => return value = the coefficient of
                   variation of S^2_n under i.i.d. sampling
            *oErrorCode != C_OK => return value = NAN */

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 3 */

double CV_S2_IID(const double iSampleSize,
                 const double iBeta2,
                 long*        oErrorCode);

/* -----------------------------------------------------------*/

/* Computes the theoretical (real-valued) sample size n0 required to
   estimate the population variance of an infinite population with
   kurtosis iBeta2, subject to a target threshold iCV0 on the
   coefficient of variation, under i.i.d. sampling.
   REQUIRE: iBeta2 >= 1
            iCV0 > 0
            iEpsilon <= 0 requests the default tolerance
                   (C_PRECISION_DEFAULT)
   ENSURE:  return value = n0, the larger root of the quadratic
                   inequality (always real) */

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 4 */

double SampleSizeVarQuadraticSolver_IID(const double iBeta2,
                                        const double iCV0,
                                        const double iEpsilon,
                                        long*        oErrorCode);

/* -----------------------------------------------------------*/

/* Computes the variance of the sample variance S^2_n for a
   sample of size iSampleSize drawn using SRSWR from a
   finite population of size iPopulationSize with kurtosis iB2
   and second central moment iMu2. iPopulationSize does not appear in
   the formula itself, but is required to validate the finite-population bound on iB2.
   REQUIRE: iPopulationSize >= 4
            iSampleSize >= 2
            1 <= iB2 <= (iPopulationSize^2 - 3*iPopulationSize + 3) / (iPopulationSize - 1)
            iMu2 > 0
   ENSURE:  *oErrorCode == C_OK => return value = the design variance
                   of S^2_n under SRSWR
            *oErrorCode != C_OK => return value = NAN */

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 5 */

double VarS2_SRSWR(const double iPopulationSize,
                   const double iSampleSize,
                   const double iB2,
                   const double iMu2,
                   long*        oErrorCode);

/* -----------------------------------------------------------*/

/* Computes the theoretical coefficient of variation ot the sample variance S^2_n
   achieved by a sample of size iSampleSize under SRSWR, for a finite population
   of size iPopulationSize with kurtosis iB2.
   REQUIRE: iPopulationSize >= 4
            iSampleSize >= 2
            1 <= iB2 <= (iPopulationSize^2 - 3*iPopulationSize + 3) / (iPopulationSize - 1)
   ENSURE:  *oErrorCode == C_OK => return value = the coefficient of
                   variation achieved under SRSWR
            *oErrorCode != C_OK => return value = NAN */

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 6 */

double CV_S2_SRSWR(const double iPopulationSize,
                   const double iSampleSize,
                   const double iB2,
                   long*        oErrorCode);

/* -----------------------------------------------------------*/

/* Computes the theoretical (real-valued) sample size n0 required to
   estimate the population variance of a finite population of size iPopulationSize
   under simple random sampling with replacement (SRSWR), with
   finite-population kurtosis iB2, subject to a target threshold iCV0
   on the coefficient of variation.
   REQUIRE: iPopulationSize >= 4
            1 <= iB2 <= (iPopulationSize^2 - 3*iPopulationSize + 3) / (iPopulationSize - 1)
            iCV0 > 0
            iEpsilon <= 0 requests the default tolerance
                   (C_PRECISION_DEFAULT)
   ENSURE:  return value = n0, the larger root of the quadratic
                   inequality (always real) */

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 7 */

double SampleSizeVarQuadraticSolver_SRSWR(const double iPopulationSize,
                                          const double iB2,
                                          const double iCV0,
                                          const double iEpsilon,
                                          long*        oErrorCode);

/* -----------------------------------------------------------*/

/* Computes the variance of the sample variance S^2_n for a
   sample of size iSampleSize drawn using SRSWOR from a
   finite population of size iPopulationSize with kurtosis iB2
   and second central moment iMu2.
   REQUIRE: iPopulationSize >= 4
            2 <= iSampleSize <= iPopulationSize
            1 <= iB2 <= (iPopulationSize^2 - 3*iPopulationSize + 3) / (iPopulationSize - 1)
            iMu2 > 0
   ENSURE:  *oErrorCode == C_OK => return value = the design variance
                   of S^2_n under SRSWOR
            *oErrorCode != C_OK => return value = NAN */

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 8 */

double VarS2_SRSWOR(const double iPopulationSize,
                    const double iSampleSize,
                    const double iB2,
                    const double iMu2,
                    long*        oErrorCode);

/* -----------------------------------------------------------*/

/* Computes the theoretical coefficient of variation ot the sample variance S^2_n
   achieved by a sample of size iSampleSize under SRSWOR, for a finite population
   of size iPopulationSize with kurtosis iB2.
   REQUIRE: iPopulationSize >= 4
            2 <= iSampleSize <= iPopulationSize
            1 <= iB2 <= (iPopulationSize^2 - 3*iPopulationSize + 3) / (iPopulationSize - 1)
   ENSURE:  *oErrorCode == C_OK => return value = the coefficient of
                   variation under SRSWOR
            *oErrorCode != C_OK => return value = NAN */

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 9 */

double CV_S2_SRSWOR(const double iPopulationSize,
                     const double iSampleSize,
                     const double iB2,
                     long*        oErrorCode);

/* -----------------------------------------------------------*/

/* Computes the theoretical (real-valued) sample size n0 required to
   estimate the population variance of a finite population of size iPopulationSize
   under simple random sampling without replacement (SRSWOR), with
   finite-population kurtosis iB2, subject to a target threshold iCV0
   on the coefficient of variation.
   REQUIRE: iPopulationSize >= 4
            1 <= iB2 <= (iPopulationSize^2 - 3*iPopulationSize + 3) / (iPopulationSize - 1)
            iCV0 > 0
            iEpsilon <= 0 requests the default tolerance
                   (C_PRECISION_DEFAULT)
   ENSURE:  return value = n0, the appropriate root of the quadratic
                   inequality, as determined by the sign of its leading
                   coefficient (always real) */

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 10 */

double SampleSizeVarQuadraticSolver_SRSWOR(const double iPopulationSize,
                                           const double iB2,
                                           const double iCV0,
                                           const double iEpsilon,
                                           long*        oErrorCode);


/* -----------------------------------------------------------*/

/* Computes an approximation of the superpopulation expectation of the
   finite population kurtosis B2 (i.e, E_xi[B2]) for a finite population
   of size iPopulationSize, given the superpopulation kurtosis iBeta2:

     E_xi[B2] ~= { [N(N-3)+3]*iBeta2 + 3(2N-3) }
                 / { (N-1)*iBeta2 + [N(N-2)+3] }

   REQUIRE: iPopulationSize >= 4
            iBeta2 >= 1
   ENSURE:  *oErrorCode == C_OK => return value = the approximation of
                   E_xi[B2]
            *oErrorCode != C_OK => return value = NAN */

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 13 */

double SuperpopExpB2_Approx(const double iPopulationSize,
                            const double iBeta2,
                            long*        oErrorCode);

/* -----------------------------------------------------------*/

/* Computes the superpopulation expectation of the design variance of
   the sample variance S^2_n (i.e., E_xi[V_p(S^2_n)]) under simple
   random sampling with replacement (SRSWR), for a finite population of
   size iPopulationSize sampled with sample size iSampleSize, viewed as
   a random sample drawn from a superpopulation with kurtosis iBeta2
   and second central moment iMu2.
   REQUIRE: iPopulationSize >= 4
            2 <= iSampleSize <= iPopulationSize
            iBeta2 >= 1
            iMu2 > 0
   ENSURE:  *oErrorCode == C_OK => return value = E_xi[V_p(S^2_n)]
                   under SRSWR
            *oErrorCode != C_OK => return value = NAN */

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 14 */

double SuperpopExpDesignVarS2_SRSWR(const double iPopulationSize,
                                    const double iSampleSize,
                                    const double iBeta2,
                                    const double iMu2,
                                    long*        oErrorCode);

/* -----------------------------------------------------------*/

/* Computes the theoretical coefficient of variation of the sample variance S^2_n
   achieved by a sample of size iSampleSize under SRSWR, in the superpopulation
   framework, for a finite population of size iPopulationSize with
   kurtosis iBeta2.
   REQUIRE: iPopulationSize >= 4
            2 <= iSampleSize
            iBeta2 >= 1
   ENSURE:  *oErrorCode == C_OK => return value = the coefficient of
                   variation under SRSWR, in the superpopulation
   				   framework
            *oErrorCode != C_OK => return value = NAN */

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 15 */

double CV_SuperpopExpDesignVar_SRSWR(const double iPopulationSize,
                                     const double iSampleSize,
                                     const double iBeta2,
                                     long*        oErrorCode);
/* -----------------------------------------------------------*/

/* Computes the theoretical (real-valued) sample size n0 required to
   estimate the population variance of a finite population of size iPopulationSize,
   viewed as a random sample drawn from a superpopulation of kurtosis
   iBeta2 (the "second approach"), under simple random sampling with
   replacement (SRSWR), subject to a target threshold iCV0 on the
   coefficient of variation.
   REQUIRE: iPopulationSize >= 4
            iBeta2 >= 1
            iCV0 > 0
            iEpsilon <= 0 requests the default tolerance
                   (C_PRECISION_DEFAULT)
   ENSURE:  return value = n0, the larger root of the quadratic
                   inequality (always real) */

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 16 */

double SampleSizeVarSuperpopQuadraticSolver_SRSWR(const double iPopulationSize,
                                                  const double iBeta2,
                                                  const double iCV0,
                                                  const double iEpsilon,
                                                  long*        oErrorCode);

/* -----------------------------------------------------------*/

/* Computes the superpopulation expectation of the design variance of
   the sample variance S^2_n (i.e., E_xi[V_p(S^2_n)]) under simple
   random sampling without replacement (SRSWOR), for a finite
   population of size iPopulationSize sampled with sample size
   iSampleSize, viewed as a random sample drawn from a superpopulation
   with kurtosis iBeta2 and second central moment iMu2.
   REQUIRE: iPopulationSize >= 4
            2 <= iSampleSize <= iPopulationSize
            iBeta2 >= 1
            iMu2 > 0
   ENSURE:  *oErrorCode == C_OK => return value = E_xi[V_p(S^2_n)]
                   under SRSWOR
            *oErrorCode != C_OK => return value = NAN */

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 17 */

double SuperpopExpDesignVarS2_SRSWOR(const double iPopulationSize,
                                     const double iSampleSize,
                                     const double iBeta2,
                                     const double iMu2,
                                     long*        oErrorCode);

/* -----------------------------------------------------------*/

/* Computes the theoretical coefficient of variation of the sample variance S^2_n
   achieved by a sample of size iSampleSize under SRSWOR, in the superpopulation
   framework, for a finite population of size iPopulationSize with
   kurtosis iBeta2.
   REQUIRE: iPopulationSize >= 4
            2 <= iSampleSize <= iPopulationSize
            iBeta2 >= 1
   ENSURE:  *oErrorCode == C_OK => return value = the coefficient of
                   variation under SRSWOR, in the superpopulation
   				   framework
            *oErrorCode != C_OK => return value = NAN */

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 18 */

double CV_SuperpopExpDesignVar_SRSWOR(const double iPopulationSize,
                                      const double iSampleSize,
                                      const double iBeta2,
                                      long*        oErrorCode);

/* -----------------------------------------------------------*/

/* Computes the theoretical (real-valued) sample size n0 required to
   estimate the population variance of a finite population of size iPopulationSize,
   viewed as a random sample drawn from a superpopulation of kurtosis
   iBeta2 (the "second approach"), under simple random sampling without
   replacement (SRSWOR), subject to a target threshold iCV0 on the
   coefficient of variation.
   REQUIRE: iPopulationSize >= 4
            iBeta2 >= 1
            iCV0 > 0
            iEpsilon <= 0 requests the default tolerance
                   (C_PRECISION_DEFAULT)
   ENSURE:  return value = n0, the larger root of the quadratic
                   inequality (always real) */

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 19 */

double SampleSizeVarSuperpopQuadraticSolver_SRSWOR(const double iPopulationSize,
                                                   const double iBeta2,
                                                   const double iCV0,
                                                   const double iEpsilon,
                                                   long*        oErrorCode);

/* -----------------------------------------------------------*/

/* Computes the superpopulation variance of the sample variance S^2_n
   under simple random sampling without replacement (SRSWOR), for a finite
   population of size iPopulationSize sampled with sample size iSampleSize,
   viewed as a random sample drawn from a superpopulation with kurtosis iBeta2
   and second central moment iMu2.

   This expression coincides exactly with VarS2_IID: the population
   size does not appear in the formula itself, since this superpopulation variance
   does not depend on N. iPopulationSize is nonetheless required here
   to validate iSampleSize <= iPopulationSize.
   REQUIRE: iPopulationSize >= 4
            2 <= iSampleSize <= iPopulationSize
            iBeta2 >= 1
            iMu2 > 0
   ENSURE:  *oErrorCode == C_OK => return value = the superpopulation variance of
                   S^2_n under SRSWOR
            *oErrorCode != C_OK => return value = NAN */

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. B15 */

double SuperpopVarS2_SRSWOR(const double iPopulationSize,
                            const double iSampleSize,
                            const double iBeta2,
                            const double iMu2,
                            long*        oErrorCode);

/* -----------------------------------------------------------*/

/* Computes the superpopulation variance of the sample variance S^2_n
   under simple random sampling with replacement (SRSWR), for a finite
   population of size iPopulationSize sampled with sample size iSampleSize,
   viewed as a random sample drawn from a superpopulation with kurtosis iBeta2
   and second central moment iMu2.
   REQUIRE: iPopulationSize >= 4
            2 <= iSampleSize
            iBeta2 >= 1
            iMu2 > 0
   ENSURE:  *oErrorCode == C_OK => return value = the superpopulation variance of
                   S^2_n under SRSWR
            *oErrorCode != C_OK => return value = NAN */

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. B16 */

double SuperpopVarS2_SRSWR(const double iPopulationSize,
                           const double iSampleSize,
                           const double iBeta2,
                           const double iMu2,
                           long*        oErrorCode);

/* -----------------------------------------------------------*/

/* Generic function (infinite-population counterpart of SampleSizeVar)
 * to determine the sample size for population variance estimation
 * under an infinite population (IID).

   Dispatches on iCodeComputation to select the method used to
   compute n0 (currently only C_QuadraticSolver is implemented; any
   other value falls back to the same implementation).

   REQUIRE: iKurtosis >= 1
            iTresholdCV > 0
            iEpsilon <= 0 requests the default tolerance
                   (C_PRECISION_DEFAULT)
   ENSURE:  *oErrorCode == C_OK => return value = n0, as computed by
                   the implementation selected by iCodeComputation
            *oErrorCode != C_OK => return value = NAN */

double SampleSizeVar_IID(const double iKurtosis,
                         const double iTresholdCV,
                         const double iEpsilon,
                         const long iCodeComputation,
                         long*        oErrorCode);

/* -----------------------------------------------------------*/

/* Generic function
 * to determine the sample size for population variance estimation
 * under a finite population
 *      - SRSWR
 *      - SRSWOR
 * [FinitePopulationFramework] or [SuperpopulationFramework]
 *
 * NOTE: this function does not handle the infinite-population (IID)
 * case; see SampleSizeVar_IID instead.
 *
 * Dispatches on iCodeComputation to select the method used to
 * compute n0 (currently only C_QuadraticSolver is implemented; any
 * other value falls back to the same implementation).

   REQUIRE: iCodeSamplingMethod is one of C_SRSWR, C_SRSWOR
            iCodeFramework is one of C_FinitePopulationFramework,
                   C_SuperpopulationFramework
            iPopulationSize >= 4
            iKurtosis >= 1, and, if iCodeFramework ==
                   C_FinitePopulationFramework, iKurtosis <=
                   (iPopulationSize^2 - 3*iPopulationSize + 3) /
                   (iPopulationSize - 1)
            iTresholdCV > 0
            iEpsilon <= 0 requests the default tolerance
                   (C_PRECISION_DEFAULT)
   ENSURE:  *oErrorCode == C_OK => return value = n0, as computed by
                   the implementation selected by iCodeComputation
            *oErrorCode != C_OK => return value = NAN, and
                   *oErrorCode indicates which REQUIRE above was
                   violated (see the underlying
                   SampleSizeVar[Superpop]QuadraticSolver_* function
                   for the exact set of codes)
            iCodeSamplingMethod or iCodeFramework not matching a
                   recognized combination (including
                   iCodeSamplingMethod == C_IID) => return value =
                   NAN; *oErrorCode == C_ErrInvalidCode, set as the
                   initial value before dispatch and left untouched
                   in this case, since this function does not
                   validate the codes themselves any further (see
                   SampleSizeVar_IID for the IID case) */

double SampleSizeVar(const double iPopulationSize,
                     const double iKurtosis,
                     const double iTresholdCV,
                     const double iEpsilon,
                     const long iCodeComputation,
                     const long iCodeSamplingMethod,
                     const long iCodeFramework,
                     long*        oErrorCode);

#endif /* SAMPLING_H */
