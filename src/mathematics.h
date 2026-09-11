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
 * This module gathers general-purpose mathematical utility functions with
 * no dependency on any particular algorithm or domain (sampling, variance
 * estimation, etc.).
 */

#ifndef MATHEMATICS_H
#define MATHEMATICS_H

#include "common.h"


#define C_PRECISION_DEFAULT   C_PRECISION_10

#define C_QuadraticSolver                           (C_Base_Mathematics + 0)
#define C_ClosedForm                                (C_Base_Mathematics + 1)
#define C_RootFindingAlgorithm                      (C_Base_Mathematics + 2)
#define C_QuadraticSolverTextbook                   (C_Base_Mathematics + 3)
#define C_QuadraticSolverStable                     (C_Base_Mathematics + 4)
#define C_QuadraticSolverStableKahanDiscriminant    (C_Base_Mathematics + 5)
#define C_QuadraticSolverDefault                     C_QuadraticSolverStableKahanDiscriminant


/* REQUIRE: none (defined for any long values)
   ENSURE:  return value = the smaller of iA and iB */
long MinOfTwoLongs(const long iA,
                   const long iB);

/* REQUIRE: none (defined for any double values)
   ENSURE:  return value = the larger of iA and iB */
double MaxOfTwoDoubles(const double iA,
                       const double iB);

/* Tests whether iA and iB are equal within tolerance iEpsilon, using an
   absolute comparison first, then falling back to a relative comparison.
   If iEpsilon <= 0, C_PRECISION_DEFAULT is used in its place, so that callers
   may pass 0 to request the default tolerance.

   REQUIRE: none
   ENSURE:  return value = 1 if |iA - iB| < epsilon
                             or |iA - iB| / max(|iA|, |iB|) < epsilon
            (where epsilon = iEpsilon if iEpsilon > 0, else C_PRECISION_DEFAULT)
            return value = 0 otherwise */
long IsEqual(const double iA,
             const double iB,
             const double iEpsilon);

/* Tests whether iValue is close enough to zero, within tolerance iEpsilon.
   If iEpsilon <= 0, C_PRECISION_DEFAULT is used in its place, so that callers
   may pass 0 to request the default tolerance.

   REQUIRE: none
   ENSURE:  return value = 1 if |iValue| < epsilon
            (where epsilon = iEpsilon if iEpsilon > 0, else C_PRECISION_DEFAULT)
            return value = 0 otherwise */
long IsZero(const double iValue,
            const double iEpsilon);

/* Computes iNumerator modulo iDenominator, using truncation toward zero
   (not toward negative infinity). If the result is close enough to zero
   (within tolerance iEpsilon), 0 is returned exactly. If iEpsilon <= 0,
   C_PRECISION_DEFAULT is used in its place.

   REQUIRE: iDenominator != 0
   ENSURE:  return value = iNumerator - trunc(iNumerator / iDenominator) * iDenominator,
            or 0.0 if that value is close enough to zero */
double Modulo(const double iNumerator,
              const double iDenominator,
              const double iEpsilon);

/* Computes the correction term e = x*y - fl(x*y), where fl(x*y) is the
   already correctly-rounded product of x and y (iPxy). Combined with iPxy,
   this reconstructs the exact mathematical product x*y to twice the
   working precision (Dekker, 1971; Goualard, 2023, Program 4).
   REQUIRE: iPxy = fl(iX * iY), i.e. iPxy is the correctly-rounded double-
                   precision product of iX and iY, as computed by the caller
   ENSURE:  return value = (iX * iY) - iPxy, computed exactly (to within
                   double precision), so that iPxy + return value recovers
                   the exact mathematical product iX * iY */
double ExactMult(const double iX,
                 const double iY,
                 const double iPxy);


/* Computes the discriminant iB^2 - 4*iA*iC with simulated double-double
   precision (i.e., twice the working precision), to avoid catastrophic
   cancellation when iB^2 is close to 4*iA*iC (Goualard's 2023 "Pitfall
   3", section 5.3; Kahan's algorithm, 2004).
   REQUIRE: none
   ENSURE:  return value is a correctly-rounded approximation of the exact
                   mathematical discriminant iB^2 - 4*iA*iC, accurate to
                   within 2 ulp (Boldo, 2009), in the absence of underflow
                   or overflow in the intermediate computations */
double KahanDiscriminant(const double iA,
                         const double iB,
                         const double iC);

/* Splits a double into two non-overlapping parts such that
   iX = oXhi + oXlo, without loss of precision (Veltkamp split).
   REQUIRE: |iX| is not so large that 134217729.0 * iX overflows
   ENSURE:  *oXhi + *oXlo = iX, exactly
            *oXhi and *oXlo do not share any significant bits */
void VeltkampSplit(const double iX,
                   double *oXhi,
                   double *oXlo);

/* Solves the quadratic equation iA*x^2 + iB*x + iC = 0 for its two real
   roots, using a numerically stable formula that avoids catastrophic
   cancellation when computing one of the two roots via the classical
   formula (-iB +/- sqrt(delta)) / (2*iA).

   The alternative formula used for the cancellation-prone root,
   x = 2*iC / (-iB -+ sqrt(delta)), follows from Viete's relations between
   the roots and coefficients of a polynomial (Viete, 1591) and appears,
   in this form, in the eighteenth-century work of Fagnano (1750). The
   technique of choosing, for each root, whichever of the two equivalent
   formulas keeps the denominator largest in magnitude---thereby avoiding
   cancellation---is due to Muller (1956, Eq. 5 and the remark following
   it), in the context of a general iterative polynomial root-finding
   process. The formula 2*iC / (-iB -+ sqrt(delta)) has since become
   informally known as the "citardauq formula" ("quadratic" spelled
   backwards), following Goff (1976), who was, to our knowledge, the
   first to present it in isolation as a standalone technique for solving
   ax^2+bx+c=0, independently of Muller's broader root-finding process.
   It was later popularized in this standalone form by, among others:
     Press, W.H., Flannery, B.P., Teukolsky, S.A., Vetterling, W.T., 1989.
       Numerical recipes in Pascal. The art of scientific computing.
       Cambridge University Press, New York, New York, USA. p. 164
     Press, W.H., Teukolsky, S.A., Vetterling, W.T., Flannery, B.P., 1992.
       Numerical recipes in C. The art of scientific computing. Second
       edition. Cambridge University Press, New York, New York, USA.
       pp. 183-184
     Press, W.H., Teukolsky, S.A., Vetterling, W.T., Flannery, B.P., 2007.
       Numerical recipes in C++. The art of scientific computing. Third
       edition. Cambridge University Press, New York, New York, USA. p. 227
     Higham, N.J., 1996. Accuracy and stability of numerical algorithms.
       SIAM, Philadelphia, Pennsylvania, USA. pp. 11-12
     Higham, N.J., 2002. Accuracy and stability of numerical algorithms.
       Second edition. SIAM, Philadelphia, Pennsylvania, USA. p. 10
     Deuflhard, P., Hohmann, A., 2003. Numerical analysis in modern
       scientific computing: An introduction. Second edition. Springer,
       New-York, New-York, USA. p. 28
     Dahlquist, G., Bjorck, A., 2008. Numerical methods in scientific
       computing. Volume I. SIAM, Philadelphia, Pennsylvania, USA.
       pp. 16-17, 120

   References:
     Viete, F., 1591. In artem analyticem isagoge.
     Fagnano, G.C.d., 1750. Produzioni matematiche del conte Giulio
       Carlo di Fagnano, marchese de'Toschi, e di Sant'Onorio, nobile
       romano, e patrizio senogagliese.
     Muller, D.E., 1956. A method for solving algebraic equations using
       an automatic computer. Mathematical Tables and Other Aids to
       Computation 10(56), 208-215.
     Goff, G.K., 1976. The citardauq formula. Mathematics Teacher 69,
       550-551.

   Also reproduced at:
     http://www.pbr-book.org/3ed-2018/Utilities/Mathematical_Routines.html
     http://mathworld.wolfram.com/QuadraticEquation.html

   Do not use a sign() convention that returns 0 for 0 (as in R or MATLAB);
   cf. Dahlquist & Bjorck, 2008, p. 120.

   REQUIRE: iA != 0
            iDelta >= 0 and equals the discriminant iB^2 - 4*iA*iC
   ENSURE:  *oX1 and *oX2 are the two real roots of iA*x^2 + iB*x + iC = 0,
                   unordered, each accurate to within a few 'ulp' */
void SolveQuadraticStable(const double iA,
                          const double iB,
                          const double iC,
                          const double iDelta,
                          double *oX1,
                          double *oX2);


/* Solves the quadratic equation iA*x^2 + iB*x + iC = 0 for its two real
   roots, using the elementary ("textbook") formula
   x = (-iB +/- sqrt(delta)) / (2*iA), applied identically to both roots.

   This method is provided for comparison purposes only, to illustrate
   the extent to which it can fail: it is prone to catastrophic
   cancellation whenever iB^2 is much larger in magnitude than 4*iA*iC,
   since one of the two roots is then computed as the difference of two
   nearly equal quantities. See, e.g.:
     Forsythe, G.E., 1966. How do you solve a quadratic equation?
       Technical Report CS-TR-66-40, Computer Science Department,
       Stanford University.
     Goualard, F., 2023. The ins and outs of solving quadratic equations
       with floating-point arithmetic. HAL preprint hal-04116310.
   Do not use this function for production code; see
   SolveQuadraticStable() instead.

   REQUIRE: iA != 0
            iDelta >= 0 and equals the discriminant iB^2 - 4*iA*iC
   ENSURE:  *oX1 and *oX2 are the two real roots of iA*x^2 + iB*x + iC = 0,
                   unordered, each computed by the naive formula without
                   any correction for cancellation */
void SolveQuadraticTextbook(const double iA,
                            const double iB,
                            const double iDelta,
                            double *oX1,
                            double *oX2);

/* Finds the real roots of the quadratic equation iA*x^2 + iB*x + iC = 0,
   handling the degenerate cases where iA and/or iB are zero, and
   dispatching to one of three methods for the general case:
     C_QuadraticSolverTextbook               : naive formula,
           prone to catastrophic cancellation (see SolveQuadraticTextbook)
     C_QuadraticSolverStable                 : sign-dependent
           formula avoiding cancellation in the roots (see
           SolveQuadraticStable), naive discriminant
     C_QuadraticSolverStableKahanDiscriminant : same as above,
           but with the discriminant computed with simulated double-double
              precision (i.e., twice the working precision)
           (see KahanDiscriminant)
   REQUIRE: iCodeMethod is one of the C_QuadraticSolver* constants
            defined in mathematics.h
            iEpsilon <= 0 requests the default tolerance
            (C_PRECISION_DEFAULT)
   ENSURE:  if iA == 0 and iB == 0 and iC == 0:
                   *oX1 = *oX2 = NAN, *oNumberOfSolutions = -1
                   (every real number is a solution)
            if iA == 0 and iB == 0 and iC != 0:
                   *oX1 = *oX2 = NAN, *oNumberOfSolutions = 0
                   (no solution)
            if iA == 0 and iB != 0:
                   *oX1 = -iC/iB, *oX2 = NAN, *oNumberOfSolutions = 1
                   (the equation is linear)
            if iA != 0 and the discriminant is negative:
                   *oX1 = *oX2 = NAN, *oNumberOfSolutions = 0
                   (no real solution)
            if iA != 0 and the discriminant is (numerically) zero:
                   *oX1 = -iB/(2*iA), *oX2 = NAN,
                   *oNumberOfSolutions = 1
            if iA != 0 and the discriminant is strictly positive:
                   *oX1 <= *oX2 are the two real roots, computed
                   according to iCodeMethod, *oNumberOfSolutions = 2 */

void SolveQuadratic(const double iA,
                    const double iB,
                    const double iC,
                    const long iCodeMethod,
                    const double iEpsilon,
                    double *oX1,
                    double *oX2,
                    long *oNumberOfSolutions);

#endif /* MATHEMATICS_H */
