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
 * estimation, etc.). Functions here should remain small, self-contained,
 * and free of any error-code machinery when they have no failure mode.
 */

#ifndef MATHEMATICS_H
#define MATHEMATICS_H

#include "common.h"


#define C_PRECISION_DEFAULT   C_PRECISION_10

/* REQUIRE: none (defined for any long values)
   ENSURE:  return value = the smaller of iA and iB */
long MinOfTwoLongs(const long iA, const long iB);

/* REQUIRE: none (defined for any double values)
   ENSURE:  return value = the larger of iA and iB */
double MaxOfTwoDoubles(const double iA, const double iB);

/* Tests whether iA and iB are equal within tolerance iEpsilon, using an
   absolute comparison first, then falling back to a relative comparison.
   If iEpsilon <= 0, C_PRECISION_DEFAULT is used in its place, so that callers
   may pass 0 to request the default tolerance.

   REQUIRE: none
   ENSURE:  return value = 1 if |iA - iB| < epsilon
                             or |iA - iB| / max(|iA|, |iB|) < epsilon
            (where epsilon = iEpsilon if iEpsilon > 0, else C_PRECISION_DEFAULT)
            return value = 0 otherwise */
long IsEqual(const double iA, const double iB, const double iEpsilon);

/* Tests whether iValue is close enough to zero, within tolerance iEpsilon.
   If iEpsilon <= 0, C_PRECISION_DEFAULT is used in its place, so that callers
   may pass 0 to request the default tolerance.

   REQUIRE: none
   ENSURE:  return value = 1 if |iValue| < epsilon
            (where epsilon = iEpsilon if iEpsilon > 0, else C_PRECISION_DEFAULT)
            return value = 0 otherwise */
long IsZero(const double iValue, const double iEpsilon);

/* Computes iNumerator modulo iDenominator, using truncation toward zero
   (not toward negative infinity). If the result is close enough to zero
   (within tolerance iEpsilon), 0 is returned exactly. If iEpsilon <= 0,
   C_PRECISION_DEFAULT is used in its place.

   REQUIRE: iDenominator != 0
   ENSURE:  return value = iNumerator - trunc(iNumerator / iDenominator) * iDenominator,
            or 0.0 if that value is close enough to zero */
double Modulo(const double iNumerator, const double iDenominator, const double iEpsilon);

#endif /* MATHEMATICS_H */
