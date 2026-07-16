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
 * This module gathers stopping criteria: measures of the distance between
 * two vectors of the same size, used to decide when an iterative
 * procedure has converged closely enough to stop. These criteria are
 * generic and not tied to any particular algorithm.
 */

#ifndef STOPPING_CRITERIA_H
#define STOPPING_CRITERIA_H

#include "common.h"

/* Stopping criterion identifiers */

#define C_SumOfAbsoluteErrors             (C_Base_StoppingCriteria + 1)
#define C_SquareDistanceJeffreysMatusita  (C_Base_StoppingCriteria + 2)
#define C_MaxCriterion                    (C_Base_StoppingCriteria + 3)

/* REQUIRE: iX != NULL, iY != NULL, iSize > 0
   ENSURE:  *oErrorCode == C_OK  => return value = sum(|iX(i)-iY(i)|), i=1..iSize
            *oErrorCode != C_OK  => return value = 0.0 (undefined, ignore) */

double SumOfAbsoluteErrors(const double* iX,
                           const double* iY,
                           const long    iSize,
                           long*         oErrorCode);

/* REQUIRE: iX != NULL, iY != NULL, iSize > 0, iX(i) >= 0 and iY(i) >= 0 for all i
   ENSURE:  *oErrorCode == C_OK  => return value = sum((sqrt(iX(i))-sqrt(iY(i)))^2) */

double SquareDistanceJeffreysMatusita(const double* iX,
                                      const double* iY,
                                      const long    iSize,
                                      long*         oErrorCode);

/* REQUIRE: iX != NULL, iY != NULL, iSize > 0, iX(i) != 0 for all i
   ENSURE:  *oErrorCode == C_OK  => return value = max(|iY(i)/iX(i) - 1|)
            *oErrorCode == C_ErrDivisionByZero if some iX(i) == 0 */

double MaxCriterion(const double* iX,
                    const double* iY,
                    const long    iSize,
                    long*         oErrorCode);

/* REQUIRE: iX != NULL, iY != NULL, iSize > 0, iCriterion is a valid criterion constant
   ENSURE:  dispatches to the matching criterion function */

double StoppingCriterion(const double* iX,
                         const double* iY,
                         const long    iSize,
                         const long    iCriterion,
                         long*         oErrorCode);

#endif /* STOPPING_CRITERIA_H */
