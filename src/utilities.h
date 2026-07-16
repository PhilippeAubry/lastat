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
 * This module gathers general-purpose utility procedures that are not
 * mathematical, statistical, or numerical in nature (array filling,
 * and similar bookkeeping operations).
 */

#ifndef UTILITIES_H
#define UTILITIES_H

#include "common.h"

/* Fills a vector with a constant value (0 or 1), 1-based, over iSize
   entries. Used in particular to initialize boolean-like indicator
   vectors (represented as long, with 0 = false, 1 = true).

   REQUIRE: ioVector != NULL, pre-allocated by the caller with size iSize
            iSize > 0
   ENSURE:  ioVector(i) = iFillingValue for i = 1..iSize */

void FillVectorOfBoolean(long* ioVector, const long iSize, const long iFillingValue);

#endif /* UTILITIES_H */
