/*
 * r_helpers.h
 *
 * Small conversion helpers shared by the R wrapper files. R has no native
 * "long" vector type (only 32-bit integer vectors), and "long" itself is
 * not guaranteed to be the same width as R's "int" on every platform,
 * so long arrays are converted element by element rather than by
 * reinterpreting memory directly.
 */

#ifndef R_HELPERS_H
#define R_HELPERS_H

#include <R.h>
#include <Rinternals.h>

/* Allocates a new long array (via malloc) and copies the values of the R
   integer or numeric vector x into it. The caller is responsible for
   freeing the returned array. Raises an R error if x is not numeric. */

long* AllocLongFromRVector(SEXP x);

/* Allocates a new R integer vector of the given size and copies the
   values of the long array arr into it. */

SEXP RIntegerVectorFromLong(const long* arr, const long size);

/* Allocates a new R logical vector of the given size from a long array
   holding 0/1 values. */

SEXP RLogicalVectorFromLong(const long* arr, const long size);

#endif /* R_HELPERS_H */
