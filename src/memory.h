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
 * This module gathers allocation/deallocation procedures for vectors and
 * matrices of long integers and doubles, kept separate from the
 * algorithms that use them for readability.
 */

#ifndef MEMORY_H
#define MEMORY_H

/* Error codes for this module, prefixed to avoid colliding with the
   similarly-named but differently-valued error codes of other modules
   when both headers are included together */
#define C_MemOk                  0
#define C_MemErrNullPointer      1
#define C_MemErrInvalidSize      2
#define C_MemErrMemoryAllocation 3

/* Allocates a vector of iNumberOfValues long integers, zero-initialized.

   REQUIRE: oVector != NULL, iNumberOfValues > 0
   ENSURE:  *oErrorCode == C_OK  => *oVector points to a newly allocated,
                zero-initialized vector of iNumberOfValues long integers
            *oErrorCode != C_OK  => *oVector == NULL */
void AllocateVectorOfLong(long** oVector, const long iNumberOfValues, long* oErrorCode);

/* Frees a vector allocated by AllocateVectorOfLong and sets *oVector to
   NULL. Safe to call on an already-NULL vector (no-op).

   REQUIRE: oVector != NULL */
void FreeVectorOfLong(long** oVector);

/* Allocates a vector of iNumberOfValues doubles, zero-initialized.

   REQUIRE: oVector != NULL, iNumberOfValues > 0
   ENSURE:  *oErrorCode == C_OK  => *oVector points to a newly allocated,
                zero-initialized vector of iNumberOfValues doubles
            *oErrorCode != C_OK  => *oVector == NULL */
void AllocateVectorOfDouble(double** oVector, const long iNumberOfValues, long* oErrorCode);

/* Frees a vector allocated by AllocateVectorOfDouble and sets *oVector to
   NULL. Safe to call on an already-NULL vector (no-op).

   REQUIRE: oVector != NULL */
void FreeVectorOfDouble(double** oVector);

/* Allocates a matrix of iNumberOfRows x iNumberOfColumns long integers,
   zero-initialized, as an array of row pointers.

   REQUIRE: oMatrix != NULL, iNumberOfRows > 0, iNumberOfColumns > 0
   ENSURE:  *oErrorCode == C_OK  => *oMatrix points to a newly allocated
                matrix, every row zero-initialized
            *oErrorCode != C_OK  => *oMatrix == NULL (any rows already
                allocated before the failure are freed) */
void AllocateMatrixOfLong(long*** oMatrix, const long iNumberOfRows,
                          const long iNumberOfColumns, long* oErrorCode);

/* Frees a matrix allocated by AllocateMatrixOfLong and sets *oMatrix to
   NULL. Safe to call on an already-NULL matrix (no-op).

   REQUIRE: oMatrix != NULL, iNumberOfRows equal to the value used when
                the matrix was allocated */
void FreeMatrixOfLong(long*** oMatrix, const long iNumberOfRows);

/* Allocates a matrix of iNumberOfRows x iNumberOfColumns doubles,
   zero-initialized, as an array of row pointers.

   REQUIRE: oMatrix != NULL, iNumberOfRows > 0, iNumberOfColumns > 0
   ENSURE:  *oErrorCode == C_OK  => *oMatrix points to a newly allocated
                matrix, every row zero-initialized
            *oErrorCode != C_OK  => *oMatrix == NULL (any rows already
                allocated before the failure are freed) */
void AllocateMatrixOfDouble(double*** oMatrix, const long iNumberOfRows,
                            const long iNumberOfColumns, long* oErrorCode);

/* Frees a matrix allocated by AllocateMatrixOfDouble and sets *oMatrix to
   NULL. Safe to call on an already-NULL matrix (no-op).

   REQUIRE: oMatrix != NULL, iNumberOfRows equal to the value used when
                the matrix was allocated */
void FreeMatrixOfDouble(double*** oMatrix, const long iNumberOfRows);

#endif /* MEMORY_H */
