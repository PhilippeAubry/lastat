#include <stdlib.h>
#include "memory.h"

void AllocateVectorOfLong(long** oVector, const long iNumberOfValues, long* oErrorCode)
{
    if (oErrorCode == NULL) {
        return;
    }
    if (oVector == NULL) {
        *oErrorCode = C_MemErrNullPointer;
        return;
    }
    if (iNumberOfValues <= 0) {
        *oErrorCode = C_MemErrInvalidSize;
        return;
    }

    *oVector = (long*) calloc((size_t) iNumberOfValues, sizeof(long));
    if (*oVector == NULL) {
        *oErrorCode = C_MemErrMemoryAllocation;
        return;
    }

    *oErrorCode = C_MemOk;
}

void FreeVectorOfLong(long** oVector)
{
    if (oVector == NULL) {
        return;
    }
    if (*oVector == NULL) {
        return;
    }
    free(*oVector);
    *oVector = NULL;
}

void AllocateVectorOfDouble(double** oVector, const long iNumberOfValues, long* oErrorCode)
{
    if (oErrorCode == NULL) {
        return;
    }
    if (oVector == NULL) {
        *oErrorCode = C_MemErrNullPointer;
        return;
    }
    if (iNumberOfValues <= 0) {
        *oErrorCode = C_MemErrInvalidSize;
        return;
    }

    *oVector = (double*) calloc((size_t) iNumberOfValues, sizeof(double));
    if (*oVector == NULL) {
        *oErrorCode = C_MemErrMemoryAllocation;
        return;
    }

    *oErrorCode = C_MemOk;
}

void FreeVectorOfDouble(double** oVector)
{
    if (oVector == NULL) {
        return;
    }
    if (*oVector == NULL) {
        return;
    }
    free(*oVector);
    *oVector = NULL;
}

void AllocateMatrixOfLong(long*** oMatrix, const long iNumberOfRows,
                          const long iNumberOfColumns, long* oErrorCode)
{
    long i;
    long j;

    if (oErrorCode == NULL) {
        return;
    }
    if (oMatrix == NULL) {
        *oErrorCode = C_MemErrNullPointer;
        return;
    }
    if (iNumberOfRows <= 0 || iNumberOfColumns <= 0) {
        *oErrorCode = C_MemErrInvalidSize;
        return;
    }

    /* a vector of row pointers: the size used is sizeof(long*), the size
       of a pointer, not sizeof(long), the size of a value; the two are
       not guaranteed to be the same width on every platform */
    *oMatrix = (long**) calloc((size_t) iNumberOfRows, sizeof(long*));
    if (*oMatrix == NULL) {
        *oErrorCode = C_MemErrMemoryAllocation;
        return;
    }

    for (i = 0; i < iNumberOfRows; i = i + 1) {
        (*oMatrix)[i] = (long*) calloc((size_t) iNumberOfColumns, sizeof(long));
        if ((*oMatrix)[i] == NULL) {
            for (j = 0; j < i; j = j + 1) {
                free((*oMatrix)[j]);
            }
            free(*oMatrix);
            *oMatrix = NULL;
            *oErrorCode = C_MemErrMemoryAllocation;
            return;
        }
    }

    *oErrorCode = C_MemOk;
}

void FreeMatrixOfLong(long*** oMatrix, const long iNumberOfRows)
{
    long i;

    if (oMatrix == NULL) {
        return;
    }
    if (*oMatrix == NULL) {
        return;
    }

    for (i = 0; i < iNumberOfRows; i = i + 1) {
        if ((*oMatrix)[i] != NULL) {
            free((*oMatrix)[i]);
            (*oMatrix)[i] = NULL;
        }
    }

    free(*oMatrix);
    *oMatrix = NULL;
}

void AllocateMatrixOfDouble(double*** oMatrix, const long iNumberOfRows,
                            const long iNumberOfColumns, long* oErrorCode)
{
    long i;
    long j;

    if (oErrorCode == NULL) {
        return;
    }
    if (oMatrix == NULL) {
        *oErrorCode = C_MemErrNullPointer;
        return;
    }
    if (iNumberOfRows <= 0 || iNumberOfColumns <= 0) {
        *oErrorCode = C_MemErrInvalidSize;
        return;
    }

    /* here sizeof(double) and sizeof(double*) happen to coincide on
       64-bit platforms, but sizeof(double*) is used regardless, since
       relying on that coincidence would be incorrect in principle */
    *oMatrix = (double**) calloc((size_t) iNumberOfRows, sizeof(double*));
    if (*oMatrix == NULL) {
        *oErrorCode = C_MemErrMemoryAllocation;
        return;
    }

    for (i = 0; i < iNumberOfRows; i = i + 1) {
        (*oMatrix)[i] = (double*) calloc((size_t) iNumberOfColumns, sizeof(double));
        if ((*oMatrix)[i] == NULL) {
            for (j = 0; j < i; j = j + 1) {
                free((*oMatrix)[j]);
            }
            free(*oMatrix);
            *oMatrix = NULL;
            *oErrorCode = C_MemErrMemoryAllocation;
            return;
        }
    }

    *oErrorCode = C_MemOk;
}

void FreeMatrixOfDouble(double*** oMatrix, const long iNumberOfRows)
{
    long i;

    if (oMatrix == NULL) {
        return;
    }
    if (*oMatrix == NULL) {
        return;
    }

    for (i = 0; i < iNumberOfRows; i = i + 1) {
        if ((*oMatrix)[i] != NULL) {
            free((*oMatrix)[i]);
            (*oMatrix)[i] = NULL;
        }
    }

    free(*oMatrix);
    *oMatrix = NULL;
}
