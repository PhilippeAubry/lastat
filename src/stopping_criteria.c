#include <math.h>
#include <stddef.h>
#include "stopping_criteria.h"

double SumOfAbsoluteErrors(const double* iX,
                            const double* iY,
                            const long    iSize,
                            long*         oErrorCode)
{
    long   i;
    double sum;

    if (iX == NULL || iY == NULL || oErrorCode == NULL) {
        if (oErrorCode != NULL) *oErrorCode = C_ErrNullPointer;
        return 0.0;
    }
    if (iSize <= 0) {
        *oErrorCode = C_ErrInvalidSize;
        return 0.0;
    }

    sum = 0.0;
    for (i = 1; i <= iSize; i = i + 1) {
        sum = sum + fabs(AT(iX, i) - AT(iY, i));
    }

    *oErrorCode = C_OK;
    return sum;
}

double SquareDistanceJeffreysMatusita(const double* iX,
                                       const double* iY,
                                       const long    iSize,
                                       long*         oErrorCode)
{
    long   i;
    double sum;
    double d;

    if (iX == NULL || iY == NULL || oErrorCode == NULL) {
        if (oErrorCode != NULL) *oErrorCode = C_ErrNullPointer;
        return 0.0;
    }
    if (iSize <= 0) {
        *oErrorCode = C_ErrInvalidSize;
        return 0.0;
    }

    sum = 0.0;
    for (i = 1; i <= iSize; i = i + 1) {
        d = sqrt(AT(iX, i)) - sqrt(AT(iY, i));
        sum = sum + d * d;
    }

    *oErrorCode = C_OK;
    return sum;
}

double MaxCriterion(const double* iX,
                     const double* iY,
                     const long    iSize,
                     long*         oErrorCode)
{
    long   i;
    double max_r;
    double r;

    if (iX == NULL || iY == NULL || oErrorCode == NULL) {
        if (oErrorCode != NULL) *oErrorCode = C_ErrNullPointer;
        return 0.0;
    }
    if (iSize <= 0) {
        *oErrorCode = C_ErrInvalidSize;
        return 0.0;
    }

    max_r = 0.0;
    for (i = 1; i <= iSize; i = i + 1) {
        if (AT(iX, i) == 0.0) {
            *oErrorCode = C_ErrDivisionByZero;
            return 0.0;
        }
        r = fabs(AT(iY, i) / AT(iX, i) - 1.0);
        if (r > max_r) {
            max_r = r;
        }
    }

    *oErrorCode = C_OK;
    return max_r;
}

double StoppingCriterion(const double* iX,
                          const double* iY,
                          const long    iSize,
                          const long    iCriterion,
                          long*         oErrorCode)
{
    switch (iCriterion) {
        case C_SumOfAbsoluteErrors:
            return SumOfAbsoluteErrors(iX, iY, iSize, oErrorCode);
        case C_SquareDistanceJeffreysMatusita:
            return SquareDistanceJeffreysMatusita(iX, iY, iSize, oErrorCode);
        case C_MaxCriterion:
            return MaxCriterion(iX, iY, iSize, oErrorCode);
        default:
            if (oErrorCode != NULL) *oErrorCode = C_ErrUnknownCriterion;
            return 0.0;
    }
}
