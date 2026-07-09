#include "utilities.h"

void FillVectorOfBoolean(long* ioVector, const long iSize, const long iFillingValue)
{
    long i;

    for (i = 1; i <= iSize; i = i + 1) {
        AT(ioVector, i) = iFillingValue;
    }
}
