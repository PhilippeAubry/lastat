#include <stddef.h>
#include "monte_carlo.h"
#include "memory.h"
#include "statistics.h"

void ComputeSamplingDistribution_CPS(const long        iSampleSize,
                                  const long        iPopulationSize,
                                  const long*       iB,
                                  const double*     iP,
                                  const long        iStreamIndex,
                                  const long        iNumberOfReplications,
                                  StatisticFunction iStatFunc,
                                  void*             iUserData,
                                  double*           oValues,
                                  long*             oErrorCode)
{
    long  rep;
    long  oCount;
    long  errCode;
    long* sampleIndicator;
    long  memErrCode;

    if (oErrorCode == NULL) {
        return;
    }
    if (iB == NULL || iP == NULL || iStatFunc == NULL || oValues == NULL) {
        *oErrorCode = C_ErrNullPointer;
        return;
    }
    if (iSampleSize <= 0 || iPopulationSize <= 0 || iSampleSize > iPopulationSize
        || iNumberOfReplications <= 0) {
        *oErrorCode = C_ErrInvalidSize;
        return;
    }

    sampleIndicator = NULL;
    AllocateVectorOfLong(&sampleIndicator, iPopulationSize, &memErrCode);
    if (sampleIndicator == NULL) {
        *oErrorCode = C_ErrMemoryAllocation;
        return;
    }

    for (rep = 1; rep <= iNumberOfReplications; rep = rep + 1) {
        GenerateSampleIndicatorSequential_CPS(iSampleSize, iPopulationSize, iB, iP,
                                              sampleIndicator, &oCount, iStreamIndex, &errCode);
        if (errCode != C_OK) {
            FreeVectorOfLong(&sampleIndicator);
            *oErrorCode = errCode;
            return;
        }

        /* sampleIndicator(i), for i = 1..iPopulationSize, is accessed by
           iStatFunc via AT(), consistently with the rest of the kernel */
        AT(oValues, rep) = iStatFunc(sampleIndicator, iPopulationSize, iUserData);
    }

    FreeVectorOfLong(&sampleIndicator);
    *oErrorCode = C_OK;
}
