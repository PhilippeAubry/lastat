#include <math.h>
#include <stddef.h>
#include <stdlib.h>
#include "sampling.h"
#include "stopping_criteria.h"
#include "random.h"
#include "utilities.h"
#include "memory.h"

long CardinalityOfDrawingProbabilitiesTable(const long iSampleSize,
                                            const long iPopulationSize,
                                            long*      oErrorCode)
{
    if (oErrorCode == NULL) {
        return 0;
    }
    if (iPopulationSize < 2) {
        *oErrorCode = C_ErrInvalidPopulationSize;
        return -1;
    }
    if (iSampleSize < 1 || iSampleSize > iPopulationSize) {
        *oErrorCode = C_ErrInvalidSampleSize;
        return -1;
    }

    *oErrorCode = C_OK;
    return iSampleSize * (2 * iPopulationSize - iSampleSize + 1) / 2;
}

void ComputeDrawingProbabilitiesRobust_CPS(const long    iSampleSize,
                                           const long    iPopulationSize,
                                           const double* iW,
                                           long*         oB,
                                           double*       oP,
                                           long*         oErrorCode)
{
    long    i;
    long    z;
    long    k;
    long    k1;
    long    k2;
    long    j;
    long    Card;
    double  s;
    double  gW;
    double* log_w;
    double* log_e;
    long    memErrCode;

    if (oErrorCode == NULL) {
        return;
    }
    if (iW == NULL || oB == NULL || oP == NULL) {
        *oErrorCode = C_ErrNullPointer;
        return;
    }
    if (iPopulationSize < 2) {
        *oErrorCode = C_ErrInvalidPopulationSize;
        return;
    }
    if (iSampleSize < 1 || iSampleSize > iPopulationSize) {
        *oErrorCode = C_ErrInvalidSampleSize;
        return;
    }

    log_w = NULL;
    log_e = NULL;

    Card = CardinalityOfDrawingProbabilitiesTable(iSampleSize, iPopulationSize, oErrorCode);
    if (*oErrorCode != C_OK) {
        return;
    }

    AllocateVectorOfDouble(&log_w, iPopulationSize, &memErrCode);
    if (log_w == NULL) {
        *oErrorCode = C_ErrMemoryAllocation;
        return;
    }

    /* log of the odds, with a validity check since Log requires a
       strictly positive argument */
    for (i = 1; i <= iPopulationSize; i = i + 1) {
        if (AT(iW, i) < 1.0) {
            FreeVectorOfDouble(&log_w);
            *oErrorCode = C_ErrInvalidOdd;
            return;
        }
        AT(log_w, i) = log(AT(iW, i));
    }

    /* table of column bounds */
    i = 0;
    for (z = 1; z <= iSampleSize - 1; z = z + 1) {
        AT(oB, z) = i;
        i = i + (iPopulationSize - z + 1);
    }
    AT(oB, iSampleSize) = i;

    AllocateVectorOfDouble(&log_e, Card, &memErrCode);
    if (log_e == NULL) {
        FreeVectorOfDouble(&log_w);
        *oErrorCode = C_ErrMemoryAllocation;
        return;
    }

    /* initialization of the first column (z = 1) */
    gW = AT(iW, iPopulationSize);
    AT(log_e, iPopulationSize) = log(gW);
    /* last value in the first column of P */
    AT(oP, iPopulationSize) = 1.0;
    /* browse the rest of the first column */
    for (i = iPopulationSize - 1; i >= 1; i = i - 1) {
        gW = gW + AT(iW, i);
        AT(log_e, i) = log(gW);
        AT(oP, i) = exp(AT(log_w, i) - AT(log_e, i));
    }

    s = AT(log_w, iPopulationSize);
    /* browse the rest of the antidiagonal */
    for (i = iPopulationSize - 1; i >= iPopulationSize - iSampleSize + 1; i = i - 1) {
        /* current column */
        z = iPopulationSize - i + 1;
        /* entry in the one-dimensional arrays log_e and oP */
        k = AT(oB, z) + i;
        s = s + AT(log_w, i);
        AT(log_e, k) = s;
        /* antidiagonal of P */
        AT(oP, k) = 1.0;
    }

    /* remaining entries, by recurrence, in log scale */
    for (i = iPopulationSize - 2; i >= 1; i = i - 1) {
        /* columns beyond n are useless */
        for (z = 2; z <= MinOfTwoLongs(iPopulationSize - i, iSampleSize); z = z + 1) {
            j = i + 1;
            k = AT(oB, z) + i;
            k1 = AT(oB, z - 1) + j;
            k2 = AT(oB, z) + j;
            /* algebraic expression: log_e(k) = log_w(i) + log_e(k1)
                                                 + log(1 + exp(log_e(k2) - log_w(i) - log_e(k1)))
               log1p is used instead of log(1.0 + ...) to preserve precision
               when the argument of exp(...) is close to zero, which becomes
               significant for large N */
            AT(log_e, k) = AT(log_w, i) + AT(log_e, k1)
                           + log1p(exp(AT(log_e, k2) - AT(log_w, i) - AT(log_e, k1)));
            AT(oP, k) = exp(AT(log_w, i) + AT(log_e, k1) - AT(log_e, k));
        }
    }

    FreeVectorOfDouble(&log_w);
    FreeVectorOfDouble(&log_e);
    *oErrorCode = C_OK;
}

void ComputeCIPFromDrawingProbabilities_CPS(const long    iSampleSize,
                                         const long    iPopulationSize,
                                         const long*   iB,
                                         const double* iP,
                                         double*       oCIP,
                                         long*         oErrorCode)
{
    long    i;
    long    j;
    long    k;
    long    ell;
    long    Card;
    double  c;
    double* r;
    long    memErrCode;

    if (oErrorCode == NULL) {
        return;
    }
    if (iB == NULL || iP == NULL || oCIP == NULL) {
        *oErrorCode = C_ErrNullPointer;
        return;
    }
    if (iPopulationSize < 2) {
        *oErrorCode = C_ErrInvalidPopulationSize;
        return;
    }
    if (iSampleSize < 1 || iSampleSize > iPopulationSize) {
        *oErrorCode = C_ErrInvalidSampleSize;
        return;
    }

    r = NULL;
    Card = iSampleSize * (2 * iPopulationSize - iSampleSize + 1) / 2;

    AllocateVectorOfDouble(&r, Card, &memErrCode);
    if (r == NULL) {
        *oErrorCode = C_ErrMemoryAllocation;
        return;
    }

    /* column n, row 1 */
    k = AT(iB, iSampleSize) + 1;
    /* initialization */
    AT(r, k) = 1.0;
    for (j = 1; j <= iSampleSize - 1; j = j + 1) {
        /* column j, row 1 */
        k = AT(iB, j) + 1;
        /* initialization */
        AT(r, k) = 0.0;
    }

    /* backward recurrence over columns, forward over rows within a column */
    for (j = iSampleSize; j >= 1; j = j - 1) {
        for (i = 2; i <= iPopulationSize - j + 1; i = i + 1) {
            /* column j, row (i-1) */
            k = AT(iB, j) + i - 1;
            c = AT(r, k) * (1.0 - AT(iP, k));
            k = k + 1;
            if (j == iSampleSize) {
                AT(r, k) = c;
            } else {
                /* column (j+1), row (i-1) */
                ell = AT(iB, j + 1) + i - 1;
                AT(r, k) = c + AT(r, ell) * AT(iP, ell);
            }
        }
    }

    /* inclusion probability of each unit, summed over the columns in which it can appear */
    for (i = 1; i <= iPopulationSize; i = i + 1) {
        AT(oCIP, i) = 0.0;
        for (j = 1; j <= MinOfTwoLongs(iSampleSize, iPopulationSize - i + 1); j = j + 1) {
            /* column j, row i */
            k = AT(iB, j) + i;
            AT(oCIP, i) = AT(oCIP, i) + AT(iP, k) * AT(r, k);
        }
    }

    FreeVectorOfDouble(&r);
    *oErrorCode = C_OK;
}

void ComputeCIP_CPS(const double* iW,
                 const long    iPopulationSize,
                 const long    iSampleSize,
                 double*       oCIP,
                 long*         oIsAborted,
                 const double  iEpsilon,
                 long*         oErrorCode)
{
    double* p;
    long*   b;
    long    i;
    double  sum;
    long    Card;
    long    localErrorCode;
    long    memErrCode;

    if (oErrorCode == NULL) {
        return;
    }
    if (iW == NULL || oCIP == NULL || oIsAborted == NULL) {
        *oErrorCode = C_ErrNullPointer;
        return;
    }
    if (iPopulationSize < 2) {
        *oErrorCode = C_ErrInvalidPopulationSize;
        return;
    }
    if (iSampleSize < 1 || iSampleSize > iPopulationSize) {
        *oErrorCode = C_ErrInvalidSampleSize;
        return;
    }

    p = NULL;
    b = NULL;

    Card = CardinalityOfDrawingProbabilitiesTable(iSampleSize, iPopulationSize, &localErrorCode);
    if (localErrorCode != C_OK) {
        *oErrorCode = localErrorCode;
        return;
    }

    AllocateVectorOfDouble(&p, Card, &memErrCode);
    if (p == NULL) {
        *oErrorCode = C_ErrMemoryAllocation;
        return;
    }

    AllocateVectorOfLong(&b, iSampleSize, &memErrCode);
    if (b == NULL) {
        FreeVectorOfDouble(&p);
        *oErrorCode = C_ErrMemoryAllocation;
        return;
    }

    /* numerically stable method */

    /* drawing probabilities of the sequential sampling algorithm */
    ComputeDrawingProbabilitiesRobust_CPS(iSampleSize, iPopulationSize, iW, b, p, &localErrorCode);
    if (localErrorCode != C_OK) {
        FreeVectorOfDouble(&p);
        FreeVectorOfLong(&b);
        *oErrorCode = localErrorCode;
        return;
    }

    /* conditional inclusion probabilities derived from the drawing probabilities */
    ComputeCIPFromDrawingProbabilities_CPS(iSampleSize, iPopulationSize, b, p, oCIP, &localErrorCode);
    if (localErrorCode != C_OK) {
        FreeVectorOfDouble(&p);
        FreeVectorOfLong(&b);
        *oErrorCode = localErrorCode;
        return;
    }

    FreeVectorOfDouble(&p);
    FreeVectorOfLong(&b);

    /* validation of the result */
    *oIsAborted = 0;
    sum = 0.0;
    for (i = 1; i <= iPopulationSize; i = i + 1) {
        if (AT(oCIP, i) < 0.0 || AT(oCIP, i) > 1.0) {
            *oIsAborted = 1;
            *oErrorCode = C_OK;
            return;
        }
        sum = sum + AT(oCIP, i);
    }

    if (IsEqual(sum, (double) iSampleSize, iEpsilon)) {
        *oIsAborted = 0;
    } else {
        *oIsAborted = 1;
    }

    *oErrorCode = C_OK;
}

void ComputeUIP_CPS(const double* iPi,
                    const long    iPopulationSize,
                    const long    iSampleSize,
                    double*       oTildePi,
                    const long    iCriterion,
                    long*         oNumberOfIterations,
                    long*         oIsAborted,
                    const double  iEpsilon,
                    long*         oErrorCode)
{
    long    i;
    double* gT1;
    double* gT2;
    double* pCurrent;
    double* pNext;
    double* pTemp;
    double* W;
    double* CurrentPi;
    double  criterion;
    double  s;
    long    localErrorCode;
    long    memErrCode;

    if (oErrorCode == NULL) {
        return;
    }
    if (iPi == NULL || oTildePi == NULL || oNumberOfIterations == NULL || oIsAborted == NULL) {
        *oErrorCode = C_ErrNullPointer;
        return;
    }
    if (iPopulationSize < 2) {
        *oErrorCode = C_ErrInvalidPopulationSize;
        return;
    }
    if (iSampleSize < 1 || iSampleSize > iPopulationSize) {
        *oErrorCode = C_ErrInvalidSampleSize;
        return;
    }

    gT1 = NULL;
    gT2 = NULL;
    W = NULL;
    CurrentPi = NULL;

    AllocateVectorOfDouble(&gT1, iPopulationSize, &memErrCode);
    if (gT1 == NULL) {
        *oErrorCode = C_ErrMemoryAllocation;
        return;
    }
    AllocateVectorOfDouble(&gT2, iPopulationSize, &memErrCode);
    if (gT2 == NULL) {
        FreeVectorOfDouble(&gT1);
        *oErrorCode = C_ErrMemoryAllocation;
        return;
    }
    AllocateVectorOfDouble(&W, iPopulationSize, &memErrCode);
    if (W == NULL) {
        FreeVectorOfDouble(&gT1);
        FreeVectorOfDouble(&gT2);
        *oErrorCode = C_ErrMemoryAllocation;
        return;
    }
    AllocateVectorOfDouble(&CurrentPi, iPopulationSize, &memErrCode);
    if (CurrentPi == NULL) {
        FreeVectorOfDouble(&gT1);
        FreeVectorOfDouble(&gT2);
        FreeVectorOfDouble(&W);
        *oErrorCode = C_ErrMemoryAllocation;
        return;
    }

    /* initializing the unconditional probabilities */

    for (i = 1; i <= iPopulationSize; i = i + 1) {
        AT(gT1, i) = AT(iPi, i);
    }

    pCurrent = gT1;
    pNext = gT2;

    *oNumberOfIterations = 0;
    while (1) {
        *oNumberOfIterations = *oNumberOfIterations + 1;

        /* W is the array of current odds */

        for (i = 1; i <= iPopulationSize; i = i + 1) {
            AT(W, i) = AT(pCurrent, i) / (1.0 - AT(pCurrent, i));
        }

        /* from the odds in W, return the corresponding vector of conditional inclusion probabilities */

        ComputeCIP_CPS(W, iPopulationSize, iSampleSize, CurrentPi, oIsAborted, iEpsilon, &localErrorCode);
        if (localErrorCode != C_OK) {
            FreeVectorOfDouble(&gT1);
            FreeVectorOfDouble(&gT2);
            FreeVectorOfDouble(&W);
            FreeVectorOfDouble(&CurrentPi);
            *oErrorCode = localErrorCode;
            return;
        }
        if (*oIsAborted) {
            FreeVectorOfDouble(&gT1);
            FreeVectorOfDouble(&gT2);
            FreeVectorOfDouble(&W);
            FreeVectorOfDouble(&CurrentPi);
            *oErrorCode = C_OK;
            return;
        }

        /* consistency check: signals an internal inconsistency via an
           explicit error code rather than continuing silently */

        s = 0.0;
        for (i = 1; i <= iPopulationSize; i = i + 1) {
            s = s + AT(CurrentPi, i);
        }
        if (!IsEqual(s, (double) iSampleSize, iEpsilon)) {
            FreeVectorOfDouble(&gT1);
            FreeVectorOfDouble(&gT2);
            FreeVectorOfDouble(&W);
            FreeVectorOfDouble(&CurrentPi);
            *oErrorCode = C_ErrInternalInconsistency;
            return;
        }

        /* compute the stopping criterion criterion, which evaluates the discrepancy between the current and
           target conditional inclusion probabilities */

        criterion = StoppingCriterion(iPi, CurrentPi, iPopulationSize, iCriterion, &localErrorCode);
        if (localErrorCode != C_OK) {
            FreeVectorOfDouble(&gT1);
            FreeVectorOfDouble(&gT2);
            FreeVectorOfDouble(&W);
            FreeVectorOfDouble(&CurrentPi);
            *oErrorCode = localErrorCode;
            return;
        }
        if (IsZero(criterion, iEpsilon)) {
            break;
        }

        /* updating: write into the other slot, then swap */

        for (i = 1; i <= iPopulationSize; i = i + 1) {
            AT(pNext, i) = AT(pCurrent, i) + AT(iPi, i) - AT(CurrentPi, i);
        }
        pTemp = pCurrent;
        pCurrent = pNext;
        pNext = pTemp;
    }

    for (i = 1; i <= iPopulationSize; i = i + 1) {
        AT(oTildePi, i) = AT(pCurrent, i);
    }

    FreeVectorOfDouble(&gT1);
    FreeVectorOfDouble(&gT2);
    FreeVectorOfDouble(&W);
    FreeVectorOfDouble(&CurrentPi);
    *oIsAborted = 0;
    *oErrorCode = C_OK;
}

void ComputeJointCIP_CPS(const double* iPi,
                         const double* iW,
                         const long    iPopulationSize,
                         const long    iSampleSize,
                         double*       oPij,
                         long*         oErrorCode)
{
    long   i;
    long   j;
    long   k;
    long   m;
    double s;
    double cc;
    long   hasTie;
    double f;
    long*  list;
    long   nList;
    long   memErrCode;

    if (oErrorCode == NULL) {
        return;
    }
    if (iPi == NULL || iW == NULL || oPij == NULL) {
        *oErrorCode = C_ErrNullPointer;
        return;
    }
    if (iPopulationSize < 2) {
        *oErrorCode = C_ErrInvalidPopulationSize;
        return;
    }
    if (iSampleSize < 1 || iSampleSize > iPopulationSize) {
        *oErrorCode = C_ErrInvalidSampleSize;
        return;
    }

    list = NULL;
    AllocateVectorOfLong(&list, iPopulationSize, &memErrCode);
    if (list == NULL) {
        *oErrorCode = C_ErrMemoryAllocation;
        return;
    }

    for (i = 1; i <= iPopulationSize; i = i + 1) {
        AT2(oPij, i, i, iPopulationSize) = AT(iPi, i);
    }

    /* initializing an empty list */
    nList = 0;
    for (i = 1; i <= iPopulationSize - 1; i = i + 1) {
        hasTie = 0;
        for (j = i + 1; j <= iPopulationSize; j = j + 1) {
            /* 0.0 requests the default tolerance */
            if (IsEqual(AT(iW, i), AT(iW, j), 0.0)) {
                /* identify current identical pair */
                hasTie = 1;
                AT2(oPij, i, j, iPopulationSize) = -1.0;
                /* the mirrored entry (j, i) is not set here: not useful yet,
                   it is resolved later when row i is processed below */
            } else {
                /* (w_j - w_i) is not zero */
                AT2(oPij, i, j, iPopulationSize) =
                    (AT(iW, j) * AT(iPi, i) - AT(iW, i) * AT(iPi, j)) / (AT(iW, j) - AT(iW, i));
                /* the matrix is symmetric */
                AT2(oPij, j, i, iPopulationSize) = AT2(oPij, i, j, iPopulationSize);
            }
        }
        if (hasTie) {
            nList = nList + 1;
            AT(list, nList) = i;
        }
    }

    if (nList > 0) {
        f = (double) (iSampleSize - 1);
        for (k = 1; k <= nList; k = k + 1) {
            i = AT(list, k);
            s = 0.0;
            m = 0;
            for (j = 1; j <= iPopulationSize; j = j + 1) {
                if (j != i) {
                    if (AT2(oPij, i, j, iPopulationSize) < 0.0) {
                        /* identical pair */
                        m = m + 1;
                    } else {
                        /* different, accumulate the sum */
                        s = s + AT2(oPij, i, j, iPopulationSize);
                    }
                }
            }
            /* m is not zero */
            cc = (f * AT(iPi, i) - s) / (double) m;
            for (j = i + 1; j <= iPopulationSize; j = j + 1) {
                if (AT2(oPij, i, j, iPopulationSize) < 0.0) {
                    /* identical pair */
                    AT2(oPij, i, j, iPopulationSize) = cc;
                    /* the matrix is symmetric */
                    AT2(oPij, j, i, iPopulationSize) = cc;
                }
            }
        }
    }

    FreeVectorOfLong(&list);
    *oErrorCode = C_OK;
}

void GenerateSampleIndicatorSequential_CPS(const long    iSampleSize,
                                           const long    iPopulationSize,
                                           const long*   iB,
                                           const double* iP,
                                           long*         oSampleIndicator,
                                           long*         oCount,
                                           const long    iStreamIndex,
                                           long*         oErrorCode)
{
    long   i;
    long   z;
    long   k;
    double e;

    if (oErrorCode == NULL) {
        return;
    }
    if (iB == NULL || iP == NULL || oSampleIndicator == NULL || oCount == NULL) {
        *oErrorCode = C_ErrNullPointer;
        return;
    }
    if (iPopulationSize < 2) {
        *oErrorCode = C_ErrInvalidPopulationSize;
        return;
    }
    if (iSampleSize < 1 || iSampleSize > iPopulationSize) {
        *oErrorCode = C_ErrInvalidSampleSize;
        return;
    }

    FillVectorOfBoolean(oSampleIndicator, iPopulationSize, 0);

    z = iSampleSize;
    for (i = 1; i <= iPopulationSize; i = i + 1) {
        if (i == iPopulationSize - z + 1) {
            /* the drawing probability is 1 on the antidiagonal */
            AT(oSampleIndicator, i) = 1;
        } else {
            /* an entry in the one-dimensional array iP */
            k = AT(iB, z) + i;
            /* draw a random number uniformly distributed between 0 and 1 */
            e = RandomUniform(iStreamIndex);
            if (e < AT(iP, k)) {
                AT(oSampleIndicator, i) = 1;
            } else {
                AT(oSampleIndicator, i) = 0;
            }
        }
        if (AT(oSampleIndicator, i)) {
            z = z - 1;
            if (z == 0) {
                *oCount = i;
                *oErrorCode = C_OK;
                return;
            }
        }
    }

    /* under a correctly computed drawing probabilities table, the loop
       always exits early above once z reaches 0; reaching this point
       would indicate an inconsistency in iB / iP */
    *oErrorCode = C_ErrInternalInconsistency;
}

void ComputeInclusionProbabilitiesFromSizeVariable(const double* iSizeVariable,
                                                   const long    iPopulationSize,
                                                   const long    iSampleSize,
                                                   long*         oLowerBound,
                                                   long*         oUpperBound,
                                                   long*         oActualPopulationSize,
                                                   long*         oActualSampleSize,
                                                   double*       oPi,
                                                   long*         oIsAborted,
                                                   long*         oErrorCode)
{
    long   i;
    long   lowerBound;
    long   upperBound;
    long   actualSampleSize;
    long   exitLoop;
    double sum;

    if (oErrorCode == NULL) {
        return;
    }
    if (iSizeVariable == NULL || oLowerBound == NULL || oUpperBound == NULL ||
        oActualPopulationSize == NULL || oActualSampleSize == NULL ||
        oPi == NULL || oIsAborted == NULL) {
        *oErrorCode = C_ErrNullPointer;
        return;
    }
    if (iPopulationSize < 2) {
        *oErrorCode = C_ErrInvalidPopulationSize;
        return;
    }
    if (iSampleSize < 1 || iSampleSize > iPopulationSize) {
        *oErrorCode = C_ErrInvalidSampleSize;
        return;
    }

    /* lower bound: first index with a strictly positive size, exploiting
       the fact that iSizeVariable is sorted in non-decreasing order */
    lowerBound = 0;
    for (i = 1; i <= iPopulationSize; i = i + 1) {
        if (AT(iSizeVariable, i) > 0.0) {
            lowerBound = i;
            break;
        }
    }

    upperBound = iPopulationSize;
    if (upperBound - lowerBound + 1 < iSampleSize) {
        *oLowerBound = lowerBound;
        *oUpperBound = upperBound;
        *oIsAborted = 1;
        *oErrorCode = C_OK;
        return;
    }

    actualSampleSize = iSampleSize;
    do {
        sum = 0.0;
        for (i = lowerBound; i <= upperBound; i = i + 1) {
            sum = sum + AT(iSizeVariable, i);
        }
        for (i = lowerBound; i <= upperBound; i = i + 1) {
            AT(oPi, i) = AT(iSizeVariable, i) / sum * (double) actualSampleSize;
        }
        /* the size variable is sorted in non-decreasing order, so the
           largest probability in the current pool is necessarily at the
           current upper bound */
        if (AT(oPi, upperBound) >= 1.0) {
            upperBound = upperBound - 1;
            actualSampleSize = actualSampleSize - 1;
            exitLoop = 0;
        } else {
            exitLoop = 1;
        }
    } while (!exitLoop && (actualSampleSize != 0));

    if (lowerBound > 1) {
        for (i = 1; i <= lowerBound - 1; i = i + 1) {
            AT(oPi, i) = 0.0;
        }
    }
    if (upperBound < iPopulationSize) {
        for (i = upperBound + 1; i <= iPopulationSize; i = i + 1) {
            AT(oPi, i) = 1.0;
        }
    }

    *oLowerBound = lowerBound;
    *oUpperBound = upperBound;
    *oActualPopulationSize = upperBound - lowerBound + 1;
    *oActualSampleSize = actualSampleSize;
    *oIsAborted = 0;
    *oErrorCode = C_OK;
}

double SamplingVarianceMean(const long    iSampleSize,
                            const long    iPopulationSize,
                            const double* iY,
                            const double* iPik,
                            const double* iPikl,
                            long*         oErrorCode)
{
    long   i;
    long   j;
    double sum;
    double d;

    if (oErrorCode == NULL) {
        return 0.0;
    }
    if (iY == NULL || iPik == NULL || iPikl == NULL) {
        *oErrorCode = C_ErrNullPointer;
        return NAN;
    }
    if (iPopulationSize < 2) {
        *oErrorCode = C_ErrInvalidPopulationSize;
        return NAN;
    }
    if (iSampleSize < 1 || iSampleSize > iPopulationSize) {
        *oErrorCode = C_ErrInvalidSampleSize;
        return NAN;
    }

    sum = 0.0;
    for (i = 1; i <= iPopulationSize - 1; i = i + 1) {
        for (j = i + 1; j <= iPopulationSize; j = j + 1) {
            d = AT(iY, i) - AT(iY, j);
            sum = sum + (AT(iPik, i) * AT(iPik, j) - AT2(iPikl, i, j, iPopulationSize)) * d * d;
        }
    }

    *oErrorCode = C_OK;
    return sum / ((double) iSampleSize * (double) iSampleSize);
}

/* Validates iSampleSize (if provided), iBeta2, iCV0 (if provided) and
   iMu2 (if provided) against their shared REQUIRE domain for
   infinite-population (IID) formulas.
   REQUIRE: iSampleSize == NULL, or *iSampleSize >= 2
            iBeta2 >= 1
            iCV0 == NULL, or *iCV0 > 0
            iMu2 == NULL, or *iMu2 > 0
   ENSURE:  *oErrorCode == C_OK if all the above hold, else the first
                   violated constraint's error code
                   (C_ErrInvalidSampleSize, C_ErrInvalidKurtosis,
                   C_ErrInvalidCV, or C_ErrInvalidMu2) */

/* last updated : 2026-09-03 */

static void CheckDomain_IID(const double* iSampleSize,
                            const double  iBeta2,
                            const double* iCV0,
                            const double* iMu2,
                            long*         oErrorCode)
{
    if (oErrorCode == NULL) {
        return;
    }
    if (iSampleSize != NULL) {
        if (*iSampleSize < 2.0) {
            *oErrorCode = C_ErrInvalidSampleSize;
            return;
        }
    }
    if (iBeta2 < 1.0) {
        *oErrorCode = C_ErrInvalidKurtosis;
        return;
    }
    if (iCV0 != NULL) {
        if (*iCV0 <= 0.0) {
            *oErrorCode = C_ErrInvalidCV;
            return;
        }
    }
    if (iMu2 != NULL) {
        if (*iMu2 <= 0.0) {
            *oErrorCode = C_ErrInvalidMu2;
            return;
        }
    }
    *oErrorCode = C_OK;
}

/* Validates iPopulationSize, iSampleSize (if provided), iKurtosis, iCV0
   (if provided) and iMu2 (if provided) against their shared REQUIRE
   domain for finite-population SRSWR/SRSWOR formulas,
   finite-population framework or superpopulation framework.

   The upper bound on sampleSize (iSampleSize <= iPopulationSize)
   applies only under SRSWOR (iCodeSamplingMethod == C_SRSWOR) and
   only when iSampleSize is provided; under SRSWR, sampling with
   replacement, no such bound exists.

   The upper bound on kurtosis (iKurtosis <= b2Max, the maximum kurtosis
   attainable by a finite population of size iPopulationSize) applies
   only under the finite-population framework
   (iCodeFramework == C_FinitePopulationFramework); under the
   superpopulation framework, only iKurtosis >= 1 is required.

   REQUIRE: iPopulationSize >= 4 (integer)
            iSampleSize == NULL, or *iSampleSize >= 2
            (iCodeSamplingMethod == C_SRSWOR and iSampleSize != NULL)
                   => *iSampleSize <= iPopulationSize
            iCodeFramework == C_FinitePopulationFramework =>
                   1 <= iKurtosis <= (iPopulationSize^2 - 3*iPopulationSize + 3) / (iPopulationSize - 1)
            iCodeFramework != C_FinitePopulationFramework => iKurtosis >= 1
            iCV0 == NULL, or *iCV0 > 0
            iMu2 == NULL, or *iMu2 > 0
   ENSURE:  *oErrorCode == C_OK if all the above hold, else the first
                   violated constraint's error code
                   (C_ErrInvalidPopulationSize, C_ErrInvalidSampleSize,
                   C_ErrInvalidKurtosis, C_ErrInvalidCV, or
                   C_ErrInvalidMu2) */

/* last updated : 2026-09-03 */

static void CheckDomain_FinitePopulation(const double  iPopulationSize,
                                         const double* iSampleSize,
                                         const double  iKurtosis,
                                         const double* iCV0,
                                         const double* iMu2,
                                         const long    iCodeSamplingMethod,
                                         const long    iCodeFramework,
                                         long*         oErrorCode)
{
    double b2Max;

    if (oErrorCode == NULL) {
        return;
    }
    if (iPopulationSize != floor(iPopulationSize) || iPopulationSize < 4.0) {
        *oErrorCode = C_ErrInvalidPopulationSize;
        return;
    }
    if (iSampleSize != NULL) {
        if (*iSampleSize < 2.0) {
            *oErrorCode = C_ErrInvalidSampleSize;
            return;
        }
        if (iCodeSamplingMethod == C_SRSWOR) {
            if (*iSampleSize > iPopulationSize) {
                *oErrorCode = C_ErrInvalidSampleSize;
                return;
            }
        }
    }

    if (iCodeFramework == C_FinitePopulationFramework) {
        b2Max = (iPopulationSize * iPopulationSize - 3.0 * iPopulationSize + 3.0) / (iPopulationSize - 1.0);
        if (iKurtosis < 1.0 || iKurtosis > b2Max) {
            *oErrorCode = C_ErrInvalidKurtosis;
            return;
        }
    } else {
        if (iKurtosis < 1.0) {
            *oErrorCode = C_ErrInvalidKurtosis;
            return;
        }
    }

    if (iCV0 != NULL) {
        if (*iCV0 <= 0.0) {
            *oErrorCode = C_ErrInvalidCV;
            return;
        }
    }

    if (iMu2 != NULL) {
        if (*iMu2 <= 0.0) {
            *oErrorCode = C_ErrInvalidMu2;
            return;
        }
    }

    *oErrorCode = C_OK;
}

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 2 */

/* last updated : 2026-09-03 */

double VarS2_IID(const double iSampleSize,
                 const double iBeta2,
                 const double iMu2,
                 long*        oErrorCode)
{

    if (oErrorCode == NULL) {
        return NAN;
    }

    CheckDomain_IID(&iSampleSize, iBeta2, NULL, &iMu2, oErrorCode);

    if (*oErrorCode != C_OK) {
       return NAN;
    }

    return (1.0 / iSampleSize) * (iBeta2 - (iSampleSize - 3.0) / (iSampleSize - 1.0)) * iMu2 * iMu2;
}

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 3 */

/* last updated : 2026-09-03 */

double CV_S2_IID(const double iSampleSize,
                  const double iBeta2,
                  long*        oErrorCode)
{
    double relVar;

    if (oErrorCode == NULL) {
        return NAN;
    }

    CheckDomain_IID(&iSampleSize, iBeta2, NULL, NULL, oErrorCode);

    if (*oErrorCode != C_OK) {
       return NAN;
    }

    relVar = (1.0 / iSampleSize) * (iBeta2 - (iSampleSize - 3.0) / (iSampleSize - 1.0));

    return sqrt(relVar);
}

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 4 */

/* last updated : 2026-09-03 */

double SampleSizeVarQuadraticSolver_IID(const double iBeta2,
                                        const double iCV0,
                                        const double iEpsilon,
                                        long*        oErrorCode)
{
    double a, b, c;
    double cv02;
    double x1, x2;
    long numberOfSolutions;

    if (oErrorCode == NULL) {
        return NAN;
    }

    CheckDomain_IID(NULL, iBeta2, &iCV0, NULL, oErrorCode);

    if (*oErrorCode != C_OK) {
        return NAN;
    }

    cv02 = iCV0 * iCV0;
    a = 1.0;
    b = -(1.0 + (iBeta2 - 1.0) / cv02);
    c = (iBeta2 - 3.0) / cv02;

    SolveQuadratic(a, b, c, C_QuadraticSolverDefault, iEpsilon, &x1, &x2, &numberOfSolutions);

    return x2;
}

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 5 */

/* last updated : 2026-09-03 */

double VarS2_SRSWR(const double iPopulationSize,
	               const double iSampleSize,
                   const double iB2,
                   const double iMu2,
                   long*        oErrorCode)
{
    if (oErrorCode == NULL) {
        return NAN;
    }

	CheckDomain_FinitePopulation(iPopulationSize, &iSampleSize, iB2, NULL, &iMu2, C_SRSWR, C_FinitePopulationFramework, oErrorCode);

    if (*oErrorCode != C_OK) {
       return NAN;
    }

    return (1.0 / iSampleSize) * (iB2 - (iSampleSize - 3.0) / (iSampleSize - 1.0)) * iMu2 * iMu2;
}

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 6 */

/* last updated : 2026-09-03 */

double CV_S2_SRSWR(const double iPopulationSize,
                    const double iSampleSize,
                    const double iB2,
                    long*        oErrorCode)
{
    double aux;
    double relVar;

    if (oErrorCode == NULL) {
        return NAN;
    }

	CheckDomain_FinitePopulation(iPopulationSize, &iSampleSize, iB2, NULL, NULL, C_SRSWR, C_FinitePopulationFramework, oErrorCode);

    if (*oErrorCode != C_OK) {
       return NAN;
    }

	aux = (iPopulationSize - 1.0) / iPopulationSize;
    relVar = (1.0 / iSampleSize) * aux * aux * (iB2 - (iSampleSize - 3.0) / (iSampleSize - 1.0));

    return sqrt(relVar);
}

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 7 */

/* last updated : 2026-09-03 */

double SampleSizeVarQuadraticSolver_SRSWR(const double iPopulationSize,
                                          const double iB2,
                                          const double iCV0,
                                          const double iEpsilon,
                                          long*        oErrorCode)
{
    double a, b, c;
    double cv02;
    double aux;
    double x1, x2;
    long numberOfSolutions;

    if (oErrorCode == NULL) {
        return NAN;
    }

    CheckDomain_FinitePopulation(iPopulationSize, NULL, iB2, &iCV0, NULL, C_SRSWR, C_FinitePopulationFramework, oErrorCode);

    if (*oErrorCode != C_OK) {
       return NAN;
    }

    cv02 = iCV0 * iCV0;
    aux = (iPopulationSize - 1.0) / iPopulationSize;
    aux = aux * aux;
    a = 1.0;
    b = -(1.0 + aux * (iB2 - 1.0) / cv02);
    c = aux * (iB2 - 3.0) / cv02;

    SolveQuadratic(a, b, c, C_QuadraticSolverDefault, iEpsilon, &x1, &x2, &numberOfSolutions);

    return x2;
}

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 8 */

/* last updated : 2026-09-03 */

double VarS2_SRSWOR(const double iPopulationSize,
                    const double iSampleSize,
                    const double iB2,
                    const double iMu2,
                    long*        oErrorCode)
{
    double aux;
    double c1, c2;
    double num, deno;

    if (oErrorCode == NULL) {
        return NAN;
    }

	CheckDomain_FinitePopulation(iPopulationSize, &iSampleSize, iB2, NULL, &iMu2, C_SRSWOR, C_FinitePopulationFramework, oErrorCode);

    if (*oErrorCode != C_OK) {
       return NAN;
    }

    c1 = (iPopulationSize - 1.0) * (iPopulationSize * (iSampleSize - 1.0) - (iSampleSize + 1.0));
    c2 = iPopulationSize * iPopulationSize * (iSampleSize - 3.0) + 6.0 * iPopulationSize - 3.0 * (iSampleSize + 1.0);

	aux = (iPopulationSize - 1.0);
	aux = aux * aux;

    num = iPopulationSize * (iPopulationSize - iSampleSize) * (c1 * iB2 - c2) * iMu2 * iMu2;
    deno = iSampleSize * (iSampleSize - 1.0) * aux * (iPopulationSize - 2.0) * (iPopulationSize - 3.0);

    return num / deno;
}

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 9 */

/* last updated : 2026-09-03 */

double CV_S2_SRSWOR(const double iPopulationSize,
                    const double iSampleSize,
                    const double iB2,
                    long*        oErrorCode)
{
    double c1, c2;
    double num, deno;
    double relVar;

    if (oErrorCode == NULL) {
        return NAN;
    }

	CheckDomain_FinitePopulation(iPopulationSize, &iSampleSize, iB2, NULL, NULL, C_SRSWOR, C_FinitePopulationFramework, oErrorCode);

    if (*oErrorCode != C_OK) {
       return NAN;
    }

    c1 = (iPopulationSize - 1.0) * (iPopulationSize * (iSampleSize - 1.0) - (iSampleSize + 1.0));
    c2 = iPopulationSize * iPopulationSize * (iSampleSize - 3.0) + 6.0 * iPopulationSize - 3.0 * (iSampleSize + 1.0);

    num = (iPopulationSize - iSampleSize) * (c1 * iB2 - c2);
    deno = iSampleSize * (iSampleSize - 1.0) * iPopulationSize * (iPopulationSize - 2.0) * (iPopulationSize - 3.0);

    relVar = num / deno;

    return sqrt(relVar);
}

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 10 */

/* last updated : 2026-09-03 */

double SampleSizeVarQuadraticSolver_SRSWOR(const double iPopulationSize,
                                           const double iB2,
                                           const double iCV0,
                                           const double iEpsilon,
                                           long*        oErrorCode)
{
    double a, b, c;
    double cv02;
    double c3, c4, c5;
    double aux;
    double N2;
    double x1, x2;
    long numberOfSolutions;

    if (oErrorCode == NULL) {
        return NAN;
    }

    CheckDomain_FinitePopulation(iPopulationSize, NULL, iB2, &iCV0, NULL, C_SRSWOR, C_FinitePopulationFramework, oErrorCode);

    if (*oErrorCode != C_OK) {
       return NAN;
    }

    cv02 = iCV0 * iCV0;
    aux = iPopulationSize - 1.0;
    aux = aux * aux;
    N2 = iPopulationSize * iPopulationSize;
    c3 = 3.0 * aux - (N2 - 1.0) * iB2;
    c4 = aux * iB2 - (N2 - 3.0);
    c5 = iPopulationSize * (iPopulationSize - 2.0) * (iPopulationSize - 3.0) * cv02;

    a = c4 + c5;
    b = c3 - c4 * iPopulationSize - c5;
    c = -(c3 * iPopulationSize);

    SolveQuadratic(a, b, c, C_QuadraticSolverDefault, iEpsilon, &x1, &x2, &numberOfSolutions);

    /* not a < 0: at the exact degenerate point a = 0, the correct value is also in x1 */
    if (IsZero(a, iEpsilon) || a < 0.0) {
        return x1;
    }
    return x2;
}

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 13 */

/* last updated : 2026-09-03 */

double SuperpopExpB2_Approx(const double iPopulationSize,
                            const double iBeta2,
                            long*        oErrorCode)
{
    double num, deno;

    if (oErrorCode == NULL) {
        return NAN;
    }

	/* C_SRSWR or C_SRSWOR, it doesn't matter here */

    CheckDomain_FinitePopulation(iPopulationSize, NULL, iBeta2, NULL, NULL, C_SRSWR, C_SuperpopulationFramework, oErrorCode);

    if (*oErrorCode != C_OK) {
       return NAN;
    }

    num = (iPopulationSize * (iPopulationSize - 3.0) + 3.0) * iBeta2 + 3.0 * (2.0 * iPopulationSize - 3.0);
    deno = (iPopulationSize - 1.0) * iBeta2 + (iPopulationSize * (iPopulationSize - 2.0) + 3.0);

    return num / deno;
}

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 14 */

/* last updated : 2026-09-03 */

double SuperpopExpDesignVarS2_SRSWR(const double iPopulationSize,
                                    const double iSampleSize,
                                    const double iBeta2,
                                    const double iMu2,
                                    long*        oErrorCode)
{
    double aux;
    double c1, c2;
    double num, deno;

    if (oErrorCode == NULL) {
        return NAN;
    }

	CheckDomain_FinitePopulation(iPopulationSize, &iSampleSize, iBeta2, NULL, &iMu2, C_SRSWR, C_SuperpopulationFramework, oErrorCode);

    if (*oErrorCode != C_OK) {
       return NAN;
    }

	aux = iPopulationSize * iPopulationSize;
    c1 = aux * (iSampleSize - 1.0) + (iPopulationSize - 1.0) * (6.0 - 4.0 * iSampleSize);
    c2 = iPopulationSize * (3.0 * (iPopulationSize - 4.0) - iSampleSize * (iPopulationSize - 8.0)) - 6.0 * (2.0 * iSampleSize - 3.0);

    num = (iPopulationSize - 1.0) * (c1 * iBeta2 + c2) * iMu2 * iMu2;
    deno = iSampleSize * (iSampleSize - 1.0) * aux * iPopulationSize;

    return num / deno;
}

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 15 */

/* last updated : 2026-09-03 */

double CV_SuperpopExpDesignVar_SRSWR(const double iPopulationSize,
                                     const double iSampleSize,
                                     const double iBeta2,
                                     long*        oErrorCode)
{
    double aux;
    double c1, c2;
    double num, deno;
    double relVar;

    if (oErrorCode == NULL) {
        return NAN;
    }

	CheckDomain_FinitePopulation(iPopulationSize, &iSampleSize, iBeta2, NULL, NULL, C_SRSWR, C_SuperpopulationFramework, oErrorCode);

    if (*oErrorCode != C_OK) {
       return NAN;
    }

	aux = iPopulationSize * iPopulationSize;
    c1 = aux * (iSampleSize - 1.0) + (iPopulationSize - 1.0) * (6.0 - 4.0 * iSampleSize);
    c2 = iPopulationSize * (3.0 * (iPopulationSize - 4.0) - iSampleSize * (iPopulationSize - 8.0)) - 6.0 * (2.0 * iSampleSize - 3.0);

    num = (iPopulationSize - 1.0) * (c1 * iBeta2 + c2);
    deno = iSampleSize * (iSampleSize - 1.0) * aux * iPopulationSize;

    relVar = num / deno;

    return sqrt(relVar);
}

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 16 */

/* last updated : 2026-09-03 */

double SampleSizeVarSuperpopQuadraticSolver_SRSWR(const double iPopulationSize,
                                                  const double iBeta2,
                                                  const double iCV0,
                                                  const double iEpsilon,
                                                  long*        oErrorCode)
{
    double a, b, c;
    double cv02;
    double c3, c4;
    double deno;
    double x1, x2;
    long numberOfSolutions;

    if (oErrorCode == NULL) {
        return NAN;
    }

    CheckDomain_FinitePopulation(iPopulationSize, NULL, iBeta2, &iCV0, NULL, C_SRSWR, C_SuperpopulationFramework, oErrorCode);

    if (*oErrorCode != C_OK) {
       return NAN;
    }

    cv02 = iCV0 * iCV0;
    c3 = (iPopulationSize - 2.0) * iBeta2 - iPopulationSize + 6.0;
    c4 = (iPopulationSize * (iPopulationSize - 6.0) + 6.0) * iBeta2 - 3.0 * (iPopulationSize * (iPopulationSize - 4.0) + 6.0);
    deno = iPopulationSize * iPopulationSize * iPopulationSize * cv02;

    a = 1.0;
    b = -(1.0 + ((iPopulationSize - 1.0) * (iPopulationSize - 2.0) * c3) / deno);
    c = (iPopulationSize - 1.0) * c4 / deno;

    SolveQuadratic(a, b, c, C_QuadraticSolverDefault, iEpsilon, &x1, &x2, &numberOfSolutions);

    return x2;
}

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 17 */

/* last updated : 2026-09-03 */

double SuperpopExpDesignVarS2_SRSWOR(const double iPopulationSize,
                                     const double iSampleSize,
                                     const double iBeta2,
                                     const double iMu2,
                                     long*        oErrorCode)
{
    double c1, c2;
    double num, deno;

    if (oErrorCode == NULL) {
        return NAN;
    }

	CheckDomain_FinitePopulation(iPopulationSize, &iSampleSize, iBeta2, NULL, &iMu2, C_SRSWOR, C_SuperpopulationFramework, oErrorCode);

    if (*oErrorCode != C_OK) {
       return NAN;
    }

    c1 = (iPopulationSize - 1.0) * (iSampleSize - 1.0);
    c2 = iSampleSize * (iPopulationSize - 3.0) - 3.0 * (iPopulationSize - 1.0);

    num = (iPopulationSize - iSampleSize) * (c1 * iBeta2 - c2) * iMu2 * iMu2;
    deno = iSampleSize * (iSampleSize - 1.0) * iPopulationSize * (iPopulationSize - 1.0);

    return num / deno;
}

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 18 */

/* last updated : 2026-09-03 */

double CV_SuperpopExpDesignVar_SRSWOR(const double iPopulationSize,
                                      const double iSampleSize,
                                      const double iBeta2,
                                      long*        oErrorCode)
{
    double c1, c2;
    double num, deno;
    double relVar;

    if (oErrorCode == NULL) {
        return NAN;
    }

	CheckDomain_FinitePopulation(iPopulationSize, &iSampleSize, iBeta2, NULL, NULL, C_SRSWOR, C_SuperpopulationFramework, oErrorCode);

    if (*oErrorCode != C_OK) {
       return NAN;
    }

    c1 = (iPopulationSize - 1.0) * (iSampleSize - 1.0);
    c2 = iSampleSize * (iPopulationSize - 3.0) - 3.0 * (iPopulationSize - 1.0);

    num = (iPopulationSize - iSampleSize) * (c1 * iBeta2 - c2);
    deno = iSampleSize * (iSampleSize - 1.0) * iPopulationSize * (iPopulationSize - 1.0);

    relVar = num / deno;

    return sqrt(relVar);
}

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. 19 */

/* last updated : 2026-09-03 */

double SampleSizeVarSuperpopQuadraticSolver_SRSWOR(const double iPopulationSize,
                                                   const double iBeta2,
                                                   const double iCV0,
                                                   const double iEpsilon,
                                                   long*        oErrorCode)
{
    double a, b, c;
    double cv02;
    double c3, c4;
    double deno;
    double x1, x2;
    long numberOfSolutions;

    if (oErrorCode == NULL) {
        return NAN;
    }

    CheckDomain_FinitePopulation(iPopulationSize, NULL, iBeta2, &iCV0, NULL, C_SRSWOR, C_SuperpopulationFramework, oErrorCode);

    if (*oErrorCode != C_OK) {
       return NAN;
    }

    cv02 = iCV0 * iCV0;
    c3 = iPopulationSize * (iPopulationSize - 1.0) * cv02;
    c4 = (iPopulationSize - 1.0) * iBeta2 - (iPopulationSize - 3.0);
    deno = c3 + c4;

    a = 1.0;
    b = ((iPopulationSize * iPopulationSize - 1.0) * (1.0 - iBeta2) - 2.0 - c3) / deno;
    c = -(iPopulationSize * (iPopulationSize - 1.0) * (3.0 - iBeta2)) / deno;

    SolveQuadratic(a, b, c, C_QuadraticSolverDefault, iEpsilon, &x1, &x2, &numberOfSolutions);

    return x2;
}

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. B15 */

/* last updated : 2026-09-03 */

double SuperpopVarS2_SRSWOR(const double iPopulationSize,
                            const double iSampleSize,
                            const double iBeta2,
                            const double iMu2,
                            long*        oErrorCode)
{

    if (oErrorCode == NULL) {
        return NAN;
    }

	CheckDomain_FinitePopulation(iPopulationSize, &iSampleSize, iBeta2, NULL, &iMu2, C_SRSWOR, C_SuperpopulationFramework, oErrorCode);

    if (*oErrorCode != C_OK) {
       return NAN;
    }

    return VarS2_IID(iSampleSize, iBeta2, iMu2, oErrorCode);
}

/* REFERENCES
   Aubry, P., 2026. On the sample size determination for population
   variance estimation. Communications in Statistics - Simulation and
   Computation.
   Eq. B16 */

/* last updated : 2026-09-03 */

double SuperpopVarS2_SRSWR(const double iPopulationSize,
                           const double iSampleSize,
                           const double iBeta2,
                           const double iMu2,
                           long*        oErrorCode)
{
    double N2;
    double c1, c2, c3;

    if (oErrorCode == NULL) {
        return NAN;
    }

	CheckDomain_FinitePopulation(iPopulationSize, &iSampleSize, iBeta2, NULL, &iMu2, C_SRSWR, C_SuperpopulationFramework, oErrorCode);

    if (*oErrorCode != C_OK) {
       return NAN;
    }

	N2 = iPopulationSize * iPopulationSize;

    c1 = N2 * ((iSampleSize - 1.0) * (iBeta2 - 1.0) + 2.0);
    c2 = iPopulationSize * ((iSampleSize - 2.0) * (iSampleSize - 3.0) * (iBeta2 - 1.0) + 2.0 * (2.0 * iSampleSize - 3.0));
    c3 = (iSampleSize - 2.0) * (iSampleSize - 3.0) * (iBeta2 - 3.0);

    return (iPopulationSize - 1.0) * iMu2 * iMu2 / (N2 * iPopulationSize * iSampleSize * (iSampleSize - 1.0)) * (c1 + c2 - c3);
}


/* last updated : 2026-09-03 */

double SampleSizeVar_IID(const double iKurtosis,
                         const double iThresholdCV,
                         const double iEpsilon,
                         const long   iCodeComputation,
                         long*        oErrorCode)
{
    switch (iCodeComputation) {
    case C_QuadraticSolver:
    default:
        return SampleSizeVarQuadraticSolver_IID(iKurtosis, iThresholdCV, iEpsilon, oErrorCode);
    }
}

/* last updated : 2026-09-03 */

double SampleSizeVar(const double iPopulationSize,
                     const double iKurtosis,
                     const double iThresholdCV,
                     const double iEpsilon,
                     const long   iCodeComputation,
                     const long   iCodeSamplingMethod,
                     const long   iCodeFramework,
                     long*        oErrorCode)
{
    if (oErrorCode == NULL) {
        return NAN;
    }

    *oErrorCode = C_ErrInvalidCode;

    if (iCodeSamplingMethod == C_SRSWR) {
        switch (iCodeFramework) {
        case C_FinitePopulationFramework:
            switch (iCodeComputation) {
            case C_QuadraticSolver:
            default:
                return SampleSizeVarQuadraticSolver_SRSWR(iPopulationSize, iKurtosis, iThresholdCV, iEpsilon, oErrorCode);
            }
        case C_SuperpopulationFramework:
            switch (iCodeComputation) {
            case C_QuadraticSolver:
            default:
                return SampleSizeVarSuperpopQuadraticSolver_SRSWR(iPopulationSize, iKurtosis, iThresholdCV, iEpsilon, oErrorCode);
            }
        default:
            /* unrecognized framework -- *oErrorCode stays C_ErrInvalidCode */
            return NAN;
        }
    }

    if (iCodeSamplingMethod == C_SRSWOR) {
        switch (iCodeFramework) {
        case C_FinitePopulationFramework:
            switch (iCodeComputation) {
            case C_QuadraticSolver:
            default:
                return SampleSizeVarQuadraticSolver_SRSWOR(iPopulationSize, iKurtosis, iThresholdCV, iEpsilon, oErrorCode);
            }
        case C_SuperpopulationFramework:
            switch (iCodeComputation) {
            case C_QuadraticSolver:
            default:
                return SampleSizeVarSuperpopQuadraticSolver_SRSWOR(iPopulationSize, iKurtosis, iThresholdCV, iEpsilon, oErrorCode);
            }
        default:
            /* unrecognized framework -- *oErrorCode stays C_ErrInvalidCode */
            return NAN;
        }
    }

    /* unrecognized iCodeSamplingMethod (including C_IID, intentionally
       not handled here -- see SampleSizeVar_IID) --
       *oErrorCode stays C_ErrInvalidCode */
    return NAN;
}















