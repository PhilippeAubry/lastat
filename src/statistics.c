#include <math.h>
#include "statistics.h"

double PearsonCorrelation(const double* iX,
                           const double* iY,
                           const long    iVectorSize,
                           const double  iMeanX,
                           const double  iMeanY,
                           long*         oIsAborted)
{
    long   k;
    double dX;
    double dY;
    double sx;
    double sy;
    double sxy;
    double denominator;

    sx = 0.0;
    sy = 0.0;
    sxy = 0.0;
    for (k = 1; k <= iVectorSize; k = k + 1) {
        dX = AT(iX, k) - iMeanX;
        dY = AT(iY, k) - iMeanY;
        sx = sx + dX * dX;
        sy = sy + dY * dY;
        sxy = sxy + dX * dY;
    }

    denominator = sqrt(sx * sy);
    if (denominator == 0.0) {
        *oIsAborted = 1;
        return 0.0;
    }

    *oIsAborted = 0;
    return sxy / denominator;
}

double MeanOfVector(const double* iY, const long iVectorSize)
{
    long   i;
    double sum;

    sum = 0.0;
    for (i = 1; i <= iVectorSize; i = i + 1) {
        sum = sum + AT(iY, i);
    }

    return sum / (double) iVectorSize;
}

double MeanOfVectorConditional(const double* iVector,
                                const long*   iIndicator,
                                const long    iVectorSize)
{
    long   i;
    double sum;
    double cardinality;

    if (iVectorSize == 0) {
        /* return the neutral element of the sum */
        return 0.0;
    }

    sum = 0.0;
    cardinality = 0.0;
    for (i = 1; i <= iVectorSize; i = i + 1) {
        if (AT(iIndicator, i)) {
            cardinality = cardinality + 1.0;
            sum = sum + AT(iVector, i);
        }
    }

    if (cardinality > 0.0) {
        return sum / cardinality;
    }
    return 0.0;
}

double PointBiserialCorrelation(const long*   iX,
                                 const double* iY,
                                 const long    iVectorSize,
                                 const double  iMeanY,
                                 long*         oIsAborted)
{
    long   i;
    long   n1;
    double d;
    double sy;
    double sum1;
    double M1;
    double p;
    double q;

    n1 = 0;
    for (i = 1; i <= iVectorSize; i = i + 1) {
        if (AT(iX, i)) {
            n1 = n1 + 1;
        }
    }
    if (n1 == 0 || n1 == iVectorSize) {
        *oIsAborted = 1;
        return 0.0;
    }

    sy = 0.0;
    for (i = 1; i <= iVectorSize; i = i + 1) {
        d = AT(iY, i) - iMeanY;
        sy = sy + d * d;
    }
    if (sy == 0.0) {
        *oIsAborted = 1;
        return 0.0;
    }

    sum1 = 0.0;
    for (i = 1; i <= iVectorSize; i = i + 1) {
        if (AT(iX, i)) {
            sum1 = sum1 + AT(iY, i);
        }
    }
    M1 = sum1 / (double) n1;

    p = (double) n1 / (double) iVectorSize;
    q = 1.0 - p;

    *oIsAborted = 0;
    return (M1 - iMeanY) * sqrt((double) iVectorSize * p / (q * sy));
}

double SampleMean(const long* iSampleIndicator,
                   const long  iPopulationSize,
                   void*       iUserData)
{
    const double* y;

    y = (const double*) iUserData;

    return MeanOfVectorConditional(y, iSampleIndicator, iPopulationSize);
}

void BuildRIyContext(const double* iY,
                      const long    iPopulationSize,
                      const long    iSampleSize,
                      RIyContext*   oContext,
                      long*         oIsAborted)
{
    long   i;
    double meanY;
    double sy;
    double d;
    double p;
    double q;

    meanY = MeanOfVector(iY, iPopulationSize);

    sy = 0.0;
    for (i = 1; i <= iPopulationSize; i = i + 1) {
        d = AT(iY, i) - meanY;
        sy = sy + d * d;
    }

    if (sy == 0.0) {
        *oIsAborted = 1;
        return;
    }

    p = (double) iSampleSize / (double) iPopulationSize;
    q = 1.0 - p;

    oContext->y = iY;
    oContext->meanY = meanY;
    oContext->sampleSize = iSampleSize;
    oContext->constant = sqrt((double) iPopulationSize * p / (q * sy));

    *oIsAborted = 0;
}

double RIy(const long* iSampleIndicator,
           const long  iPopulationSize,
           void*       iUserData)
{
    const RIyContext* ctx;
    double            sum1;
    double            M1;
    long              i;

    ctx = (const RIyContext*) iUserData;

    sum1 = 0.0;
    for (i = 1; i <= iPopulationSize; i = i + 1) {
        if (AT(iSampleIndicator, i)) {
            sum1 = sum1 + AT(ctx->y, i);
        }
    }
    M1 = sum1 / (double) ctx->sampleSize;

    return (M1 - ctx->meanY) * ctx->constant;
}
