#include <math.h>
#include "mathematics.h"

long MinOfTwoLongs(const long iA, const long iB)
{
    if (iA < iB) {
        return iA;
    }
    return iB;
}

double MaxOfTwoDoubles(const double iA, const double iB)
{
    if (iA > iB) {
        return iA;
    }
    return iB;
}

long IsEqual(const double iA, const double iB, const double iEpsilon)
{
    double diff;
    double m;
    double epsilon;

    epsilon = iEpsilon;
    if (epsilon <= 0.0) {
        epsilon = C_PRECISION_DEFAULT;
    }

    diff = fabs(iA - iB);
    if (diff < epsilon) {
        return 1;
    }

    m = MaxOfTwoDoubles(fabs(iA), fabs(iB));
    if (diff / m < epsilon) {
        return 1;
    }
    return 0;
}

long IsZero(const double iValue, const double iEpsilon)
{
    double epsilon;

    epsilon = iEpsilon;
    if (epsilon <= 0.0) {
        epsilon = C_PRECISION_DEFAULT;
    }

    if (fabs(iValue) < epsilon) {
        return 1;
    }
    return 0;
}

double Modulo(const double iNumerator, const double iDenominator, const double iEpsilon)
{
    double epsilon;
    double ratio;
    double integerPart;
    double modulo;

    epsilon = iEpsilon;
    if (epsilon <= 0.0) {
        epsilon = C_PRECISION_DEFAULT;
    }

    ratio = iNumerator / iDenominator;
    integerPart = trunc(ratio);
    modulo = iNumerator - integerPart * iDenominator;

    if (IsZero(modulo, epsilon)) {
        return 0.0;
    }
    return modulo;
}
