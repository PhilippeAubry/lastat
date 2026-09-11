#include <math.h>
#include "mathematics.h"

long MinOfTwoLongs(const long iA,
                   const long iB)
{
    if (iA < iB) {
        return iA;
    }
    return iB;
}

double MaxOfTwoDoubles(const double iA,
 					   const double iB)
{
    if (iA > iB) {
        return iA;
    }
    return iB;
}

long IsEqual(const double iA,
			 const double iB,
			 const double iEpsilon)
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

long IsZero(const double iValue,
			const double iEpsilon)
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

double Modulo(const double iNumerator,
			  const double iDenominator,
			  const double iEpsilon)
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

double ExactMult(const double iX,
				 const double iY,
				 const double iPxy)
{
    double xhi, xlo;
    double yhi, ylo;
    double t1, t2, t3;

    VeltkampSplit(iX, &xhi, &xlo);
    VeltkampSplit(iY, &yhi, &ylo);

    t1 = -iPxy + xhi * yhi;
    t2 = t1 + xhi * ylo;
    t3 = t2 + xlo * yhi;

    return t3 + xlo * ylo;
}

double KahanDiscriminant(const double iA,
						 const double iB,
						 const double iC)
{
    double d, p, q, dp, dq;

    d = iB * iB - 4.0 * iA * iC;

    /* If iB^2 and 4*iA*iC are sufficiently different, the naive
       computation is already accurate enough (cf. Goualard, 2023,
       Program 5): no need for the correction, which would cost more for
       nothing. */
    if (3.0 * fabs(d) >= (iB * iB + 4.0 * iA * iC)) {
        return d;
    }

    p = iB * iB;
    q = 4.0 * iA * iC;
    dp = ExactMult(iB, iB, p);
    dq = ExactMult(4.0 * iA, iC, q);

    return (p - q) + (dp - dq);
}

void VeltkampSplit(const double iX,
				   double *oXhi,
				   double *oXlo)
{
    double gamma, delta;

    /* 134217729 = 2^(ceil(52/2)+1) + 1 */
    gamma = 134217729.0 * iX;
    delta = iX - gamma;
    *oXhi = gamma + delta;
    *oXlo = iX - *oXhi;
}

void SolveQuadraticStable(const double iA,
						  const double iB,
                          const double iC,
                          const double iDelta,
                          double *oX1,
                          double *oX2)
{
    double sqrt_delta, sign, q;

    sqrt_delta = sqrt(iDelta);

    if (iB < 0.0) {
        sign = -1.0;
    } else {
        sign = 1.0;
    }

    q = -0.5 * sign * (fabs(iB) + sqrt_delta);
    *oX1 = q / iA;
    *oX2 = iC / q;
}

void SolveQuadraticTextbook(const double iA,
							const double iB,
                            const double iDelta,
                            double *oX1,
                            double *oX2)
{
    double sqrt_delta;

    sqrt_delta = sqrt(iDelta);

    *oX1 = (-iB + sqrt_delta) / (2.0 * iA);
    *oX2 = (-iB - sqrt_delta) / (2.0 * iA);
}

void SolveQuadratic(const double iA,
					const double iB,
                    const double iC,
                    const long iCodeMethod,
                    const double iEpsilon,
                    double *oX1,
                    double *oX2,
                    long *oNumberOfSolutions)
{
    double delta, sqrt_delta, twice_a, sign, q, x;

    if (IsZero(iA, iEpsilon)) {
        if (IsZero(iB, iEpsilon)) {
            if (IsZero(iC, iEpsilon)) {
                /* every real number is a solution (indeterminate) */
                *oX1 = NAN;
                *oX2 = NAN;
                *oNumberOfSolutions = -1;
            } else {
                /* no solution */
                *oX1 = NAN;
                *oX2 = NAN;
                *oNumberOfSolutions = 0;
            }
        } else {
            *oX1 = -iC / iB;
            *oX2 = NAN;
            *oNumberOfSolutions = 1;
        }
        return;
    }

    switch (iCodeMethod) {
    case C_QuadraticSolverTextbook:
    case C_QuadraticSolverStable:
    default:
        /* discriminant */
        delta = iB * iB - 4.0 * iA * iC;
        break;
    case C_QuadraticSolverStableKahanDiscriminant:
        delta = KahanDiscriminant(iA, iB, iC);
        break;
    }

    if (delta < 0.0) {
        /* no real solution */
        *oX1 = NAN;
        *oX2 = NAN;
        *oNumberOfSolutions = 0;
        return;
    }

    twice_a = 2.0 * iA;

    if (IsZero(delta,iEpsilon)) {
        /* single (double) solution */
        *oX1 = -iB / twice_a;
        *oX2 = NAN;
        *oNumberOfSolutions = 1;
        return;
    }

    /* two solutions */
    *oNumberOfSolutions = 2;
    sqrt_delta = sqrt(delta);

    switch (iCodeMethod) {
    case C_QuadraticSolverTextbook:
        /* textbook formula */
        *oX1 = (-iB + sqrt_delta) / twice_a;
        *oX2 = (-iB - sqrt_delta) / twice_a;
        break;
    case C_QuadraticSolverStable:
    case C_QuadraticSolverStableKahanDiscriminant:
        if (iB < 0.0) {
            sign = -1.0;
        } else {
            sign = 1.0;
        }
        q = -0.5 * sign * (fabs(iB) + sqrt_delta);
        *oX1 = q / iA;
        *oX2 = iC / q;
        break;
    }

    /* return the smaller solution in *oX1 */
    if (*oX1 > *oX2) {
        x = *oX1;
        *oX1 = *oX2;
        *oX2 = x;
    }
}