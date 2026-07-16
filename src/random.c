#include <math.h>
#include "random.h"
#include "mathematics.h"

/* definitions of the per-stream state declared extern in random.h;
   static storage duration means these are zero-initialized automatically */

long   G_RNGType[C_NumberOfRNGStreams + 1];
long   G_RNGSeed[C_NumberOfRNGStreams + 1];
double G_Seed[C_NumberOfRNGStreams + 1];
double G_s10_MRG32k3a[C_NumberOfRNGStreams + 1];
double G_s11_MRG32k3a[C_NumberOfRNGStreams + 1];
double G_s12_MRG32k3a[C_NumberOfRNGStreams + 1];
double G_s20_MRG32k3a[C_NumberOfRNGStreams + 1];
double G_s21_MRG32k3a[C_NumberOfRNGStreams + 1];
double G_s22_MRG32k3a[C_NumberOfRNGStreams + 1];

double G_Memory_Seed[C_NumberOfRNGStreams + 1];
double G_Memory_s10_MRG32k3a[C_NumberOfRNGStreams + 1];
double G_Memory_s11_MRG32k3a[C_NumberOfRNGStreams + 1];
double G_Memory_s12_MRG32k3a[C_NumberOfRNGStreams + 1];
double G_Memory_s20_MRG32k3a[C_NumberOfRNGStreams + 1];
double G_Memory_s21_MRG32k3a[C_NumberOfRNGStreams + 1];
double G_Memory_s22_MRG32k3a[C_NumberOfRNGStreams + 1];

double G_Stock_Seed[C_NumberOfRNGStreams + 1];
double G_Stock_s10_MRG32k3a[C_NumberOfRNGStreams + 1];
double G_Stock_s11_MRG32k3a[C_NumberOfRNGStreams + 1];
double G_Stock_s12_MRG32k3a[C_NumberOfRNGStreams + 1];
double G_Stock_s20_MRG32k3a[C_NumberOfRNGStreams + 1];
double G_Stock_s21_MRG32k3a[C_NumberOfRNGStreams + 1];
double G_Stock_s22_MRG32k3a[C_NumberOfRNGStreams + 1];

double RNGDefault(double* ioSeed)
{
    if (*ioSeed == 0.0) {
        *ioSeed = 1.0;
    } else {
        *ioSeed = Modulo((*ioSeed) * 71365.0 + 1.0, C_TWO_EXPONENT_35, 0.0);
    }

    return (*ioSeed) / C_TWO_EXPONENT_35;
}

double RNGMRG32k3a(double* ioSeed10, double* ioSeed11, double* ioSeed12,
                    double* ioSeed20, double* ioSeed21, double* ioSeed22)
{
    long   k;
    double p1;
    double p2;
    double result;

    p1 = C_a12_MRG32k3a * (*ioSeed11) - C_a13n_MRG32k3a * (*ioSeed10);
    /* the cast below truncates toward zero; the subsequent correction
       step (adding C_m1_MRG32k3a when p1 is negative) guarantees the
       final reduced p1 lies in [0, C_m1_MRG32k3a) regardless of whether
       the quotient was truncated or rounded to the nearest integer
       (verified algebraically) */
    k = (long) (p1 / C_m1_MRG32k3a);
    p1 = p1 - (double) k * C_m1_MRG32k3a;

    if (p1 < 0.0) {
        p1 = p1 + C_m1_MRG32k3a;
    }

    *ioSeed10 = *ioSeed11;
    *ioSeed11 = *ioSeed12;
    *ioSeed12 = p1;

    p2 = C_a21_MRG32k3a * (*ioSeed22) - C_a23n_MRG32k3a * (*ioSeed20);
    k = (long) (p2 / C_m2_MRG32k3a);
    p2 = p2 - (double) k * C_m2_MRG32k3a;

    if (p2 < 0.0) {
        p2 = p2 + C_m2_MRG32k3a;
    }

    *ioSeed20 = *ioSeed21;
    *ioSeed21 = *ioSeed22;
    *ioSeed22 = p2;

    if (p1 <= p2) {
        result = (p1 - p2 + C_m1_MRG32k3a) * C_norm_MRG32k3a;
    } else {
        result = (p1 - p2) * C_norm_MRG32k3a;
    }

    return result;
}

double RandomSeed(const double iModuli, double* ioSeed)
{
    return trunc((iModuli - 1.0) * RNGDefault(ioSeed));
}

void InitializeRNGMRG32k3a(const double iSeed,
                            double* oSeed10, double* oSeed11, double* oSeed12,
                            double* oSeed20, double* oSeed21, double* oSeed22)
{
    double seed;

    seed = iSeed;

    *oSeed10 = RandomSeed(C_m1_MRG32k3a, &seed);
    *oSeed11 = RandomSeed(C_m1_MRG32k3a, &seed);
    *oSeed12 = RandomSeed(C_m1_MRG32k3a, &seed);

    *oSeed20 = RandomSeed(C_m2_MRG32k3a, &seed);
    *oSeed21 = RandomSeed(C_m2_MRG32k3a, &seed);
    *oSeed22 = RandomSeed(C_m2_MRG32k3a, &seed);
}

void InitializeRNGStream(const long iStreamIndex, const double iSeed)
{

    AT(G_RNGSeed, iStreamIndex) = (long) iSeed;

    switch (AT(G_RNGType, iStreamIndex)) {
        case C_RNG_Default:
            AT(G_Seed, iStreamIndex) = iSeed;
            break;
        case C_RNG_MRG32k3a:
            InitializeRNGMRG32k3a(iSeed,
                                  &AT(G_s10_MRG32k3a, iStreamIndex),
                                  &AT(G_s11_MRG32k3a, iStreamIndex),
                                  &AT(G_s12_MRG32k3a, iStreamIndex),
                                  &AT(G_s20_MRG32k3a, iStreamIndex),
                                  &AT(G_s21_MRG32k3a, iStreamIndex),
                                  &AT(G_s22_MRG32k3a, iStreamIndex));
            break;
        default:
            /* fall back to the default generator */
            AT(G_Seed, iStreamIndex) = iSeed;
            AT(G_RNGType, iStreamIndex) = C_RNG_Default;
            break;
    }
}

void InitializeRNGType(const long iStreamIndex, const long iType)
{
    AT(G_RNGType, iStreamIndex) = iType;
}

double RandomUniform(const long iStreamIndex)
{
    double result;

    /* if the type matches neither case below, the function returns 0.0;
       see the note in random.h */

    result = 0.0;

    switch (AT(G_RNGType, iStreamIndex)) {
        case C_RNG_Default:
            result = RNGDefault(&AT(G_Seed, iStreamIndex));
            break;
        case C_RNG_MRG32k3a:
            result = RNGMRG32k3a(&AT(G_s10_MRG32k3a, iStreamIndex),
                                  &AT(G_s11_MRG32k3a, iStreamIndex),
                                  &AT(G_s12_MRG32k3a, iStreamIndex),
                                  &AT(G_s20_MRG32k3a, iStreamIndex),
                                  &AT(G_s21_MRG32k3a, iStreamIndex),
                                  &AT(G_s22_MRG32k3a, iStreamIndex));
            break;
    }

    return result;
}

long RandomIndex(const long iUpperBound, const long iStreamIndex)
{
    return (long) trunc((double) iUpperBound * RandomUniform(iStreamIndex)) + 1;
}

void MemorizeRNGStream(const long iStreamIndex)
{
    switch (AT(G_RNGType, iStreamIndex)) {
        case C_RNG_Default:
            AT(G_Memory_Seed, iStreamIndex) = AT(G_Seed, iStreamIndex);
            break;
        case C_RNG_MRG32k3a:
            AT(G_Memory_s10_MRG32k3a, iStreamIndex) = AT(G_s10_MRG32k3a, iStreamIndex);
            AT(G_Memory_s11_MRG32k3a, iStreamIndex) = AT(G_s11_MRG32k3a, iStreamIndex);
            AT(G_Memory_s12_MRG32k3a, iStreamIndex) = AT(G_s12_MRG32k3a, iStreamIndex);
            AT(G_Memory_s20_MRG32k3a, iStreamIndex) = AT(G_s20_MRG32k3a, iStreamIndex);
            AT(G_Memory_s21_MRG32k3a, iStreamIndex) = AT(G_s21_MRG32k3a, iStreamIndex);
            AT(G_Memory_s22_MRG32k3a, iStreamIndex) = AT(G_s22_MRG32k3a, iStreamIndex);
            break;
        default:
            /* fall back to the default generator */
            AT(G_Memory_Seed, iStreamIndex) = AT(G_Seed, iStreamIndex);
            break;
    }
}

void GetRNGStream(double* oSeed, const long iStreamIndex)
{
    switch (AT(G_RNGType, iStreamIndex)) {
        case C_RNG_Default:
            AT(oSeed, 1) = AT(G_Seed, iStreamIndex);
            break;
        case C_RNG_MRG32k3a:
            AT(oSeed, 1) = AT(G_s10_MRG32k3a, iStreamIndex);
            AT(oSeed, 2) = AT(G_s11_MRG32k3a, iStreamIndex);
            AT(oSeed, 3) = AT(G_s12_MRG32k3a, iStreamIndex);
            AT(oSeed, 4) = AT(G_s20_MRG32k3a, iStreamIndex);
            AT(oSeed, 5) = AT(G_s21_MRG32k3a, iStreamIndex);
            AT(oSeed, 6) = AT(G_s22_MRG32k3a, iStreamIndex);
            break;
        default:
         	/* fall back to the default generator */
            AT(oSeed, 1) = AT(G_Seed, iStreamIndex);
            break;
    }
}

void SetRNGStream(const double* iSeed, const long iStreamIndex)
{
    switch (AT(G_RNGType, iStreamIndex)) {
        case C_RNG_Default:
            AT(G_Seed, iStreamIndex) = AT(iSeed, 1);
            break;
        case C_RNG_MRG32k3a:
            AT(G_s10_MRG32k3a, iStreamIndex) = AT(iSeed, 1);
            AT(G_s11_MRG32k3a, iStreamIndex) = AT(iSeed, 2);
            AT(G_s12_MRG32k3a, iStreamIndex) = AT(iSeed, 3);
            AT(G_s20_MRG32k3a, iStreamIndex) = AT(iSeed, 4);
            AT(G_s21_MRG32k3a, iStreamIndex) = AT(iSeed, 5);
            AT(G_s22_MRG32k3a, iStreamIndex) = AT(iSeed, 6);
            break;
        default:
            AT(G_Seed, iStreamIndex) = AT(iSeed, 1);
            break;
    }
}

void RecallRNGStream(const long iStreamIndex)
{
    switch (AT(G_RNGType, iStreamIndex)) {
        case C_RNG_Default:
            AT(G_Seed, iStreamIndex) = AT(G_Memory_Seed, iStreamIndex);
            break;
        case C_RNG_MRG32k3a:
            AT(G_s10_MRG32k3a, iStreamIndex) = AT(G_Memory_s10_MRG32k3a, iStreamIndex);
            AT(G_s11_MRG32k3a, iStreamIndex) = AT(G_Memory_s11_MRG32k3a, iStreamIndex);
            AT(G_s12_MRG32k3a, iStreamIndex) = AT(G_Memory_s12_MRG32k3a, iStreamIndex);
            AT(G_s20_MRG32k3a, iStreamIndex) = AT(G_Memory_s20_MRG32k3a, iStreamIndex);
            AT(G_s21_MRG32k3a, iStreamIndex) = AT(G_Memory_s21_MRG32k3a, iStreamIndex);
            AT(G_s22_MRG32k3a, iStreamIndex) = AT(G_Memory_s22_MRG32k3a, iStreamIndex);
            break;
        default:
            /* fall back to the default generator */
            AT(G_Seed, iStreamIndex) = AT(G_Memory_Seed, iStreamIndex);
            break;
    }
}

void StockRNGStream(const long iStreamIndex)
{
    switch (AT(G_RNGType, iStreamIndex)) {
        case C_RNG_Default:
            AT(G_Stock_Seed, iStreamIndex) = AT(G_Memory_Seed, iStreamIndex);
            break;
        case C_RNG_MRG32k3a:
            AT(G_Stock_s10_MRG32k3a, iStreamIndex) = AT(G_Memory_s10_MRG32k3a, iStreamIndex);
            AT(G_Stock_s11_MRG32k3a, iStreamIndex) = AT(G_Memory_s11_MRG32k3a, iStreamIndex);
            AT(G_Stock_s12_MRG32k3a, iStreamIndex) = AT(G_Memory_s12_MRG32k3a, iStreamIndex);
            AT(G_Stock_s20_MRG32k3a, iStreamIndex) = AT(G_Memory_s20_MRG32k3a, iStreamIndex);
            AT(G_Stock_s21_MRG32k3a, iStreamIndex) = AT(G_Memory_s21_MRG32k3a, iStreamIndex);
            AT(G_Stock_s22_MRG32k3a, iStreamIndex) = AT(G_Memory_s22_MRG32k3a, iStreamIndex);
            break;
        default:
            /* fall back to the default generator */
            AT(G_Stock_Seed, iStreamIndex) = AT(G_Memory_Seed, iStreamIndex);
            break;
    }
}

void TransferRNGStream(const long iStreamIndex)
{
    switch (AT(G_RNGType, iStreamIndex)) {
        case C_RNG_Default:
            AT(G_Seed, iStreamIndex) = AT(G_Stock_Seed, iStreamIndex);
            break;
        case C_RNG_MRG32k3a:
            AT(G_s10_MRG32k3a, iStreamIndex) = AT(G_Stock_s10_MRG32k3a, iStreamIndex);
            AT(G_s11_MRG32k3a, iStreamIndex) = AT(G_Stock_s11_MRG32k3a, iStreamIndex);
            AT(G_s12_MRG32k3a, iStreamIndex) = AT(G_Stock_s12_MRG32k3a, iStreamIndex);
            AT(G_s20_MRG32k3a, iStreamIndex) = AT(G_Stock_s20_MRG32k3a, iStreamIndex);
            AT(G_s21_MRG32k3a, iStreamIndex) = AT(G_Stock_s21_MRG32k3a, iStreamIndex);
            AT(G_s22_MRG32k3a, iStreamIndex) = AT(G_Stock_s22_MRG32k3a, iStreamIndex);
            break;
        default:
            /* fall back to the default generator */
            AT(G_Seed, iStreamIndex) = AT(G_Stock_Seed, iStreamIndex);
            break;
    }
}
