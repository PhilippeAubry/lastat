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
 * This module is the pseudo-random number generator, supporting several
 * independent streams, each of which may use a different underlying
 * generator (default congruential, or MRG32k3a).
 */

#ifndef RANDOM_H
#define RANDOM_H

/* number of independent random streams anticipated */
#define C_NumberOfRNGStreams 10

/* generator type selectors, stored in G_RNGType(streamIndex).
   VALUES TO BE CONFIRMED against any existing configuration. */
#define C_RNG_Default   1
#define C_RNG_MRG32k3a  2

/* period of the default congruential generator: 2^35.
   VALUE TO BE CONFIRMED, assumed from the "periode complete = 2^35" note. */
#define C_TWO_EXPONENT_35 34359738368.0

/* constants for the MRG32k3a generator, see:
   L'Ecuyer, P., 1999. Good parameters and implementations for combined
   multiple recursive random number generators. Operations Research 47,
   159-164. */
#define C_norm_MRG32k3a  2.32830654929573e-10
#define C_m1_MRG32k3a    4294967087.0
#define C_m2_MRG32k3a    4294944443.0
#define C_a12_MRG32k3a   1403580.0
#define C_a13n_MRG32k3a  810728.0
#define C_a21_MRG32k3a   527612.0
#define C_a23n_MRG32k3a  1370589.0

/* 1-based array access */
#define AT(arr, i) ((arr)[(i) - 1])

/* per-stream state, 1-based, indices 1..C_NumberOfRNGStreams (index 0 is
   unused, kept only for direct consistency with 1-based indexing) */
extern long   G_RNGType[C_NumberOfRNGStreams + 1];
extern long   G_RNGSeed[C_NumberOfRNGStreams + 1];
extern double G_Seed[C_NumberOfRNGStreams + 1];
extern double G_s10_MRG32k3a[C_NumberOfRNGStreams + 1];
extern double G_s11_MRG32k3a[C_NumberOfRNGStreams + 1];
extern double G_s12_MRG32k3a[C_NumberOfRNGStreams + 1];
extern double G_s20_MRG32k3a[C_NumberOfRNGStreams + 1];
extern double G_s21_MRG32k3a[C_NumberOfRNGStreams + 1];
extern double G_s22_MRG32k3a[C_NumberOfRNGStreams + 1];

/* state saved for later recall (reproducibility) */
extern double G_Memory_Seed[C_NumberOfRNGStreams + 1];
extern double G_Memory_s10_MRG32k3a[C_NumberOfRNGStreams + 1];
extern double G_Memory_s11_MRG32k3a[C_NumberOfRNGStreams + 1];
extern double G_Memory_s12_MRG32k3a[C_NumberOfRNGStreams + 1];
extern double G_Memory_s20_MRG32k3a[C_NumberOfRNGStreams + 1];
extern double G_Memory_s21_MRG32k3a[C_NumberOfRNGStreams + 1];
extern double G_Memory_s22_MRG32k3a[C_NumberOfRNGStreams + 1];

/* a second, independent slot used to set aside state saved in Memory,
   distinct from Memory itself */
extern double G_Stock_Seed[C_NumberOfRNGStreams + 1];
extern double G_Stock_s10_MRG32k3a[C_NumberOfRNGStreams + 1];
extern double G_Stock_s11_MRG32k3a[C_NumberOfRNGStreams + 1];
extern double G_Stock_s12_MRG32k3a[C_NumberOfRNGStreams + 1];
extern double G_Stock_s20_MRG32k3a[C_NumberOfRNGStreams + 1];
extern double G_Stock_s21_MRG32k3a[C_NumberOfRNGStreams + 1];
extern double G_Stock_s22_MRG32k3a[C_NumberOfRNGStreams + 1];

/* Default congruential generator (Atkinson, 1980, Applied Statistics,
   29(2):164-171), full period 2^35. Mutates *ioSeed in place and returns
   the next draw in ]0, 1[ (0 is never produced, replaced by seed = 1).

   REQUIRE: ioSeed != NULL */
double RNGDefault(double* ioSeed);

/* Combined multiple recursive generator MRG32k3a (L'Ecuyer, 1999).
   Mutates the six state values in place and returns the next draw.

   REQUIRE: ioSeed10, ioSeed11, ioSeed12, ioSeed20, ioSeed21, ioSeed22 all != NULL */
double RNGMRG32k3a(double* ioSeed10, double* ioSeed11, double* ioSeed12,
                    double* ioSeed20, double* ioSeed21, double* ioSeed22);

/* Advances *ioSeed through the default generator and returns a value in
   [0, iModuli - 1], truncated toward zero.

   REQUIRE: ioSeed != NULL */
double RandomSeed(const double iModuli, double* ioSeed);

/* Derives the six initial MRG32k3a state values from a single seed,
   by repeated calls to RandomSeed on an evolving local copy of iSeed.

   REQUIRE: oSeed10, oSeed11, oSeed12, oSeed20, oSeed21, oSeed22 all != NULL */
void InitializeRNGMRG32k3a(const double iSeed,
                            double* oSeed10, double* oSeed11, double* oSeed12,
                            double* oSeed20, double* oSeed21, double* oSeed22);

/* Initializes random stream iStreamIndex with seed iSeed, dispatching to
   the generator currently selected by G_RNGType(iStreamIndex). If the
   stream has no generator type configured yet, it defaults to
   C_RNG_Default (and G_RNGType(iStreamIndex) is set accordingly).

   REQUIRE: 1 <= iStreamIndex <= C_NumberOfRNGStreams */
void InitializeRNGStream(const long iStreamIndex, const double iSeed);

/* Sets the generator type used by stream iStreamIndex (C_RNG_Default or
   C_RNG_MRG32k3a), without touching its state. Call before
   InitializeRNGStream if a generator other than the default one is
   wanted.

   REQUIRE: 1 <= iStreamIndex <= C_NumberOfRNGStreams */
void InitializeRNGType(const long iStreamIndex, const long iType);

/* Draws the next uniform value in ]0, 1[ (or [0, 1[ depending on the
   underlying generator) from stream iStreamIndex, dispatching to the
   generator selected by G_RNGType(iStreamIndex).

   NOTE: if the stream's generator type matches neither C_RNG_Default nor
   C_RNG_MRG32k3a (for instance, an uninitialized stream), this returns
   0.0 silently rather than reporting an error. This is a preserved edge
   case, worth being aware of rather than a deliberate design choice.

   REQUIRE: 1 <= iStreamIndex <= C_NumberOfRNGStreams */
double RandomUniform(const long iStreamIndex);

/* Draws a uniform random integer index in [1, iUpperBound] from stream
   iStreamIndex.

   REQUIRE: iUpperBound > 0, 1 <= iStreamIndex <= C_NumberOfRNGStreams */
long RandomIndex(const long iUpperBound, const long iStreamIndex);

/* Saves the current state of stream iStreamIndex into the Memory slot,
   so it can later be restored by RecallRNGStream, dispatching on the
   generator selected by G_RNGType(iStreamIndex).

   REQUIRE: 1 <= iStreamIndex <= C_NumberOfRNGStreams */
void MemorizeRNGStream(const long iStreamIndex);

/* Extracts the current state of stream iStreamIndex into oSeed, so it
   can be inspected or later restored via SetRNGStream. The number of
   entries written to oSeed depends on the generator: 1 for the default
   generator, 6 for MRG32k3a.

   REQUIRE: oSeed != NULL, pre-allocated by the caller with size >= 6
            1 <= iStreamIndex <= C_NumberOfRNGStreams */
void GetRNGStream(double* oSeed, const long iStreamIndex);

/* Sets the current state of stream iStreamIndex from iSeed, the reverse
   operation of GetRNGStream.

   REQUIRE: iSeed != NULL, of size >= 6
            1 <= iStreamIndex <= C_NumberOfRNGStreams */
void SetRNGStream(const double* iSeed, const long iStreamIndex);

/* Restores the state of stream iStreamIndex from the Memory slot
   previously filled by MemorizeRNGStream.

   REQUIRE: 1 <= iStreamIndex <= C_NumberOfRNGStreams */
void RecallRNGStream(const long iStreamIndex);

/* Copies the Memory slot of stream iStreamIndex into a separate Stock
   slot, keeping it available even if Memory is later overwritten.

   REQUIRE: 1 <= iStreamIndex <= C_NumberOfRNGStreams */
void StockRNGStream(const long iStreamIndex);

/* Restores the current state of stream iStreamIndex from its Stock slot
   (see StockRNGStream), the reverse operation.

   REQUIRE: 1 <= iStreamIndex <= C_NumberOfRNGStreams */
void TransferRNGStream(const long iStreamIndex);

#endif /* RANDOM_H */
