/*
 * This module gathers definitions that are shared across the C kernel of
 * this library: the 1-based array access macros (AT, AT2), the scale of
 * numerical precision constants (C_PRECISION0 to C_PRECISION16), and the
 * per-module code offsets, together with the error codes.
 * It exists because these values are exchanged across module
 * boundaries (e.g. an error code produced by one module may be returned
 * unchanged by a calling function in another), unlike constants specific
 * to a single module (mathematical constants, method identifiers, etc.),
 * which remain defined locally in their own module.
 */

#ifndef COMMON_H
#define COMMON_H

/* 1-based array access */
#define AT(arr, i) ((arr)[(i) - 1])

/* row-major 2D array access: row i, column j, iN columns */
#define AT2(arr, i, j, iN) ((arr)[((i) - 1) * (iN) + ((j) - 1)])

#define C_PRECISION_16 1e-16
#define C_PRECISION_15 1e-15
#define C_PRECISION_14 1e-14
#define C_PRECISION_13 1e-13
#define C_PRECISION_12 1e-12
#define C_PRECISION_11 1e-11
#define C_PRECISION_10 1e-10
#define C_PRECISION_9  1e-9
#define C_PRECISION_8  1e-8
#define C_PRECISION_7  1e-7
#define C_PRECISION_6  1e-6
#define C_PRECISION_5  1e-5
#define C_PRECISION_4  1e-4
#define C_PRECISION_3  1e-3
#define C_PRECISION_2  1e-2
#define C_PRECISION_1  1e-1
#define C_PRECISION_0  1.0

/* code base for "common.h" */
#define C_Base_Common           	0

/* code base for "memory.h" */
#define C_Base_Memory              100

/* code base for "mathematics.h" */
#define C_Base_Mathematics         200

/* code base for "stopping_criteria.h" */
#define C_Base_StoppingCriteria    300

/* code base for "sampling.h" */
#define C_Base_Sampling            400

/* code base for "random.h" */
#define C_Base_Random              500

/* code base for "monte_carlo.h" */
#define C_Base_MonteCarlo          600

/* code base for "statistics.h" */
#define C_Base_Statistics          700

/* code base for "utilities.h" */
#define C_Base_Utilities           800


/* Error codes */
#define C_OK                       (C_Base_Common + 0)
#define C_ErrNullPointer           (C_Base_Common + 1)
#define C_ErrInvalidOdd            (C_Base_Common + 2)
#define C_ErrMemoryAllocation      (C_Base_Common + 3)
#define C_ErrInternalInconsistency (C_Base_Common + 4)
#define C_ErrDivisionByZero        (C_Base_Common + 5)
#define C_ErrUnknownCriterion      (C_Base_Common + 6)
#define C_ErrInvalidPopulationSize (C_Base_Common + 7)
#define C_ErrInvalidSampleSize     (C_Base_Common + 8)
#define C_ErrInvalidKurtosis       (C_Base_Common + 9)
#define C_ErrInvalidCV             (C_Base_Common + 10)
#define C_ErrInvalidMu2            (C_Base_Common + 11)
#define C_ErrInvalidMu4            (C_Base_Common + 12)
#define C_ErrInvalidCode           (C_Base_Common + 13)
#define C_ErrInvalidSize           (C_Base_Common + 14)


#endif /* COMMON_H */
