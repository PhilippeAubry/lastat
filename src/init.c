/*
 * init.c
 *
 * Central registration of all .Call routines exposed by this package to R.
 * Every new function added to the C kernel and wrapped for R must be
 * declared here.
 */

#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

/* declarations of the R-facing wrapper functions */
extern SEXP R_StoppingCriterion(SEXP x, SEXP y, SEXP criterion);
extern SEXP R_GetConstants(void);

extern SEXP R_ComputeDrawingProbabilitiesRobust_CPS(SEXP n, SEXP w);
extern SEXP R_ComputeCIPFromDrawingProbabilities_CPS(SEXP pn, SEXP gN, SEXP b, SEXP p);
extern SEXP R_ComputeCIP_CPS(SEXP w, SEXP sampleSize, SEXP epsilon);
extern SEXP R_ComputeUIP_CPS(SEXP pi, SEXP sampleSize, SEXP criterion, SEXP epsilon);
extern SEXP R_ComputeJointCIP_CPS(SEXP pi, SEXP w, SEXP sampleSize);
extern SEXP R_GenerateSampleIndicatorSequential_CPS(SEXP sampleSize, SEXP populationSize,
                                                    SEXP b, SEXP p, SEXP streamIndex);
extern SEXP R_MonteCarloJointInclusionMatrix(SEXP sampleSize, SEXP populationSize,
                                              SEXP b, SEXP p, SEXP streamIndex,
                                              SEXP numberOfReplications);
extern SEXP R_MonteCarloSampleMeanDistribution_CPS(SEXP sampleSize, SEXP populationSize,
                                                SEXP b, SEXP p, SEXP y,
                                                SEXP streamIndex, SEXP numberOfReplications);
extern SEXP R_MonteCarloRIyDistribution_CPS(SEXP sampleSize, SEXP populationSize,
                                         SEXP b, SEXP p, SEXP y,
                                         SEXP streamIndex, SEXP numberOfReplications);
extern SEXP R_ComputeInclusionProbabilitiesFromSizeVariable(SEXP sizeVariable, SEXP sampleSize);

extern SEXP R_InitializeRNGStream(SEXP streamIndex, SEXP seed);
extern SEXP R_InitializeRNGType(SEXP streamIndex, SEXP type);
extern SEXP R_RandomUniform(SEXP streamIndex);
extern SEXP R_RandomUniformVector(SEXP streamIndex, SEXP n);
extern SEXP R_RandomIndex(SEXP upperBound, SEXP streamIndex);

/* sampling-variance / sample-size wrapper functions (r_wrapper_sampling.c) */
extern SEXP R_SampleSizeVarQuadraticSolver_IID(SEXP kurtosis, SEXP thresholdCV, SEXP epsilon);
extern SEXP R_SampleSizeVarQuadraticSolver_SRSWR(SEXP populationSize, SEXP kurtosis, SEXP thresholdCV, SEXP epsilon);
extern SEXP R_SampleSizeVarQuadraticSolver_SRSWOR(SEXP populationSize, SEXP kurtosis, SEXP thresholdCV, SEXP epsilon);
extern SEXP R_SampleSizeVarSuperpopQuadraticSolver_SRSWR(SEXP populationSize, SEXP kurtosis, SEXP thresholdCV, SEXP epsilon);
extern SEXP R_SampleSizeVarSuperpopQuadraticSolver_SRSWOR(SEXP populationSize, SEXP kurtosis, SEXP thresholdCV, SEXP epsilon);
extern SEXP R_SampleSizeVar_IID(SEXP kurtosis, SEXP thresholdCV, SEXP epsilon, SEXP computation);
extern SEXP R_SampleSizeVar(SEXP populationSize, SEXP kurtosis, SEXP thresholdCV, SEXP epsilon,
                            SEXP computation, SEXP samplingMethod, SEXP framework);
extern SEXP R_VarS2_IID(SEXP sampleSize, SEXP kurtosis, SEXP mu2);
extern SEXP R_VarS2_SRSWR(SEXP populationSize, SEXP sampleSize, SEXP kurtosis, SEXP mu2);
extern SEXP R_VarS2_SRSWOR(SEXP populationSize, SEXP sampleSize, SEXP kurtosis, SEXP mu2);
extern SEXP R_SuperpopVarS2_SRSWR(SEXP populationSize, SEXP sampleSize, SEXP kurtosis, SEXP mu2);
extern SEXP R_SuperpopVarS2_SRSWOR(SEXP populationSize, SEXP sampleSize, SEXP kurtosis, SEXP mu2);
extern SEXP R_SuperpopExpDesignVarS2_SRSWR(SEXP populationSize, SEXP sampleSize, SEXP kurtosis, SEXP mu2);
extern SEXP R_SuperpopExpDesignVarS2_SRSWOR(SEXP populationSize, SEXP sampleSize, SEXP kurtosis, SEXP mu2);
extern SEXP R_CV_S2_IID(SEXP sampleSize, SEXP kurtosis);
extern SEXP R_CV_S2_SRSWR(SEXP populationSize, SEXP sampleSize, SEXP kurtosis);
extern SEXP R_CV_S2_SRSWOR(SEXP populationSize, SEXP sampleSize, SEXP kurtosis);
extern SEXP R_CV_SuperpopExpDesignVar_SRSWR(SEXP populationSize, SEXP sampleSize, SEXP kurtosis);
extern SEXP R_CV_SuperpopExpDesignVar_SRSWOR(SEXP populationSize, SEXP sampleSize, SEXP kurtosis);
extern SEXP R_SuperpopExpB2_Approx(SEXP populationSize, SEXP kurtosis);

static const R_CallMethodDef CallEntries[] = {
    {"R_StoppingCriterion",                             (DL_FUNC) &R_StoppingCriterion,                             3},
    {"R_GetConstants",                                   (DL_FUNC) &R_GetConstants,                                   0},
    {"R_ComputeDrawingProbabilitiesRobust_CPS",              (DL_FUNC) &R_ComputeDrawingProbabilitiesRobust_CPS,              2},
    {"R_ComputeCIPFromDrawingProbabilities_CPS",             (DL_FUNC) &R_ComputeCIPFromDrawingProbabilities_CPS,             4},
    {"R_ComputeCIP_CPS",                                     (DL_FUNC) &R_ComputeCIP_CPS,                                     3},
    {"R_ComputeUIP_CPS",                                     (DL_FUNC) &R_ComputeUIP_CPS,                                     4},
    {"R_ComputeJointCIP_CPS",                                (DL_FUNC) &R_ComputeJointCIP_CPS,                                3},
    {"R_GenerateSampleIndicatorSequential_CPS",           (DL_FUNC) &R_GenerateSampleIndicatorSequential_CPS,           5},
    {"R_MonteCarloJointInclusionMatrix",                 (DL_FUNC) &R_MonteCarloJointInclusionMatrix,                 6},
    {"R_MonteCarloSampleMeanDistribution_CPS",               (DL_FUNC) &R_MonteCarloSampleMeanDistribution_CPS,               7},
    {"R_MonteCarloRIyDistribution_CPS",                      (DL_FUNC) &R_MonteCarloRIyDistribution_CPS,                      7},
    {"R_ComputeInclusionProbabilitiesFromSizeVariable",  (DL_FUNC) &R_ComputeInclusionProbabilitiesFromSizeVariable,  2},
    {"R_InitializeRNGStream",                            (DL_FUNC) &R_InitializeRNGStream,                            2},
    {"R_InitializeRNGType",                              (DL_FUNC) &R_InitializeRNGType,                              2},
    {"R_RandomUniform",                                  (DL_FUNC) &R_RandomUniform,                                  1},
    {"R_RandomUniformVector",                            (DL_FUNC) &R_RandomUniformVector,                            2},
    {"R_RandomIndex",                                    (DL_FUNC) &R_RandomIndex,                                    2},
    {"R_SampleSizeVarQuadraticSolver_IID",               (DL_FUNC) &R_SampleSizeVarQuadraticSolver_IID,               3},
    {"R_SampleSizeVarQuadraticSolver_SRSWR",              (DL_FUNC) &R_SampleSizeVarQuadraticSolver_SRSWR,              4},
    {"R_SampleSizeVarQuadraticSolver_SRSWOR",             (DL_FUNC) &R_SampleSizeVarQuadraticSolver_SRSWOR,             4},
    {"R_SampleSizeVarSuperpopQuadraticSolver_SRSWR",      (DL_FUNC) &R_SampleSizeVarSuperpopQuadraticSolver_SRSWR,      4},
    {"R_SampleSizeVarSuperpopQuadraticSolver_SRSWOR",     (DL_FUNC) &R_SampleSizeVarSuperpopQuadraticSolver_SRSWOR,     4},
    {"R_SampleSizeVar_IID",                               (DL_FUNC) &R_SampleSizeVar_IID,                               4},
    {"R_SampleSizeVar",                                   (DL_FUNC) &R_SampleSizeVar,                                   7},
    {"R_VarS2_IID",                                       (DL_FUNC) &R_VarS2_IID,                                       3},
    {"R_VarS2_SRSWR",                                     (DL_FUNC) &R_VarS2_SRSWR,                                     4},
    {"R_VarS2_SRSWOR",                                    (DL_FUNC) &R_VarS2_SRSWOR,                                    4},
    {"R_SuperpopVarS2_SRSWR",                             (DL_FUNC) &R_SuperpopVarS2_SRSWR,                             4},
    {"R_SuperpopVarS2_SRSWOR",                            (DL_FUNC) &R_SuperpopVarS2_SRSWOR,                            4},
    {"R_SuperpopExpDesignVarS2_SRSWR",                    (DL_FUNC) &R_SuperpopExpDesignVarS2_SRSWR,                    4},
    {"R_SuperpopExpDesignVarS2_SRSWOR",                   (DL_FUNC) &R_SuperpopExpDesignVarS2_SRSWOR,                   4},
    {"R_CV_S2_IID",                                      (DL_FUNC) &R_CV_S2_IID,                                      2},
    {"R_CV_S2_SRSWR",                                    (DL_FUNC) &R_CV_S2_SRSWR,                                    3},
    {"R_CV_S2_SRSWOR",                                   (DL_FUNC) &R_CV_S2_SRSWOR,                                   3},
    {"R_CV_SuperpopExpDesignVar_SRSWR",                   (DL_FUNC) &R_CV_SuperpopExpDesignVar_SRSWR,                   3},
    {"R_CV_SuperpopExpDesignVar_SRSWOR",                  (DL_FUNC) &R_CV_SuperpopExpDesignVar_SRSWOR,                  3},
    {"R_SuperpopExpB2_Approx",                            (DL_FUNC) &R_SuperpopExpB2_Approx,                            2},
    {NULL, NULL, 0}
};

void R_init_lastat(DllInfo* dll)
{
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
