

#ifndef SOLVEPQPROBLEM_H
#define SOLVEPQPROBLEM_H

// Include Files
#include "rtwtypes.h"
#include <cstddef>
#include <cstdlib>

// Function Declarations
double solvePQProblem(const double lambda[18], const double P[162],
                      const double Q[162], const double P0[9],
                      const double Q0[9], double c, double X0[9], double Y0[9],
                      double isNewtonMethod, double isExactStepsize);

#endif
//
// File trailer for solvePQProblem.h
//
// [EOF]
//
