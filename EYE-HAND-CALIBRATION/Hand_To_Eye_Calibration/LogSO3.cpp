

// Include Files
#include "LogSO3.h"
#include "rt_nonfinite.h"
#include <cmath>

// Function Definitions
//
// LieGroup Matlab Library [Syungkwon Ra, dearLenin@gmail.com]
//
// Arguments    : const double input[9]
//                double output[3]
// Return Type  : void
//
void LogSO3(const double input[9], double output[3])
{
  double cosTheta;
  double theta;
  //      cosTheta = (trace(input)-1)/2;
  cosTheta = (((input[0] + input[4]) + input[8]) - 1.0) * 0.5;
  if (cosTheta > 1.0) {
    cosTheta = 1.0;
  } else if (cosTheta < -1.0) {
    cosTheta = -1.0;
  }
  theta = std::acos(cosTheta);
  if (std::abs(theta) < 1.0E-7) {
    output[0] = 0.0;
    output[1] = 0.0;
    output[2] = 0.0;
  } else if (std::abs(theta - 3.1415926535897931) < 1.0E-7) {
    int b_k;
    int k;
    boolean_T exitg1;
    k = 0;
    b_k = 0;
    exitg1 = false;
    while ((!exitg1) && (b_k < 3)) {
      k = b_k;
      if (std::abs(input[b_k + 3 * b_k] + 1.0) > 1.0E-7) {
        exitg1 = true;
      } else {
        b_k++;
      }
    }
    output[0] = input[3 * k];
    output[1] = input[3 * k + 1];
    output[2] = input[3 * k + 2];
    cosTheta = input[k + 3 * k] + 1.0;
    output[k] = cosTheta;
    cosTheta = std::sqrt(2.0 * cosTheta);
    output[0] = output[0] / cosTheta * theta;
    output[1] = output[1] / cosTheta * theta;
    output[2] = output[2] / cosTheta * theta;
  } else {
    //              output = zeros(3,1);
    //              w_hat = (input-input')*(theta/(2*sin(theta)));
    //              output(1,1) = w_hat(3,2);
    //              output(2,1) = w_hat(1,3);
    //              output(3,1) = w_hat(2,1);
    //              output = [w_hat(3,2); w_hat(1,3); w_hat(2,1)];
    cosTheta = theta / (2.0 * std::sin(theta));
    output[0] = (input[5] - input[7]) * cosTheta;
    output[1] = (input[6] - input[2]) * cosTheta;
    output[2] = (input[1] - input[3]) * cosTheta;
  }
}

//
// File trailer for LogSO3.cpp
//
// [EOF]
//
