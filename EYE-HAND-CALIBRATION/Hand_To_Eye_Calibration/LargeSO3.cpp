

// Include Files
#include "LargeSO3.h"
#include "rt_nonfinite.h"
#include <cmath>
#include <cstring>

// Function Definitions
//
// Arguments    : double w[3]
//                double R[9]
// Return Type  : void
//
void LargeSO3(double w[3], double R[9])
{
  double absxk;
  double scale;
  double t;
  double theta;
  scale = 3.3121686421112381E-170;
  absxk = std::abs(w[0]);
  if (absxk > 3.3121686421112381E-170) {
    theta = 1.0;
    scale = absxk;
  } else {
    t = absxk / 3.3121686421112381E-170;
    theta = t * t;
  }
  absxk = std::abs(w[1]);
  if (absxk > scale) {
    t = scale / absxk;
    theta = theta * t * t + 1.0;
    scale = absxk;
  } else {
    t = absxk / scale;
    theta += t * t;
  }
  absxk = std::abs(w[2]);
  if (absxk > scale) {
    t = scale / absxk;
    theta = theta * t * t + 1.0;
    scale = absxk;
  } else {
    t = absxk / scale;
    theta += t * t;
  }
  theta = scale * std::sqrt(theta);
  if (theta < 1.0E-14) {
    std::memset(&R[0], 0, 9U * sizeof(double));
    R[0] = 1.0;
    R[4] = 1.0;
    R[8] = 1.0;
  } else {
    double t0;
    double t1;
    w[0] /= theta;
    w[1] /= theta;
    w[2] /= theta;
    scale = std::sin(theta);
    theta = std::cos(theta);
    t0 = w[2] * scale;
    t1 = w[1] * scale;
    scale *= w[0];
    R[0] = w[0] * w[0] * (1.0 - theta) + theta;
    absxk = w[0] * w[1] * (1.0 - theta);
    R[3] = absxk - t0;
    t = w[0] * w[2] * (1.0 - theta);
    R[6] = t + t1;
    R[1] = absxk + t0;
    R[4] = w[1] * w[1] * (1.0 - theta) + theta;
    absxk = w[1] * w[2] * (1.0 - theta);
    R[7] = absxk - scale;
    R[2] = t - t1;
    R[5] = absxk + scale;
    R[8] = w[2] * w[2] * (1.0 - theta) + theta;
    //
    //      R = zeros(3);
    //      R(1,1)=w0 * w0 * vt + ct;
    //      R(2,1)=w0 * w1 * vt + t0;
    //      R(3,1)=w0 * w2 * vt - t1;
    //      R(1,2)=w0 * w1 * vt - t0;
    //      R(2,2)=w1 * w1 * vt + ct;
    //      R(3,2)=w1 * w2 * vt + t2;
    //      R(1,3)=w0 * w2 * vt + t1;
    //      R(2,3)=w1 * w2 * vt - t2;
    //      R(3,3)=w2 * w2 * vt + ct;
  }
}

//
// File trailer for LargeSO3.cpp
//
// [EOF]
//
