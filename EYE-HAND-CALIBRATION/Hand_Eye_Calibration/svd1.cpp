

// Include Files
#include "svd1.h"
#include "rt_nonfinite.h"
#include "svd.h"
#include <cmath>
#include <cstring>

// Function Definitions
//
// Arguments    : const double A[9]
//                double U[9]
//                double S[9]
//                double V[9]
// Return Type  : void
//
namespace coder {
void svd(const double A[9], double U[9], double S[9], double V[9])
{
  double s[3];
  boolean_T p;
  p = true;
  for (int k{0}; k < 9; k++) {
    if (p) {
      double d;
      d = A[k];
      if (std::isinf(d) || std::isnan(d)) {
        p = false;
      }
    } else {
      p = false;
    }
  }
  if (p) {
    internal::c_svd(A, U, s, V);
  } else {
    s[0] = rtNaN;
    s[1] = rtNaN;
    s[2] = rtNaN;
    for (int k{0}; k < 9; k++) {
      U[k] = rtNaN;
      V[k] = rtNaN;
    }
  }
  std::memset(&S[0], 0, 9U * sizeof(double));
  S[0] = s[0];
  S[4] = s[1];
  S[8] = s[2];
}

} // namespace coder

//
// File trailer for svd1.cpp
//
// [EOF]
//
