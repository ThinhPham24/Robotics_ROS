

// Include Files
#include "pinv.h"
#include "rt_nonfinite.h"
#include "svd.h"
#include <cmath>
#include <cstring>

// Function Definitions
//
// Arguments    : const double A[36]
//                double X[36]
// Return Type  : void
//
namespace coder {
void pinv(const double A[36], double X[36])
{
  double absx;
  int br;
  int vcol;
  boolean_T p;
  p = true;
  for (br = 0; br < 36; br++) {
    X[br] = 0.0;
    if (p) {
      absx = A[br];
      if (std::isinf(absx) || std::isnan(absx)) {
        p = false;
      }
    } else {
      p = false;
    }
  }
  if (!p) {
    for (int i{0}; i < 36; i++) {
      X[i] = rtNaN;
    }
  } else {
    double U[36];
    double V[36];
    double s[6];
    int r;
    internal::b_svd(A, U, s, V);
    absx = std::abs(s[0]);
    if (std::isinf(absx) || std::isnan(absx)) {
      absx = rtNaN;
    } else if (absx < 4.4501477170144028E-308) {
      absx = 4.94065645841247E-324;
    } else {
      std::frexp(absx, &vcol);
      absx = std::ldexp(1.0, vcol - 53);
    }
    absx *= 6.0;
    r = -1;
    br = 0;
    while ((br < 6) && (s[br] > absx)) {
      r++;
      br++;
    }
    if (r + 1 > 0) {
      int i;
      int j;
      vcol = 1;
      for (j = 0; j <= r; j++) {
        absx = 1.0 / s[j];
        i = vcol + 5;
        for (br = vcol; br <= i; br++) {
          V[br - 1] *= absx;
        }
        vcol += 6;
      }
      for (vcol = 0; vcol <= 30; vcol += 6) {
        i = vcol + 1;
        j = vcol + 6;
        if (i <= j) {
          std::memset(&X[i + -1], 0,
                      static_cast<unsigned int>((j - i) + 1) * sizeof(double));
        }
      }
      br = 0;
      for (vcol = 0; vcol <= 30; vcol += 6) {
        int ar;
        ar = -1;
        br++;
        i = br + 6 * r;
        for (int ib{br}; ib <= i; ib += 6) {
          int i1;
          j = vcol + 1;
          i1 = vcol + 6;
          for (int ic{j}; ic <= i1; ic++) {
            X[ic - 1] += U[ib - 1] * V[(ar + ic) - vcol];
          }
          ar += 6;
        }
      }
    }
  }
}

} // namespace coder

//
// File trailer for pinv.cpp
//
// [EOF]
//
