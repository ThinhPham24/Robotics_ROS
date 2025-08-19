

// Include Files
#include "eig.h"
#include "rt_nonfinite.h"
#include "schur.h"
#include "solveAXYB_data.h"
#include "xzggev.h"
#include <algorithm>
#include <cmath>
#include <cstring>

// Function Definitions
//
// Arguments    : const double A[324]
//                creal_T V[324]
//                creal_T D[324]
// Return Type  : void
//
namespace coder {
void eig(const double A[324], creal_T V[324], creal_T D[324])
{
  double T[324];
  double scale;
  int k;
  boolean_T p;
  p = true;
  for (k = 0; k < 324; k++) {
    if (p) {
      scale = A[k];
      if (std::isinf(scale) || std::isnan(scale)) {
        p = false;
      }
    } else {
      p = false;
    }
  }
  if (!p) {
    int i;
    for (i = 0; i < 324; i++) {
      V[i].re = rtNaN;
      V[i].im = 0.0;
      D[i].re = 0.0;
      D[i].im = 0.0;
    }
    for (k = 0; k < 18; k++) {
      i = k + 18 * k;
      D[i].re = rtNaN;
      D[i].im = 0.0;
    }
  } else {
    int exitg1;
    int j;
    boolean_T exitg2;
    p = true;
    j = 0;
    exitg2 = false;
    while ((!exitg2) && (j < 18)) {
      k = 0;
      do {
        exitg1 = 0;
        if (k <= j) {
          if (!(A[k + 18 * j] == A[j + 18 * k])) {
            p = false;
            exitg1 = 1;
          } else {
            k++;
          }
        } else {
          j++;
          exitg1 = 2;
        }
      } while (exitg1 == 0);
      if (exitg1 == 1) {
        exitg2 = true;
      }
    }
    if (p) {
      double U[324];
      std::copy(&A[0], &A[324], &T[0]);
      schur(T, U);
      for (j = 0; j < 17; j++) {
        T[(j + 18 * j) + 1] = 0.0;
        for (k = 0; k <= j; k++) {
          T[k + 18 * (j + 1)] = 0.0;
        }
      }
      for (int i{0}; i < 324; i++) {
        V[i].re = U[i];
        V[i].im = 0.0;
        D[i].re = T[i];
        D[i].im = 0.0;
      }
    } else {
      p = true;
      j = 0;
      exitg2 = false;
      while ((!exitg2) && (j < 18)) {
        k = 0;
        do {
          exitg1 = 0;
          if (k <= j) {
            if (!(A[k + 18 * j] == -A[j + 18 * k])) {
              p = false;
              exitg1 = 1;
            } else {
              k++;
            }
          } else {
            j++;
            exitg1 = 2;
          }
        } while (exitg1 == 0);
        if (exitg1 == 1) {
          exitg2 = true;
        }
      }
      if (p) {
        double U[324];
        int i;
        std::copy(&A[0], &A[324], &T[0]);
        schur(T, U);
        std::memset(&D[0], 0, 324U * sizeof(creal_T));
        k = 1;
        do {
          exitg1 = 0;
          if (k <= 18) {
            if (k != 18) {
              i = k + 18 * (k - 1);
              scale = T[i];
              if (scale != 0.0) {
                scale = std::abs(scale);
                D[i - 1].re = 0.0;
                D[i - 1].im = scale;
                i = k + 18 * k;
                D[i].re = 0.0;
                D[i].im = -scale;
                k += 2;
              } else {
                k++;
              }
            } else {
              k++;
            }
          } else {
            exitg1 = 1;
          }
        } while (exitg1 == 0);
        for (i = 0; i < 324; i++) {
          V[i].re = U[i];
          V[i].im = 0.0;
        }
        j = 1;
        do {
          exitg1 = 0;
          if (j <= 18) {
            if (j != 18) {
              i = 18 * (j - 1);
              if (T[j + i] != 0.0) {
                int sgn;
                if (T[j + 18 * (j - 1)] < 0.0) {
                  sgn = 1;
                } else {
                  sgn = -1;
                }
                for (k = 0; k < 18; k++) {
                  double ai;
                  int i1;
                  int kend_tmp;
                  kend_tmp = k + i;
                  scale = V[kend_tmp].re;
                  i1 = k + 18 * j;
                  ai = static_cast<double>(sgn) * V[i1].re;
                  if (ai == 0.0) {
                    V[kend_tmp].re = scale / 1.4142135623730951;
                    V[kend_tmp].im = 0.0;
                  } else if (scale == 0.0) {
                    V[kend_tmp].re = 0.0;
                    V[kend_tmp].im = ai / 1.4142135623730951;
                  } else {
                    V[kend_tmp].re = scale / 1.4142135623730951;
                    V[kend_tmp].im = ai / 1.4142135623730951;
                  }
                  V[i1].re = V[kend_tmp].re;
                  V[i1].im = -V[kend_tmp].im;
                }
                j += 2;
              } else {
                j++;
              }
            } else {
              j++;
            }
          } else {
            exitg1 = 1;
          }
        } while (exitg1 == 0);
      } else {
        creal_T At[324];
        creal_T alpha1[18];
        creal_T beta1[18];
        double absxk;
        double ai;
        double ar;
        double colnorm;
        double t;
        int i;
        for (i = 0; i < 324; i++) {
          At[i].re = A[i];
          At[i].im = 0.0;
        }
        internal::reflapack::xzggev(At, &k, alpha1, beta1, V);
        for (int sgn{0}; sgn <= 306; sgn += 18) {
          int kend_tmp;
          colnorm = 0.0;
          scale = 3.3121686421112381E-170;
          kend_tmp = sgn + 18;
          for (k = sgn + 1; k <= kend_tmp; k++) {
            absxk = std::abs(V[k - 1].re);
            if (absxk > scale) {
              t = scale / absxk;
              colnorm = colnorm * t * t + 1.0;
              scale = absxk;
            } else {
              t = absxk / scale;
              colnorm += t * t;
            }
            absxk = std::abs(V[k - 1].im);
            if (absxk > scale) {
              t = scale / absxk;
              colnorm = colnorm * t * t + 1.0;
              scale = absxk;
            } else {
              t = absxk / scale;
              colnorm += t * t;
            }
          }
          colnorm = scale * std::sqrt(colnorm);
          for (j = sgn + 1; j <= kend_tmp; j++) {
            ar = V[j - 1].re;
            ai = V[j - 1].im;
            if (ai == 0.0) {
              absxk = ar / colnorm;
              scale = 0.0;
            } else if (ar == 0.0) {
              absxk = 0.0;
              scale = ai / colnorm;
            } else {
              absxk = ar / colnorm;
              scale = ai / colnorm;
            }
            V[j - 1].re = absxk;
            V[j - 1].im = scale;
          }
        }
        std::memset(&D[0], 0, 324U * sizeof(creal_T));
        for (k = 0; k < 18; k++) {
          ar = alpha1[k].re;
          ai = alpha1[k].im;
          t = beta1[k].re;
          colnorm = beta1[k].im;
          if (colnorm == 0.0) {
            if (ai == 0.0) {
              i = k + 18 * k;
              D[i].re = ar / t;
              D[i].im = 0.0;
            } else if (ar == 0.0) {
              i = k + 18 * k;
              D[i].re = 0.0;
              D[i].im = ai / t;
            } else {
              i = k + 18 * k;
              D[i].re = ar / t;
              D[i].im = ai / t;
            }
          } else if (t == 0.0) {
            if (ar == 0.0) {
              i = k + 18 * k;
              D[i].re = ai / colnorm;
              D[i].im = 0.0;
            } else if (ai == 0.0) {
              i = k + 18 * k;
              D[i].re = 0.0;
              D[i].im = -(ar / colnorm);
            } else {
              i = k + 18 * k;
              D[i].re = ai / colnorm;
              D[i].im = -(ar / colnorm);
            }
          } else {
            double brm;
            brm = std::abs(t);
            scale = std::abs(colnorm);
            if (brm > scale) {
              absxk = colnorm / t;
              scale = t + absxk * colnorm;
              i = k + 18 * k;
              D[i].re = (ar + absxk * ai) / scale;
              D[i].im = (ai - absxk * ar) / scale;
            } else if (scale == brm) {
              if (t > 0.0) {
                absxk = 0.5;
              } else {
                absxk = -0.5;
              }
              if (colnorm > 0.0) {
                scale = 0.5;
              } else {
                scale = -0.5;
              }
              i = k + 18 * k;
              D[i].re = (ar * absxk + ai * scale) / brm;
              D[i].im = (ai * absxk - ar * scale) / brm;
            } else {
              absxk = t / colnorm;
              scale = colnorm + absxk * t;
              i = k + 18 * k;
              D[i].re = (absxk * ar + ai) / scale;
              D[i].im = (absxk * ai - ar) / scale;
            }
          }
        }
      }
    }
  }
}

} // namespace coder

//
// File trailer for eig.cpp
//
// [EOF]
//
