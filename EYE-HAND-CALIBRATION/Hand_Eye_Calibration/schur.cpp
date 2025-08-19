
// Include Files
#include "schur.h"
#include "rt_nonfinite.h"
#include "solveAXYB_rtwutil.h"
#include "xdhseqr.h"
#include "xnrm2.h"
#include "xzlarf.h"
#include <algorithm>
#include <cmath>
#include <cstring>

// Function Definitions
//
// Arguments    : double A[324]
//                double V[324]
// Return Type  : void
//
namespace coder {
void schur(double A[324], double V[324])
{
  double work[18];
  double xnorm;
  boolean_T p;
  p = true;
  for (int k{0}; k < 324; k++) {
    if (p) {
      xnorm = A[k];
      if (std::isinf(xnorm) || std::isnan(xnorm)) {
        p = false;
      }
    } else {
      p = false;
    }
  }
  if (!p) {
    int knt;
    for (int i{0}; i < 324; i++) {
      V[i] = rtNaN;
    }
    knt = 2;
    for (int k{0}; k < 17; k++) {
      if (knt <= 18) {
        std::memset(&V[(k * 18 + knt) + -1], 0,
                    static_cast<unsigned int>(-knt + 19) * sizeof(double));
      }
      knt++;
    }
    for (int i{0}; i < 324; i++) {
      A[i] = rtNaN;
    }
  } else {
    double tau[17];
    int i;
    int ia;
    int ix0;
    int knt;
    std::memset(&work[0], 0, 18U * sizeof(double));
    for (int b_i{0}; b_i < 17; b_i++) {
      double alpha1;
      int alpha1_tmp;
      int ic0;
      int im1n_tmp;
      int in;
      int iv0;
      int lastc;
      int lastv;
      im1n_tmp = b_i * 18 + 2;
      in = (b_i + 1) * 18;
      alpha1_tmp = (b_i + 18 * b_i) + 1;
      alpha1 = A[alpha1_tmp];
      if (b_i + 3 <= 18) {
        i = b_i + 1;
      } else {
        i = 16;
      }
      ix0 = i + im1n_tmp;
      tau[b_i] = 0.0;
      xnorm = internal::blas::c_xnrm2(16 - b_i, A, ix0);
      if (xnorm != 0.0) {
        double beta1;
        double beta1_tmp;
        beta1_tmp = A[alpha1_tmp];
        beta1 = rt_hypotd_snf(beta1_tmp, xnorm);
        if (beta1_tmp >= 0.0) {
          beta1 = -beta1;
        }
        if (std::abs(beta1) < 1.0020841800044864E-292) {
          knt = 0;
          i = (ix0 - b_i) + 15;
          do {
            knt++;
            for (int k{ix0}; k <= i; k++) {
              A[k - 1] *= 9.9792015476736E+291;
            }
            beta1 *= 9.9792015476736E+291;
            alpha1 *= 9.9792015476736E+291;
          } while ((std::abs(beta1) < 1.0020841800044864E-292) && (knt < 20));
          beta1 =
              rt_hypotd_snf(alpha1, internal::blas::c_xnrm2(16 - b_i, A, ix0));
          if (alpha1 >= 0.0) {
            beta1 = -beta1;
          }
          tau[b_i] = (beta1 - alpha1) / beta1;
          xnorm = 1.0 / (alpha1 - beta1);
          i = (ix0 - b_i) + 15;
          for (int k{ix0}; k <= i; k++) {
            A[k - 1] *= xnorm;
          }
          for (int k{0}; k < knt; k++) {
            beta1 *= 1.0020841800044864E-292;
          }
          alpha1 = beta1;
        } else {
          tau[b_i] = (beta1 - beta1_tmp) / beta1;
          xnorm = 1.0 / (beta1_tmp - beta1);
          i = (ix0 - b_i) + 15;
          for (int k{ix0}; k <= i; k++) {
            A[k - 1] *= xnorm;
          }
          alpha1 = beta1;
        }
      }
      A[alpha1_tmp] = 1.0;
      iv0 = (b_i + im1n_tmp) - 1;
      ic0 = in + 1;
      if (tau[b_i] != 0.0) {
        boolean_T exitg2;
        lastv = 16 - b_i;
        knt = (iv0 - b_i) + 16;
        while ((lastv + 1 > 0) && (A[knt] == 0.0)) {
          lastv--;
          knt--;
        }
        lastc = 18;
        exitg2 = false;
        while ((!exitg2) && (lastc > 0)) {
          int exitg1;
          knt = in + lastc;
          ia = knt;
          do {
            exitg1 = 0;
            if (ia <= knt + lastv * 18) {
              if (A[ia - 1] != 0.0) {
                exitg1 = 1;
              } else {
                ia += 18;
              }
            } else {
              lastc--;
              exitg1 = 2;
            }
          } while (exitg1 == 0);
          if (exitg1 == 1) {
            exitg2 = true;
          }
        }
      } else {
        lastv = -1;
        lastc = 0;
      }
      if (lastv + 1 > 0) {
        int i1;
        if (lastc != 0) {
          std::memset(&work[0], 0,
                      static_cast<unsigned int>(lastc) * sizeof(double));
          knt = iv0;
          i = (in + 18 * lastv) + 1;
          for (int k{ic0}; k <= i; k += 18) {
            i1 = (k + lastc) - 1;
            for (ia = k; ia <= i1; ia++) {
              ix0 = ia - k;
              work[ix0] += A[ia - 1] * A[knt];
            }
            knt++;
          }
        }
        if (!(-tau[b_i] == 0.0)) {
          knt = in;
          for (int k{0}; k <= lastv; k++) {
            xnorm = A[iv0 + k];
            if (xnorm != 0.0) {
              xnorm *= -tau[b_i];
              i = knt + 1;
              i1 = lastc + knt;
              for (ix0 = i; ix0 <= i1; ix0++) {
                A[ix0 - 1] += work[(ix0 - knt) - 1] * xnorm;
              }
            }
            knt += 18;
          }
        }
      }
      internal::reflapack::xzlarf(17 - b_i, 17 - b_i, b_i + im1n_tmp, tau[b_i],
                                  A, (b_i + in) + 2, work);
      A[alpha1_tmp] = alpha1;
    }
    std::copy(&A[0], &A[324], &V[0]);
    for (int k{16}; k >= 0; k--) {
      ia = (k + 1) * 18;
      for (int b_i{0}; b_i <= k; b_i++) {
        V[ia + b_i] = 0.0;
      }
      i = k + 3;
      for (int b_i{i}; b_i < 19; b_i++) {
        knt = ia + b_i;
        V[knt - 1] = V[knt - 19];
      }
    }
    std::memset(&V[0], 0, 18U * sizeof(double));
    V[0] = 1.0;
    std::memset(&work[0], 0, 18U * sizeof(double));
    for (int b_i{16}; b_i >= 0; b_i--) {
      knt = (b_i + b_i * 18) + 19;
      if (b_i + 1 < 17) {
        V[knt] = 1.0;
        internal::reflapack::xzlarf(17 - b_i, 16 - b_i, knt + 1, tau[b_i], V,
                                    knt + 19, work);
        ix0 = knt + 2;
        i = (knt - b_i) + 17;
        for (int k{ix0}; k <= i; k++) {
          V[k - 1] *= -tau[b_i];
        }
      }
      V[knt] = 1.0 - tau[b_i];
      for (int k{0}; k < b_i; k++) {
        V[(knt - k) - 1] = 0.0;
      }
    }
    internal::reflapack::eml_dlahqr(A, V);
    knt = 4;
    for (int k{0}; k < 15; k++) {
      if (knt <= 18) {
        std::memset(&A[(k * 18 + knt) + -1], 0,
                    static_cast<unsigned int>(-knt + 19) * sizeof(double));
      }
      knt++;
    }
  }
}

} // namespace coder

//
// File trailer for schur.cpp
//
// [EOF]
//
