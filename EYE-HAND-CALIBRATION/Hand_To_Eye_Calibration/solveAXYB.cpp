
// Include Files
#include "solveAXYB.h"
#include "LogSO3.h"
#include "det.h"
#include "eig.h"
#include "pinv.h"
#include "rt_nonfinite.h"
#include "solvePQProblem.h"
#include "svd1.h"
#include "coder_array.h"
#include <algorithm>
#include <cmath>
#include <cstring>

// Function Declarations
static double rt_powd_snf(double u0, double u1);

// Function Definitions
//
// Arguments    : double u0
//                double u1
// Return Type  : double
//
static double rt_powd_snf(double u0, double u1)
{
  double y;
  if (std::isnan(u0) || std::isnan(u1)) {
    y = rtNaN;
  } else {
    double d;
    double d1;
    d = std::abs(u0);
    d1 = std::abs(u1);
    if (std::isinf(u1)) {
      if (d == 1.0) {
        y = 1.0;
      } else if (d > 1.0) {
        if (u1 > 0.0) {
          y = rtInf;
        } else {
          y = 0.0;
        }
      } else if (u1 > 0.0) {
        y = 0.0;
      } else {
        y = rtInf;
      }
    } else if (d1 == 0.0) {
      y = 1.0;
    } else if (d1 == 1.0) {
      if (u1 > 0.0) {
        y = u0;
      } else {
        y = 1.0 / u0;
      }
    } else if (u1 == 2.0) {
      y = u0 * u0;
    } else if ((u1 == 0.5) && (u0 >= 0.0)) {
      y = std::sqrt(u0);
    } else if ((u0 < 0.0) && (u1 > std::floor(u1))) {
      y = rtNaN;
    } else {
      y = std::pow(u0, u1);
    }
  }
  return y;
}

//
// method : 1 - steepest, stepsize est
//           2 - newton, stepsize est
//           3 - steepest, exact stepsize
//           4 - newton, exact stepsize
//
// Arguments    : const coder::array<double, 3U> &A
//                const coder::array<double, 3U> &B
//                int alpha
//                int method
//                double X_data[]
//                int X_size[2]
//                double Y_data[]
//                int Y_size[2]
// Return Type  : void
//
void solveAXYB(const coder::array<double, 3U> &A,
               const coder::array<double, 3U> &B, int alpha, int method,
               double X_data[], int X_size[2], double Y_data[], int Y_size[2])
{
  static const signed char b[36]{1, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0,
                                 0, 0, 1, 0, 0, 0, 0, 0, 0, 1, 0, 0,
                                 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 1};
  static const signed char b_b[9]{1, 0, 0, 0, 1, 0, 0, 0, -1};
  coder::array<double, 3U> c_A;
  coder::array<double, 3U> c_B;
  creal_T val[324];
  creal_T vec[324];
  double H[576];
  double H11[324];
  double b_H11[324];
  double P[162];
  double Q[162];
  double H12[108];
  double P_hat[81];
  double Q_hat[81];
  double c_H11[81];
  double H22[36];
  double b_H[36];
  double b_hat[27];
  double f[24];
  double f_subOpt[18];
  double lambda[18];
  double U[9];
  double V[9];
  double X0[9];
  double X_t[9];
  double X_t_data[9];
  double Y_t[9];
  double a__1[9];
  double d_A[9];
  double c_H[6];
  double xy[6];
  double b_A;
  double b_B;
  double d;
  double d1;
  double r;
  int i;
  int i1;
  int i2;
  int i3;
  int i4;
  int isExactStepsize;
  int isNewtonMethod;
  int re_tmp;
  int unnamed_idx_0;
  int unnamed_idx_1;
  int vec_tmp;
  //  Input Parameters
  //  param = defaultParam;
  isNewtonMethod = 0;
  isExactStepsize = 0;
  if (method == 2) {
    isNewtonMethod = 1;
  }
  if (method == 3) {
    isNewtonMethod = 0;
    isExactStepsize = 1;
  }
  if (method == 4) {
    isNewtonMethod = 1;
    isExactStepsize = 1;
  }
  //  J = 0.5*v'*H*v + f'*v + r
  //  v constains X,Y,x,y
  //  build H
  //  A,B : SO(3)
  std::memset(&H11[0], 0, 324U * sizeof(double));
  i = A.size(2);
  for (int b_i{0}; b_i < i; b_i++) {
    std::memset(&Q_hat[0], 0, 81U * sizeof(double));
    std::memset(&P_hat[0], 0, 81U * sizeof(double));
    for (i1 = 0; i1 < 3; i1++) {
      X_t_data[3 * i1] = B[i1 + 16 * b_i];
      X_t_data[3 * i1 + 1] = B[(i1 + 16 * b_i) + 4];
      X_t_data[3 * i1 + 2] = B[(i1 + 16 * b_i) + 8];
    }
    for (int j{0}; j < 3; j++) {
      signed char b_j[3];
      i1 = 3 * j;
      i2 = 3 * (j + 1);
      if (i1 + 1 > i2) {
        i1 = 0;
        i2 = 0;
        i3 = 0;
        i4 = 0;
      } else {
        i3 = i1;
        i4 = i2;
      }
      unnamed_idx_0 = i2 - i1;
      unnamed_idx_1 = i4 - i3;
      for (i2 = 0; i2 < unnamed_idx_1; i2++) {
        for (i4 = 0; i4 < unnamed_idx_0; i4++) {
          Q_hat[(i1 + i4) + 9 * (i3 + i2)] = X_t_data[i4 + unnamed_idx_0 * i2];
        }
      }
      //              P_hat([0+j 3+j 6+j], 1+3*(j-1):3*j) = A(:,:,i)';
      b_j[0] = static_cast<signed char>(j);
      b_j[1] = static_cast<signed char>(j + 3);
      b_j[2] = static_cast<signed char>(j + 6);
      for (i1 = 0; i1 < 3; i1++) {
        unnamed_idx_0 = j + 9 * b_j[i1];
        P_hat[unnamed_idx_0] = A[i1 + 16 * b_i];
        P_hat[unnamed_idx_0 + 3] = A[(i1 + 16 * b_i) + 4];
        P_hat[unnamed_idx_0 + 6] = A[(i1 + 16 * b_i) + 8];
      }
    }
    for (i1 = 0; i1 < 9; i1++) {
      for (i2 = 0; i2 < 9; i2++) {
        d = 0.0;
        for (i3 = 0; i3 < 9; i3++) {
          d += Q_hat[i1 + 9 * i3] * P_hat[i3 + 9 * i2];
        }
        c_H11[i1 + 9 * i2] = H11[i1 + 18 * (i2 + 9)] + d;
      }
    }
    for (i1 = 0; i1 < 9; i1++) {
      std::copy(
          &c_H11[i1 * 9],
          &c_H11[static_cast<int>(static_cast<unsigned int>(i1 * 9) + 9U)],
          &H11[i1 * 18 + 162]);
    }
  }
  for (i = 0; i < 324; i++) {
    H11[i] = -H11[i];
  }
  for (i = 0; i < 18; i++) {
    for (i1 = 0; i1 < 18; i1++) {
      unnamed_idx_0 = i1 + 18 * i;
      b_H11[unnamed_idx_0] = H11[unnamed_idx_0] + H11[i + 18 * i1];
    }
  }
  std::copy(&b_H11[0], &b_H11[324], &H11[0]);
  //  A,B : SE(3)
  std::memset(&H12[0], 0, 108U * sizeof(double));
  i = A.size(2);
  for (int b_i{0}; b_i < i; b_i++) {
    double b_H12[27];
    std::memset(&b_hat[0], 0, 27U * sizeof(double));
    b_hat[0] = B[16 * b_i + 12];
    b_hat[12] = B[16 * b_i + 12];
    b_hat[24] = B[16 * b_i + 12];
    b_hat[1] = B[16 * b_i + 13];
    b_hat[13] = B[16 * b_i + 13];
    b_hat[25] = B[16 * b_i + 13];
    b_hat[2] = B[16 * b_i + 14];
    b_hat[14] = B[16 * b_i + 14];
    b_hat[26] = B[16 * b_i + 14];
    for (i1 = 0; i1 < 9; i1++) {
      d = b_hat[i1];
      d1 = b_hat[i1 + 9];
      b_A = b_hat[i1 + 18];
      for (i2 = 0; i2 < 3; i2++) {
        b_H12[i1 + 9 * i2] =
            H12[(i1 + 18 * i2) + 9] -
            ((d * A[4 * i2 + 16 * b_i] + d1 * A[(4 * i2 + 16 * b_i) + 1]) +
             b_A * A[(4 * i2 + 16 * b_i) + 2]);
      }
    }
    for (i1 = 0; i1 < 3; i1++) {
      for (i2 = 0; i2 < 9; i2++) {
        unnamed_idx_0 = i2 + 9 * i1;
        H12[(i2 + 18 * i1) + 9] = b_H12[unnamed_idx_0];
        i3 = (i2 + 18 * (i1 + 3)) + 9;
        d = H12[i3] + b_hat[unnamed_idx_0];
        b_hat[unnamed_idx_0] = d;
        H12[i3] = d;
      }
    }
  }
  for (i = 0; i < 108; i++) {
    H12[i] *= alpha;
  }
  //  A,B : SE(3)
  for (i = 0; i < 36; i++) {
    H22[i] =
        static_cast<unsigned int>(A.size(2)) * static_cast<unsigned int>(b[i]);
  }
  i = A.size(2);
  for (int b_i{0}; b_i < i; b_i++) {
    for (i1 = 0; i1 < 3; i1++) {
      unnamed_idx_0 = 6 * i1 + 3;
      H22[unnamed_idx_0] -= A[4 * i1 + 16 * b_i];
      unnamed_idx_0 = 6 * i1 + 4;
      H22[unnamed_idx_0] -= A[(4 * i1 + 16 * b_i) + 1];
      unnamed_idx_0 = 6 * i1 + 5;
      H22[unnamed_idx_0] -= A[(4 * i1 + 16 * b_i) + 2];
    }
  }
  for (i = 0; i < 3; i++) {
    d = H22[i + 9];
    d1 = H22[i + 15];
    unnamed_idx_0 = 6 * (i + 3);
    H22[unnamed_idx_0] = H22[i + 3];
    H22[unnamed_idx_0 + 1] = d;
    H22[unnamed_idx_0 + 2] = d1;
  }
  for (i = 0; i < 36; i++) {
    H22[i] *= alpha;
  }
  for (i = 0; i < 18; i++) {
    std::copy(&H11[i * 18],
              &H11[static_cast<int>(static_cast<unsigned int>(i * 18) + 18U)],
              &H[i * 24]);
  }
  for (i = 0; i < 6; i++) {
    std::copy(&H12[i * 18],
              &H12[static_cast<int>(static_cast<unsigned int>(i * 18) + 18U)],
              &H[i * 24 + 432]);
  }
  for (i = 0; i < 18; i++) {
    for (i1 = 0; i1 < 6; i1++) {
      H[(i1 + 24 * i) + 18] = H12[i + 18 * i1];
    }
  }
  for (i = 0; i < 6; i++) {
    for (i1 = 0; i1 < 6; i1++) {
      H[(i1 + 24 * (i + 18)) + 18] = H22[i1 + 6 * i];
    }
  }
  //  build f
  //  A,B : SE(3)
  std::memset(&f[0], 0, 24U * sizeof(double));
  i = A.size(2);
  for (int b_i{0}; b_i < i; b_i++) {
    std::memset(&b_hat[0], 0, 27U * sizeof(double));
    b_hat[0] = B[16 * b_i + 12];
    b_hat[12] = B[16 * b_i + 12];
    b_hat[24] = B[16 * b_i + 12];
    b_hat[1] = B[16 * b_i + 13];
    b_hat[13] = B[16 * b_i + 13];
    b_hat[25] = B[16 * b_i + 13];
    b_hat[2] = B[16 * b_i + 14];
    b_hat[14] = B[16 * b_i + 14];
    b_hat[26] = B[16 * b_i + 14];
    for (i1 = 0; i1 < 9; i1++) {
      f[i1 + 9] -=
          (b_hat[i1] * A[16 * b_i + 12] + b_hat[i1 + 9] * A[16 * b_i + 13]) +
          b_hat[i1 + 18] * A[16 * b_i + 14];
    }
    for (i1 = 0; i1 < 3; i1++) {
      f[i1 + 18] += (A[4 * i1 + 16 * b_i] * A[16 * b_i + 12] +
                     A[(4 * i1 + 16 * b_i) + 1] * A[16 * b_i + 13]) +
                    A[(4 * i1 + 16 * b_i) + 2] * A[16 * b_i + 14];
      f[i1 + 21] -= A[(i1 + 16 * b_i) + 12];
    }
  }
  for (i = 0; i < 24; i++) {
    f[i] *= alpha;
  }
  //  build r
  //  A,B : SE(3)
  r = 0.0;
  i = A.size(2);
  for (int b_i{0}; b_i < i; b_i++) {
    d = A[16 * b_i + 12];
    b_A = d * d;
    d = B[16 * b_i + 12];
    b_B = d * d;
    d = A[16 * b_i + 13];
    b_A += d * d;
    d = B[16 * b_i + 13];
    b_B += d * d;
    d = A[16 * b_i + 14];
    b_A += d * d;
    d = B[16 * b_i + 14];
    b_B += d * d;
    r = (r + b_A) + b_B;
  }
  //  build H_subOpt
  for (i = 0; i < 6; i++) {
    for (i1 = 0; i1 < 6; i1++) {
      b_H[i1 + 6 * i] = H[(i1 + 24 * (i + 18)) + 18];
    }
  }
  coder::pinv(b_H, H22);
  //  build f_subOpt
  //  build r_subOpt
  //  J = 0.5*sum(lambda_i*(trace(PiX) + trace(QiY))^2) + trace(P0X) +
  //  trace(Q0Y) + c
  //  P,Q, lambda
  //  for symmetric matrix only
  for (i = 0; i < 18; i++) {
    d = 0.0;
    for (i1 = 0; i1 < 6; i1++) {
      d1 = 0.0;
      for (i2 = 0; i2 < 6; i2++) {
        d1 += H[i + 24 * (i2 + 18)] * H22[i2 + 6 * i1];
      }
      H12[i + 18 * i1] = d1;
      d += d1 * f[i1 + 18];
    }
    f_subOpt[i] = f[i] - d;
    for (i1 = 0; i1 < 18; i1++) {
      d = 0.0;
      for (i2 = 0; i2 < 6; i2++) {
        d += H12[i + 18 * i2] * H[i1 + 24 * (i2 + 18)];
      }
      H11[i + 18 * i1] = H[i + 24 * i1] - d;
    }
  }
  coder::eig(H11, vec, val);
  for (i = 0; i < 324; i++) {
    H11[i] = val[i].re;
  }
  for (int b_i{0}; b_i < 17; b_i++) {
    i = 16 - b_i;
    for (int j{0}; j <= i; j++) {
      i1 = j + 18 * j;
      d = H11[i1];
      i2 = 18 * (j + 1);
      i3 = (j + i2) + 1;
      d1 = H11[i3];
      if (d > d1) {
        for (i4 = 0; i4 < 18; i4++) {
          re_tmp = i4 + 18 * j;
          b_A = vec[re_tmp].re;
          b_B = vec[re_tmp].im;
          vec_tmp = i4 + i2;
          vec[re_tmp] = vec[vec_tmp];
          vec[vec_tmp].re = b_A;
          vec[vec_tmp].im = b_B;
        }
        H11[i1] = d1;
        H11[i3] = d;
      }
    }
  }
  for (int b_i{0}; b_i < 18; b_i++) {
    for (unnamed_idx_1 = 0; unnamed_idx_1 < 9; unnamed_idx_1++) {
      unnamed_idx_0 = unnamed_idx_1 + 18 * b_i;
      X_t[unnamed_idx_1] = vec[unnamed_idx_0].re;
      Y_t[unnamed_idx_1] = vec[unnamed_idx_0 + 9].re;
    }
    for (i = 0; i < 3; i++) {
      re_tmp = 3 * i + 9 * b_i;
      P[re_tmp] = X_t[i];
      Q[re_tmp] = Y_t[i];
      P[re_tmp + 1] = X_t[i + 3];
      Q[re_tmp + 1] = Y_t[i + 3];
      P[re_tmp + 2] = X_t[i + 6];
      Q[re_tmp + 2] = Y_t[i + 6];
    }
    for (i = 0; i < 3; i++) {
      unnamed_idx_0 = i + 9 * b_i;
      U[3 * i] = P[unnamed_idx_0];
      U[3 * i + 1] = P[unnamed_idx_0 + 3];
      U[3 * i + 2] = P[unnamed_idx_0 + 6];
    }
    for (i = 0; i < 3; i++) {
      re_tmp = 3 * i + 9 * b_i;
      P[re_tmp] = U[3 * i];
      unnamed_idx_0 = i + 9 * b_i;
      U[3 * i] = Q[unnamed_idx_0];
      vec_tmp = 3 * i + 1;
      P[re_tmp + 1] = U[vec_tmp];
      U[vec_tmp] = Q[unnamed_idx_0 + 3];
      vec_tmp = 3 * i + 2;
      P[re_tmp + 2] = U[vec_tmp];
      U[vec_tmp] = Q[unnamed_idx_0 + 6];
    }
    for (i = 0; i < 3; i++) {
      unnamed_idx_0 = 3 * i + 9 * b_i;
      Q[unnamed_idx_0] = U[3 * i];
      Q[unnamed_idx_0 + 1] = U[3 * i + 1];
      Q[unnamed_idx_0 + 2] = U[3 * i + 2];
    }
    lambda[b_i] = H11[b_i + 18 * b_i];
  }
  //  P0, Q0, c
  std::copy(&f_subOpt[0], &f_subOpt[9], &X_t[0]);
  std::copy(&f_subOpt[9], &f_subOpt[18], &Y_t[0]);
  c_A.set_size(3, 3, A.size(2));
  unnamed_idx_0 = A.size(2);
  for (i = 0; i < unnamed_idx_0; i++) {
    for (i1 = 0; i1 < 3; i1++) {
      c_A[3 * i1 + 9 * i] = A[4 * i1 + 16 * i];
      c_A[(3 * i1 + 9 * i) + 1] = A[(4 * i1 + 16 * i) + 1];
      c_A[(3 * i1 + 9 * i) + 2] = A[(4 * i1 + 16 * i) + 2];
    }
  }
  c_B.set_size(3, 3, B.size(2));
  unnamed_idx_0 = B.size(2);
  for (i = 0; i < unnamed_idx_0; i++) {
    for (i1 = 0; i1 < 3; i1++) {
      c_B[3 * i1 + 9 * i] = B[4 * i1 + 16 * i];
      c_B[(3 * i1 + 9 * i) + 1] = B[(4 * i1 + 16 * i) + 1];
      c_B[(3 * i1 + 9 * i) + 2] = B[(4 * i1 + 16 * i) + 2];
    }
  }
  std::memset(&U[0], 0, 9U * sizeof(double));
  std::memset(&V[0], 0, 9U * sizeof(double));
  i = A.size(2);
  for (int b_i{0}; b_i <= i - 2; b_i++) {
    double b_f[3];
    double dv[3];
    for (i1 = 0; i1 < 3; i1++) {
      for (i2 = 0; i2 < 3; i2++) {
        X_t_data[i1 + 3 * i2] =
            (c_B[3 * i1] * c_B[3 * i2 + 9 * (b_i + 1)] +
             c_B[3 * i1 + 1] * c_B[(3 * i2 + 9 * (b_i + 1)) + 1]) +
            c_B[3 * i1 + 2] * c_B[(3 * i2 + 9 * (b_i + 1)) + 2];
      }
    }
    LogSO3(X_t_data, b_f);
    for (i1 = 0; i1 < 3; i1++) {
      for (i2 = 0; i2 < 3; i2++) {
        d_A[i1 + 3 * i2] =
            (c_A[3 * i1] * c_A[3 * i2 + 9 * (b_i + 1)] +
             c_A[3 * i1 + 1] * c_A[(3 * i2 + 9 * (b_i + 1)) + 1]) +
            c_A[3 * i1 + 2] * c_A[(3 * i2 + 9 * (b_i + 1)) + 2];
      }
    }
    LogSO3(d_A, dv);
    for (i1 = 0; i1 < 3; i1++) {
      for (i2 = 0; i2 < 3; i2++) {
        unnamed_idx_0 = i2 + 3 * i1;
        U[unnamed_idx_0] += b_f[i2] * dv[i1];
        X_t_data[i1 + 3 * i2] = (c_B[i1] * c_B[i2 + 9 * (b_i + 1)] +
                                 c_B[i1 + 3] * c_B[(i2 + 9 * (b_i + 1)) + 3]) +
                                c_B[i1 + 6] * c_B[(i2 + 9 * (b_i + 1)) + 6];
      }
    }
    LogSO3(X_t_data, b_f);
    for (i1 = 0; i1 < 3; i1++) {
      for (i2 = 0; i2 < 3; i2++) {
        d_A[i1 + 3 * i2] = (c_A[i1] * c_A[i2 + 9 * (b_i + 1)] +
                            c_A[i1 + 3] * c_A[(i2 + 9 * (b_i + 1)) + 3]) +
                           c_A[i1 + 6] * c_A[(i2 + 9 * (b_i + 1)) + 6];
      }
    }
    LogSO3(d_A, dv);
    d = b_f[0];
    d1 = b_f[1];
    b_A = b_f[2];
    for (i1 = 0; i1 < 3; i1++) {
      b_B = dv[i1];
      V[3 * i1] += d * b_B;
      unnamed_idx_0 = 3 * i1 + 1;
      V[unnamed_idx_0] += d1 * b_B;
      unnamed_idx_0 = 3 * i1 + 2;
      V[unnamed_idx_0] += b_A * b_B;
    }
  }
  if (coder::det(U) > 0.0) {
    for (i = 0; i < 3; i++) {
      d_A[3 * i] = U[i];
      d_A[3 * i + 1] = U[i + 3];
      d_A[3 * i + 2] = U[i + 6];
    }
    for (i = 0; i < 3; i++) {
      d = d_A[i];
      d1 = d_A[i + 3];
      b_A = d_A[i + 6];
      for (i1 = 0; i1 < 3; i1++) {
        a__1[i + 3 * i1] =
            (d * U[3 * i1] + d1 * U[3 * i1 + 1]) + b_A * U[3 * i1 + 2];
      }
    }
    for (unnamed_idx_0 = 0; unnamed_idx_0 < 9; unnamed_idx_0++) {
      U[unnamed_idx_0] = rt_powd_snf(a__1[unnamed_idx_0], -0.5);
    }
    for (i = 0; i < 3; i++) {
      d = U[i];
      d1 = U[i + 3];
      b_A = U[i + 6];
      for (i1 = 0; i1 < 3; i1++) {
        X0[i + 3 * i1] =
            (d * d_A[3 * i1] + d1 * d_A[3 * i1 + 1]) + b_A * d_A[3 * i1 + 2];
      }
    }
  } else {
    coder::svd(U, d_A, a__1, X_t_data);
    for (i = 0; i < 3; i++) {
      d = X_t_data[i];
      d1 = X_t_data[i + 3];
      b_A = X_t_data[i + 6];
      for (i1 = 0; i1 < 3; i1++) {
        U[i + 3 * i1] = (d * static_cast<double>(b_b[3 * i1]) +
                         d1 * static_cast<double>(b_b[3 * i1 + 1])) +
                        b_A * static_cast<double>(b_b[3 * i1 + 2]);
      }
      d = U[i];
      d1 = U[i + 3];
      b_A = U[i + 6];
      for (i1 = 0; i1 < 3; i1++) {
        X0[i + 3 * i1] = (d * d_A[i1] + d1 * d_A[i1 + 3]) + b_A * d_A[i1 + 6];
      }
    }
  }
  if (coder::det(V) > 0.0) {
    for (i = 0; i < 3; i++) {
      d_A[3 * i] = V[i];
      d_A[3 * i + 1] = V[i + 3];
      d_A[3 * i + 2] = V[i + 6];
    }
    for (i = 0; i < 3; i++) {
      d = d_A[i];
      d1 = d_A[i + 3];
      b_A = d_A[i + 6];
      for (i1 = 0; i1 < 3; i1++) {
        a__1[i + 3 * i1] =
            (d * V[3 * i1] + d1 * V[3 * i1 + 1]) + b_A * V[3 * i1 + 2];
      }
    }
    for (unnamed_idx_0 = 0; unnamed_idx_0 < 9; unnamed_idx_0++) {
      U[unnamed_idx_0] = rt_powd_snf(a__1[unnamed_idx_0], -0.5);
    }
    for (i = 0; i < 3; i++) {
      d = U[i];
      d1 = U[i + 3];
      b_A = U[i + 6];
      for (i1 = 0; i1 < 3; i1++) {
        a__1[i + 3 * i1] =
            (d * d_A[3 * i1] + d1 * d_A[3 * i1 + 1]) + b_A * d_A[3 * i1 + 2];
      }
    }
  } else {
    coder::svd(V, d_A, a__1, X_t_data);
    for (i = 0; i < 3; i++) {
      d = X_t_data[i];
      d1 = X_t_data[i + 3];
      b_A = X_t_data[i + 6];
      for (i1 = 0; i1 < 3; i1++) {
        U[i + 3 * i1] = (d * static_cast<double>(b_b[3 * i1]) +
                         d1 * static_cast<double>(b_b[3 * i1 + 1])) +
                        b_A * static_cast<double>(b_b[3 * i1 + 2]);
      }
      d = U[i];
      d1 = U[i + 3];
      b_A = U[i + 6];
      for (i1 = 0; i1 < 3; i1++) {
        a__1[i + 3 * i1] = (d * d_A[i1] + d1 * d_A[i1 + 3]) + b_A * d_A[i1 + 6];
      }
    }
  }
  d = 0.0;
  for (i = 0; i < 6; i++) {
    d1 = 0.0;
    for (i1 = 0; i1 < 6; i1++) {
      d1 += 0.5 * f[i1 + 18] * H22[i1 + 6 * i];
    }
    d += d1 * f[i + 18];
  }
  solvePQProblem(lambda, P, Q, X_t, Y_t,
                 (0.5 * alpha * r + 3.0 * static_cast<double>(A.size(2))) - d,
                 X0, a__1, static_cast<double>(isNewtonMethod),
                 static_cast<double>(isExactStepsize));
  std::memset(&f_subOpt[0], 0, 18U * sizeof(double));
  for (i = 0; i < 3; i++) {
    X_t_data[3 * i] = X0[i];
    X_t[3 * i] = a__1[i];
    unnamed_idx_0 = 3 * i + 1;
    X_t_data[unnamed_idx_0] = X0[i + 3];
    X_t[unnamed_idx_0] = a__1[i + 3];
    unnamed_idx_0 = 3 * i + 2;
    X_t_data[unnamed_idx_0] = X0[i + 6];
    X_t[unnamed_idx_0] = a__1[i + 6];
  }
  for (int b_i{0}; b_i < 9; b_i++) {
    f_subOpt[b_i] = X_t_data[b_i];
    f_subOpt[b_i + 9] = X_t[b_i];
  }
  for (i = 0; i < 6; i++) {
    for (i1 = 0; i1 < 6; i1++) {
      b_H[i1 + 6 * i] = H[(i1 + 24 * (i + 18)) + 18];
    }
  }
  coder::pinv(b_H, H22);
  for (i = 0; i < 36; i++) {
    H22[i] = -H22[i];
  }
  for (i = 0; i < 6; i++) {
    d = 0.0;
    for (i1 = 0; i1 < 18; i1++) {
      d += H[(i + 24 * i1) + 18] * f_subOpt[i1];
    }
    c_H[i] = d + f[i + 18];
  }
  for (i = 0; i < 6; i++) {
    d = 0.0;
    for (i1 = 0; i1 < 6; i1++) {
      d += H22[i + 6 * i1] * c_H[i1];
    }
    xy[i] = d;
  }
  X_size[0] = 4;
  X_size[1] = 4;
  Y_size[0] = 4;
  Y_size[1] = 4;
  for (i = 0; i < 3; i++) {
    X_data[4 * i] = X0[3 * i];
    unnamed_idx_0 = 3 * i + 1;
    unnamed_idx_1 = 4 * i + 1;
    X_data[unnamed_idx_1] = X0[unnamed_idx_0];
    re_tmp = 3 * i + 2;
    vec_tmp = 4 * i + 2;
    X_data[vec_tmp] = X0[re_tmp];
    X_data[i + 12] = xy[i];
    Y_data[4 * i] = a__1[3 * i];
    Y_data[unnamed_idx_1] = a__1[unnamed_idx_0];
    Y_data[vec_tmp] = a__1[re_tmp];
    Y_data[i + 12] = xy[i + 3];
  }
  X_data[3] = 0.0;
  X_data[7] = 0.0;
  X_data[11] = 0.0;
  X_data[15] = 1.0;
  Y_data[3] = 0.0;
  Y_data[7] = 0.0;
  Y_data[11] = 0.0;
  Y_data[15] = 1.0;
}

//
// File trailer for solveAXYB.cpp
//
// [EOF]
//
