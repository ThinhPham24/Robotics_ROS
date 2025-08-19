

// Include Files
#include "solvePQProblem.h"
#include "LargeSO3.h"
#include "minOrMax.h"
#include "norm.h"
#include "pinv.h"
#include "rt_nonfinite.h"
#include <algorithm>
#include <cmath>
#include <cstring>

// Function Definitions
//
// X,Y : SO(3)
//
// Arguments    : const double lambda[18]
//                const double P[162]
//                const double Q[162]
//                const double P0[9]
//                const double Q0[9]
//                double c
//                double X0[9]
//                double Y0[9]
//                double isNewtonMethod
//                double isExactStepsize
// Return Type  : double
//
double solvePQProblem(const double lambda[18], const double P[162],
                      const double Q[162], const double P0[9],
                      const double Q0[9], double c, double X0[9], double Y0[9],
                      double isNewtonMethod, double isExactStepsize)
{
  static const signed char b_b[9]{1, 0, 0, 0, 1, 0, 0, 0, 1};
  double H[36];
  double b_M0[9];
  double J;
  int i;
  boolean_T exitg1;
  J = 0.0;
  //  X,Y : SO(3)
  i = 0;
  exitg1 = false;
  while ((!exitg1) && (i < 2000)) {
    double M[162];
    double N[162];
    double a[54];
    double b[54];
    double M0[9];
    double N0[9];
    double W[9];
    double WX[9];
    double WY[9];
    double a0_tmp_tmp[9];
    double a_tmp[9];
    double b0_tmp_tmp[9];
    double d_a_tmp[9];
    double b_d[6];
    double b_g[6];
    double c_d[3];
    double absxk;
    double b_a;
    double c_a;
    double c_g;
    double d;
    double d1;
    double f_2dot;
    double g;
    double scale;
    double t;
    int aoffset;
    int c_i;
    int coffset;
    int d_i;
    int i1;
    int i2;
    int j;
    //  find direction and stepsize
    for (int b_i{0}; b_i < 18; b_i++) {
      int b_a_tmp;
      int c_a_tmp;
      for (j = 0; j < 3; j++) {
        coffset = j * 3;
        c_i = j + 9 * b_i;
        for (d_i = 0; d_i < 3; d_i++) {
          d = X0[3 * d_i];
          g = X0[3 * d_i + 1];
          scale = X0[3 * d_i + 2];
          a_tmp[j + 3 * d_i] =
              (P[c_i] * d + P[c_i + 3] * g) + P[c_i + 6] * scale;
          M0[coffset + d_i] =
              (d * P[j % 3 + 9 * b_i] + g * P[((j + 3) % 3 + 9 * b_i) + 3]) +
              scale * P[((j + 6) % 3 + 9 * b_i) + 6];
        }
      }
      for (c_i = 0; c_i < 9; c_i++) {
        M0[c_i] -= a_tmp[c_i];
      }
      a[3 * b_i] = -M0[7];
      b_a_tmp = 3 * b_i + 1;
      a[b_a_tmp] = M0[6];
      c_a_tmp = 3 * b_i + 2;
      a[c_a_tmp] = -M0[3];
      for (j = 0; j < 3; j++) {
        coffset = j * 3;
        for (d_i = 0; d_i < 3; d_i++) {
          aoffset = d_i * 3;
          M0[coffset + d_i] =
              (Y0[aoffset] * Q[j % 3 + 9 * b_i] +
               Y0[aoffset + 1] * Q[((j + 3) % 3 + 9 * b_i) + 3]) +
              Y0[aoffset + 2] * Q[((j + 6) % 3 + 9 * b_i) + 6];
        }
      }
      for (c_i = 0; c_i < 3; c_i++) {
        i1 = c_i + 9 * b_i;
        for (i2 = 0; i2 < 3; i2++) {
          coffset = c_i + 3 * i2;
          W[coffset] =
              M0[coffset] - ((Q[i1] * Y0[3 * i2] + Q[i1 + 3] * Y0[3 * i2 + 1]) +
                             Q[i1 + 6] * Y0[3 * i2 + 2]);
        }
      }
      b[3 * b_i] = -W[7];
      b[b_a_tmp] = W[6];
      b[c_a_tmp] = -W[3];
      for (j = 0; j < 3; j++) {
        coffset = j * 3;
        for (d_i = 0; d_i < 3; d_i++) {
          aoffset = d_i * 3;
          M0[coffset + d_i] =
              (X0[aoffset] * P[j % 3 + 9 * b_i] +
               X0[aoffset + 1] * P[((j + 3) % 3 + 9 * b_i) + 3]) +
              X0[aoffset + 2] * P[((j + 6) % 3 + 9 * b_i) + 6];
        }
      }
      for (c_i = 0; c_i < 3; c_i++) {
        aoffset = 3 * c_i + 9 * b_i;
        M[aoffset] = 0.5 * (M0[3 * c_i] + a_tmp[3 * c_i]);
        coffset = 3 * c_i + 1;
        M[aoffset + 1] = 0.5 * (M0[coffset] + a_tmp[coffset]);
        coffset = 3 * c_i + 2;
        M[aoffset + 2] = 0.5 * (M0[coffset] + a_tmp[coffset]);
      }
      for (j = 0; j < 3; j++) {
        coffset = j * 3;
        for (d_i = 0; d_i < 3; d_i++) {
          aoffset = d_i * 3;
          M0[coffset + d_i] =
              (Y0[aoffset] * Q[j % 3 + 9 * b_i] +
               Y0[aoffset + 1] * Q[((j + 3) % 3 + 9 * b_i) + 3]) +
              Y0[aoffset + 2] * Q[((j + 6) % 3 + 9 * b_i) + 6];
        }
      }
      for (c_i = 0; c_i < 3; c_i++) {
        i1 = c_i + 9 * b_i;
        for (i2 = 0; i2 < 3; i2++) {
          aoffset = c_i + 3 * i2;
          b_M0[aoffset] =
              M0[aoffset] + ((Q[i1] * Y0[3 * i2] + Q[i1 + 3] * Y0[3 * i2 + 1]) +
                             Q[i1 + 6] * Y0[3 * i2 + 2]);
        }
      }
      for (c_i = 0; c_i < 3; c_i++) {
        aoffset = 3 * c_i + 9 * b_i;
        N[aoffset] = 0.5 * b_M0[3 * c_i];
        N[aoffset + 1] = 0.5 * b_M0[3 * c_i + 1];
        N[aoffset + 2] = 0.5 * b_M0[3 * c_i + 2];
      }
    }
    for (j = 0; j < 3; j++) {
      coffset = j * 3;
      d = P0[j];
      g = P0[j + 3];
      scale = P0[j + 6];
      for (int b_i{0}; b_i < 3; b_i++) {
        absxk = X0[3 * b_i];
        t = X0[3 * b_i + 1];
        d1 = X0[3 * b_i + 2];
        a0_tmp_tmp[j + 3 * b_i] = (d * absxk + g * t) + scale * d1;
        M0[coffset + b_i] = (absxk * d + t * g) + d1 * scale;
      }
    }
    for (c_i = 0; c_i < 9; c_i++) {
      W[c_i] = M0[c_i] - a0_tmp_tmp[c_i];
    }
    for (j = 0; j < 3; j++) {
      coffset = j * 3;
      d = Q0[j];
      g = Q0[j + 3];
      scale = Q0[j + 6];
      for (int b_i{0}; b_i < 3; b_i++) {
        absxk = Y0[3 * b_i];
        t = Y0[3 * b_i + 1];
        d1 = Y0[3 * b_i + 2];
        b0_tmp_tmp[j + 3 * b_i] = (d * absxk + g * t) + scale * d1;
        N0[coffset + b_i] = (absxk * d + t * g) + d1 * scale;
      }
    }
    for (c_i = 0; c_i < 9; c_i++) {
      d = N0[c_i];
      g = b0_tmp_tmp[c_i];
      a_tmp[c_i] = d - g;
      M0[c_i] = 0.5 * (M0[c_i] + a0_tmp_tmp[c_i]);
      d = 0.5 * (d + g);
      N0[c_i] = d;
    }
    //  gradient
    for (int b_i{0}; b_i < 6; b_i++) {
      b_g[b_i] = 0.0;
    }
    for (int b_i{0}; b_i < 18; b_i++) {
      for (c_i = 0; c_i < 3; c_i++) {
        aoffset = 3 * c_i + 9 * b_i;
        d_a_tmp[3 * c_i] = M[aoffset] + N[aoffset];
        d_a_tmp[3 * c_i + 1] = M[aoffset + 1] + N[aoffset + 1];
        d_a_tmp[3 * c_i + 2] = M[aoffset + 2] + N[aoffset + 2];
      }
      b_a = lambda[b_i] * ((d_a_tmp[0] + d_a_tmp[4]) + d_a_tmp[8]);
      b_d[0] = b_g[0] + b_a * a[3 * b_i];
      b_d[3] = b_g[3] + b_a * b[3 * b_i];
      aoffset = 3 * b_i + 1;
      b_d[1] = b_g[1] + b_a * a[aoffset];
      b_d[4] = b_g[4] + b_a * b[aoffset];
      aoffset = 3 * b_i + 2;
      b_d[2] = b_g[2] + b_a * a[aoffset];
      b_d[5] = b_g[5] + b_a * b[aoffset];
      for (c_i = 0; c_i < 6; c_i++) {
        b_g[c_i] = b_d[c_i];
      }
    }
    c_g = b_g[0];
    scale = b_g[1];
    absxk = b_g[2];
    t = b_g[3];
    f_2dot = b_g[4];
    g = b_g[5];
    b_g[0] = c_g - W[7];
    b_g[1] = scale + W[6];
    b_g[2] = absxk - W[3];
    b_g[3] = t - a_tmp[7];
    b_g[4] = f_2dot + a_tmp[6];
    b_g[5] = g - a_tmp[3];
    for (int b_i{0}; b_i < 6; b_i++) {
      b_d[b_i] = -b_g[b_i];
    }
    //  hessian
    std::memset(&H[0], 0, 36U * sizeof(double));
    if (isNewtonMethod != 0.0) {
      double dv[36];
      for (int b_i{0}; b_i < 18; b_i++) {
        for (c_i = 0; c_i < 3; c_i++) {
          aoffset = 3 * c_i + 9 * b_i;
          d_a_tmp[3 * c_i] = M[aoffset] + N[aoffset];
          d_a_tmp[3 * c_i + 1] = M[aoffset + 1] + N[aoffset + 1];
          d_a_tmp[3 * c_i + 2] = M[aoffset + 2] + N[aoffset + 2];
        }
        c_g = (d_a_tmp[0] + d_a_tmp[4]) + d_a_tmp[8];
        b_a = (M[9 * b_i] + M[9 * b_i + 4]) + M[9 * b_i + 8];
        scale = lambda[b_i];
        c_a = 0.0;
        for (aoffset = 0; aoffset < 3; aoffset++) {
          absxk = a[aoffset + 3 * b_i];
          j = 3 * aoffset + 9 * b_i;
          H[6 * aoffset] +=
              scale *
              (a[3 * b_i] * absxk +
               c_g * (M[j] - b_a * static_cast<double>(b_b[3 * aoffset])));
          d_i = 6 * aoffset + 1;
          H[d_i] +=
              scale * (a[3 * b_i + 1] * absxk +
                       c_g * (M[j + 1] -
                              b_a * static_cast<double>(b_b[3 * aoffset + 1])));
          d_i = 6 * aoffset + 2;
          H[d_i] +=
              scale * (a[3 * b_i + 2] * absxk +
                       c_g * (M[j + 2] -
                              b_a * static_cast<double>(b_b[3 * aoffset + 2])));
          c_a += N[(aoffset + 3 * aoffset) + 9 * b_i];
        }
        d = a[3 * b_i];
        j = 3 * b_i + 1;
        d_i = 3 * b_i + 2;
        for (c_i = 0; c_i < 3; c_i++) {
          aoffset = 6 * (c_i + 3);
          absxk = b[c_i + 3 * b_i];
          coffset = 3 * c_i + 9 * b_i;
          H[aoffset + 3] +=
              scale *
              (b[3 * b_i] * absxk +
               c_g * (N[coffset] - c_a * static_cast<double>(b_b[3 * c_i])));
          H[aoffset] += scale * d * absxk;
          H[aoffset + 4] +=
              scale * (b[j] * absxk +
                       c_g * (N[coffset + 1] -
                              c_a * static_cast<double>(b_b[3 * c_i + 1])));
          H[aoffset + 1] += scale * a[j] * absxk;
          H[aoffset + 5] +=
              scale * (b[d_i] * absxk +
                       c_g * (N[coffset + 2] -
                              c_a * static_cast<double>(b_b[3 * c_i + 2])));
          H[aoffset + 2] += scale * a[d_i] * absxk;
        }
      }
      b_a = (M0[0] + M0[4]) + M0[8];
      c_a = 0.0;
      for (aoffset = 0; aoffset < 3; aoffset++) {
        d = (H[6 * aoffset] + M0[3 * aoffset]) -
            b_a * static_cast<double>(b_b[3 * aoffset]);
        M0[3 * aoffset] = d;
        H[6 * aoffset] = d;
        c_i = 3 * aoffset + 1;
        i1 = 6 * aoffset + 1;
        d = (H[i1] + M0[c_i]) - b_a * static_cast<double>(b_b[c_i]);
        M0[c_i] = d;
        H[i1] = d;
        c_i = 3 * aoffset + 2;
        i1 = 6 * aoffset + 2;
        d = (H[i1] + M0[c_i]) - b_a * static_cast<double>(b_b[c_i]);
        M0[c_i] = d;
        H[i1] = d;
        c_a += N0[aoffset + 3 * aoffset];
      }
      for (c_i = 0; c_i < 3; c_i++) {
        i1 = 6 * (c_i + 3);
        d = (H[i1 + 3] + N0[3 * c_i]) - c_a * static_cast<double>(b_b[3 * c_i]);
        N0[3 * c_i] = d;
        H[i1 + 3] = d;
        i2 = 3 * c_i + 1;
        d = (H[i1 + 4] + N0[i2]) - c_a * static_cast<double>(b_b[i2]);
        N0[i2] = d;
        H[i1 + 4] = d;
        i2 = 3 * c_i + 2;
        d = (H[i1 + 5] + N0[i2]) - c_a * static_cast<double>(b_b[i2]);
        N0[i2] = d;
        H[i1 + 5] = d;
      }
      for (c_i = 0; c_i < 3; c_i++) {
        d = H[c_i + 24];
        g = H[c_i + 30];
        H[6 * c_i + 3] = H[c_i + 18];
        H[6 * c_i + 4] = d;
        H[6 * c_i + 5] = g;
      }
      coder::pinv(H, dv);
      for (c_i = 0; c_i < 36; c_i++) {
        dv[c_i] = -dv[c_i];
      }
      for (c_i = 0; c_i < 6; c_i++) {
        d = 0.0;
        for (i1 = 0; i1 < 6; i1++) {
          d += dv[c_i + 6 * i1] * b_g[i1];
        }
        b_d[c_i] = d;
      }
    }
    WX[0] = 0.0;
    WX[3] = -b_d[2];
    WX[6] = b_d[1];
    WX[1] = b_d[2];
    WX[4] = 0.0;
    WX[7] = -b_d[0];
    WX[2] = -b_d[1];
    WX[5] = b_d[0];
    WX[8] = 0.0;
    WY[0] = 0.0;
    WY[3] = -b_d[5];
    WY[6] = b_d[4];
    WY[1] = b_d[5];
    WY[4] = 0.0;
    WY[7] = -b_d[3];
    WY[2] = -b_d[4];
    WY[5] = b_d[3];
    WY[8] = 0.0;
    if (isExactStepsize != 0.0) {
      // %%%% TODO : exact stepsize %%%%%
      c_a = 0.0;
    } else {
      double varargin_1[18];
      double f_dot;
      f_dot = 0.0;
      for (int b_i{0}; b_i < 18; b_i++) {
        for (c_i = 0; c_i < 3; c_i++) {
          i1 = c_i + 9 * b_i;
          for (i2 = 0; i2 < 3; i2++) {
            d_i = 3 * i2 + 1;
            j = 3 * i2 + 2;
            aoffset = c_i + 3 * i2;
            M0[aoffset] =
                (Q[i1] * Y0[3 * i2] + Q[i1 + 3] * Y0[d_i]) + Q[i1 + 6] * Y0[j];
            a_tmp[aoffset] =
                (P[i1] * X0[3 * i2] + P[i1 + 3] * X0[d_i]) + P[i1 + 6] * X0[j];
          }
        }
        for (c_i = 0; c_i < 9; c_i++) {
          d_a_tmp[c_i] = a_tmp[c_i] + M0[c_i];
        }
        c_a = (d_a_tmp[0] + d_a_tmp[4]) + d_a_tmp[8];
        for (c_i = 0; c_i < 3; c_i++) {
          d = M0[c_i];
          g = M0[c_i + 3];
          scale = M0[c_i + 6];
          absxk = a_tmp[c_i];
          t = a_tmp[c_i + 3];
          d1 = a_tmp[c_i + 6];
          for (i1 = 0; i1 < 3; i1++) {
            i2 = 3 * i1 + 1;
            d_i = 3 * i1 + 2;
            aoffset = c_i + 3 * i1;
            b_M0[aoffset] = (d * WY[3 * i1] + g * WY[i2]) + scale * WY[d_i];
            d_a_tmp[aoffset] = (absxk * WX[3 * i1] + t * WX[i2]) + d1 * WX[d_i];
          }
        }
        for (c_i = 0; c_i < 9; c_i++) {
          d_a_tmp[c_i] += b_M0[c_i];
        }
        f_dot += lambda[b_i] * c_a * ((d_a_tmp[0] + d_a_tmp[4]) + d_a_tmp[8]);
        //              divide = divide + 3 * abs(lambda(i)) * (
        //              (norm(P(:,:,i)*X*WX,'fro') +
        //              norm(Q(:,:,i)*Y*WY,'fro'))^2 + (norm(P(:,:,i),'fro') +
        //              norm(Q(:,:,i),'fro')) * (norm(P(:,:,i)*X*WX^2,'fro') +
        //              norm(Q(:,:,i)*Y*WY^2,'fro')) );
      }
      for (c_i = 0; c_i < 3; c_i++) {
        d = b0_tmp_tmp[c_i];
        g = b0_tmp_tmp[c_i + 3];
        scale = b0_tmp_tmp[c_i + 6];
        absxk = a0_tmp_tmp[c_i];
        t = a0_tmp_tmp[c_i + 3];
        d1 = a0_tmp_tmp[c_i + 6];
        for (i1 = 0; i1 < 3; i1++) {
          i2 = 3 * i1 + 1;
          d_i = 3 * i1 + 2;
          aoffset = c_i + 3 * i1;
          b_M0[aoffset] = (d * WY[3 * i1] + g * WY[i2]) + scale * WY[d_i];
          d_a_tmp[aoffset] = (absxk * WX[3 * i1] + t * WX[i2]) + d1 * WX[d_i];
        }
      }
      for (c_i = 0; c_i < 9; c_i++) {
        d_a_tmp[c_i] += b_M0[c_i];
      }
      f_dot += (d_a_tmp[0] + d_a_tmp[4]) + d_a_tmp[8];
      b_a = coder::b_norm(WX);
      c_a = coder::b_norm(WY);
      for (aoffset = 0; aoffset < 18; aoffset++) {
        varargin_1[aoffset] = std::abs(lambda[aoffset]);
      }
      for (c_i = 0; c_i < 3; c_i++) {
        for (i1 = 0; i1 < 3; i1++) {
          N0[c_i + 3 * i1] =
              (WX[c_i] * WX[3 * i1] + WX[c_i + 3] * WX[3 * i1 + 1]) +
              WX[c_i + 6] * WX[3 * i1 + 2];
        }
      }
      c_g = coder::b_norm(N0);
      for (c_i = 0; c_i < 3; c_i++) {
        for (i1 = 0; i1 < 3; i1++) {
          W[c_i + 3 * i1] =
              (WY[c_i] * WY[3 * i1] + WY[c_i + 3] * WY[3 * i1 + 1]) +
              WY[c_i + 6] * WY[3 * i1 + 2];
        }
      }
      f_2dot = coder::b_norm(W);
      for (c_i = 0; c_i < 3; c_i++) {
        d = b0_tmp_tmp[c_i];
        g = b0_tmp_tmp[c_i + 3];
        scale = b0_tmp_tmp[c_i + 6];
        absxk = a0_tmp_tmp[c_i];
        t = a0_tmp_tmp[c_i + 3];
        d1 = a0_tmp_tmp[c_i + 6];
        for (i1 = 0; i1 < 3; i1++) {
          i2 = 3 * i1 + 1;
          d_i = 3 * i1 + 2;
          aoffset = c_i + 3 * i1;
          a_tmp[aoffset] = (d * W[3 * i1] + g * W[i2]) + scale * W[d_i];
          M0[aoffset] = (absxk * N0[3 * i1] + t * N0[i2]) + d1 * N0[d_i];
        }
      }
      c_a = -f_dot /
            ((coder::internal::maximum(lambda) * (b_a * b_a + c_a * c_a) +
              coder::internal::maximum(varargin_1) * 2.4494897427831779 *
                  std::sqrt(c_g * c_g + f_2dot * f_2dot)) +
             1.7320508075688772 * (coder::b_norm(M0) + coder::b_norm(a_tmp)));
      // %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      c_g = 0.0;
      scale = 3.3121686421112381E-170;
      for (aoffset = 0; aoffset < 6; aoffset++) {
        absxk = std::abs(b_d[aoffset]);
        if (absxk > scale) {
          t = scale / absxk;
          c_g = c_g * t * t + 1.0;
          scale = absxk;
        } else {
          t = absxk / scale;
          c_g += t * t;
        }
      }
      c_g = scale * std::sqrt(c_g);
      if (std::abs(c_a * c_g) < 0.01) {
        for (c_i = 0; c_i < 9; c_i++) {
          M0[c_i] += a_tmp[c_i];
        }
        f_2dot = (M0[0] + M0[4]) + M0[8];
        for (int b_i{0}; b_i < 18; b_i++) {
          for (c_i = 0; c_i < 3; c_i++) {
            i1 = c_i + 9 * b_i;
            for (i2 = 0; i2 < 3; i2++) {
              d_i = 3 * i2 + 1;
              j = 3 * i2 + 2;
              aoffset = c_i + 3 * i2;
              c_g = (Q[i1] * Y0[3 * i2] + Q[i1 + 3] * Y0[d_i]) +
                    Q[i1 + 6] * Y0[j];
              a0_tmp_tmp[aoffset] = c_g;
              scale = (P[i1] * X0[3 * i2] + P[i1 + 3] * X0[d_i]) +
                      P[i1 + 6] * X0[j];
              b_M0[aoffset] = scale;
              M0[aoffset] = c_g;
              a_tmp[aoffset] = scale;
            }
            d = b_M0[c_i];
            g = b_M0[c_i + 3];
            scale = b_M0[c_i + 6];
            for (i1 = 0; i1 < 3; i1++) {
              d_a_tmp[c_i + 3 * i1] = (d * WX[3 * i1] + g * WX[3 * i1 + 1]) +
                                      scale * WX[3 * i1 + 2];
            }
            d = a0_tmp_tmp[c_i];
            g = a0_tmp_tmp[c_i + 3];
            scale = a0_tmp_tmp[c_i + 6];
            for (i1 = 0; i1 < 3; i1++) {
              b_M0[c_i + 3 * i1] = (d * WY[3 * i1] + g * WY[3 * i1 + 1]) +
                                   scale * WY[3 * i1 + 2];
            }
          }
          for (c_i = 0; c_i < 9; c_i++) {
            d_a_tmp[c_i] += b_M0[c_i];
          }
          b_a = (d_a_tmp[0] + d_a_tmp[4]) + d_a_tmp[8];
          for (c_i = 0; c_i < 9; c_i++) {
            d_a_tmp[c_i] = a_tmp[c_i] + M0[c_i];
          }
          c_a = (d_a_tmp[0] + d_a_tmp[4]) + d_a_tmp[8];
          for (c_i = 0; c_i < 3; c_i++) {
            d = M0[c_i];
            g = M0[c_i + 3];
            scale = M0[c_i + 6];
            absxk = a_tmp[c_i];
            t = a_tmp[c_i + 3];
            d1 = a_tmp[c_i + 6];
            for (i1 = 0; i1 < 3; i1++) {
              i2 = 3 * i1 + 1;
              d_i = 3 * i1 + 2;
              aoffset = c_i + 3 * i1;
              b_M0[aoffset] = (d * W[3 * i1] + g * W[i2]) + scale * W[d_i];
              d_a_tmp[aoffset] =
                  (absxk * N0[3 * i1] + t * N0[i2]) + d1 * N0[d_i];
            }
          }
          for (c_i = 0; c_i < 9; c_i++) {
            d_a_tmp[c_i] += b_M0[c_i];
          }
          f_2dot +=
              lambda[b_i] *
              (b_a * b_a + c_a * ((d_a_tmp[0] + d_a_tmp[4]) + d_a_tmp[8]));
        }
        // %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        c_a = -f_dot / std::abs(f_2dot) * 0.5;
        // %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      }
      // %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    }
    //          %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    //          if abs(t*norm(d)) < step_eps
    //              slowConvergence = 1;
    //              isNewtonMethod = 1;
    //          end
    //          %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    //
    //          %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    //          if slowConvergence && (abs(norm(d)) > 1)
    //              slowConvergence = 0;
    //              isNewtonMethod = 0;
    //              continue;
    //          end
    //          %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    //  update
    c_d[0] = b_d[0] * c_a;
    c_d[1] = b_d[1] * c_a;
    c_d[2] = b_d[2] * c_a;
    LargeSO3(c_d, a_tmp);
    for (c_i = 0; c_i < 3; c_i++) {
      d = X0[c_i];
      g = X0[c_i + 3];
      scale = X0[c_i + 6];
      for (i1 = 0; i1 < 3; i1++) {
        b_M0[c_i + 3 * i1] = (d * a_tmp[3 * i1] + g * a_tmp[3 * i1 + 1]) +
                             scale * a_tmp[3 * i1 + 2];
      }
    }
    std::copy(&b_M0[0], &b_M0[9], &X0[0]);
    c_d[0] = b_d[3] * c_a;
    c_d[1] = b_d[4] * c_a;
    c_d[2] = b_d[5] * c_a;
    LargeSO3(c_d, a_tmp);
    for (c_i = 0; c_i < 3; c_i++) {
      d = Y0[c_i];
      g = Y0[c_i + 3];
      scale = Y0[c_i + 6];
      for (i1 = 0; i1 < 3; i1++) {
        b_M0[c_i + 3 * i1] = (d * a_tmp[3 * i1] + g * a_tmp[3 * i1 + 1]) +
                             scale * a_tmp[3 * i1 + 2];
      }
    }
    std::copy(&b_M0[0], &b_M0[9], &Y0[0]);
    //  compute J
    //  X,Y : SO(3)
    J = 0.0;
    for (int b_i{0}; b_i < 18; b_i++) {
      for (c_i = 0; c_i < 3; c_i++) {
        i1 = c_i + 9 * b_i;
        for (i2 = 0; i2 < 3; i2++) {
          d_i = 3 * i2 + 1;
          j = 3 * i2 + 2;
          aoffset = c_i + 3 * i2;
          M0[aoffset] =
              (Q[i1] * Y0[3 * i2] + Q[i1 + 3] * Y0[d_i]) + Q[i1 + 6] * Y0[j];
          a_tmp[aoffset] =
              (P[i1] * X0[3 * i2] + P[i1 + 3] * X0[d_i]) + P[i1 + 6] * X0[j];
        }
      }
      b_a = ((a_tmp[0] + a_tmp[4]) + a_tmp[8]) + ((M0[0] + M0[4]) + M0[8]);
      J += 0.5 * lambda[b_i] * (b_a * b_a);
    }
    for (c_i = 0; c_i < 3; c_i++) {
      d = Q0[c_i];
      g = Q0[c_i + 3];
      scale = Q0[c_i + 6];
      absxk = P0[c_i];
      t = P0[c_i + 3];
      d1 = P0[c_i + 6];
      for (i1 = 0; i1 < 3; i1++) {
        i2 = 3 * i1 + 1;
        d_i = 3 * i1 + 2;
        aoffset = c_i + 3 * i1;
        M0[aoffset] = (d * Y0[3 * i1] + g * Y0[i2]) + scale * Y0[d_i];
        a_tmp[aoffset] = (absxk * X0[3 * i1] + t * X0[i2]) + d1 * X0[d_i];
      }
    }
    J = ((J + ((a_tmp[0] + a_tmp[4]) + a_tmp[8])) + ((M0[0] + M0[4]) + M0[8])) +
        c;
    //          if t*norm(d)/J < ftol
    c_g = 0.0;
    scale = 3.3121686421112381E-170;
    for (aoffset = 0; aoffset < 6; aoffset++) {
      absxk = std::abs(b_d[aoffset]);
      if (absxk > scale) {
        t = scale / absxk;
        c_g = c_g * t * t + 1.0;
        scale = absxk;
      } else {
        t = absxk / scale;
        c_g += t * t;
      }
    }
    c_g = scale * std::sqrt(c_g);
    if (c_a * c_g < 1.0E-6) {
      exitg1 = true;
    } else {
      i++;
    }
  }
  return J;
}

//
// File trailer for solvePQProblem.cpp
//
// [EOF]
//
