

// Include Files
#include "xzhgeqz.h"
#include "rt_nonfinite.h"
#include "solveAXYB_data.h"
#include "sqrt.h"
#include "xzlartg.h"
#include <cmath>

// Function Definitions
//
// Arguments    : creal_T A[324]
//                int ilo
//                int ihi
//                creal_T Z[324]
//                int *info
//                creal_T alpha1[18]
//                creal_T beta1[18]
// Return Type  : void
//
namespace coder {
namespace internal {
namespace reflapack {
void xzhgeqz(creal_T A[324], int ilo, int ihi, creal_T Z[324], int *info,
             creal_T alpha1[18], creal_T beta1[18])
{
  creal_T ctemp;
  creal_T stemp;
  creal_T y;
  double anorm;
  double ascale;
  double b_atol;
  double colscale;
  double colssq;
  double eshift_im;
  double eshift_re;
  double scale;
  double ssq;
  double t;
  int b_i;
  int col;
  int i;
  int ilast;
  int j;
  int nm1;
  int row;
  boolean_T failed;
  boolean_T guard1{false};
  boolean_T guard2{false};
  *info = 0;
  for (i = 0; i < 18; i++) {
    alpha1[i].re = 0.0;
    alpha1[i].im = 0.0;
    beta1[i].re = 1.0;
    beta1[i].im = 0.0;
  }
  eshift_re = 0.0;
  eshift_im = 0.0;
  ctemp.re = 0.0;
  ctemp.im = 0.0;
  anorm = 0.0;
  if (ilo <= ihi) {
    scale = 3.3121686421112381E-170;
    ssq = 0.0;
    nm1 = ihi - ilo;
    for (j = 0; j <= nm1; j++) {
      colscale = 3.3121686421112381E-170;
      colssq = 0.0;
      col = (ilo + j) - 1;
      i = j + 1;
      if (i > nm1) {
        i = nm1;
      }
      b_i = ilo + i;
      for (row = ilo; row <= b_i; row++) {
        i = (row + 18 * col) - 1;
        anorm = std::abs(A[i].re);
        if (anorm > colscale) {
          t = colscale / anorm;
          colssq = colssq * t * t + 1.0;
          colscale = anorm;
        } else {
          t = anorm / colscale;
          colssq += t * t;
        }
        anorm = std::abs(A[i].im);
        if (anorm > colscale) {
          t = colscale / anorm;
          colssq = colssq * t * t + 1.0;
          colscale = anorm;
        } else {
          t = anorm / colscale;
          colssq += t * t;
        }
      }
      if (scale >= colscale) {
        t = colscale / scale;
        ssq += t * t * colssq;
      } else {
        t = scale / colscale;
        ssq = colssq + t * t * ssq;
        scale = colscale;
      }
    }
    anorm = scale * std::sqrt(ssq);
  }
  t = 2.2204460492503131E-16 * anorm;
  b_atol = 2.2250738585072014E-308;
  if (t > 2.2250738585072014E-308) {
    b_atol = t;
  }
  t = 2.2250738585072014E-308;
  if (anorm > 2.2250738585072014E-308) {
    t = anorm;
  }
  ascale = 1.0 / t;
  failed = true;
  b_i = ihi + 1;
  for (j = b_i; j < 19; j++) {
    alpha1[j - 1] = A[(j + 18 * (j - 1)) - 1];
  }
  guard1 = false;
  guard2 = false;
  if (ihi >= ilo) {
    int ifirst;
    int iiter;
    int ilastm1;
    int istart;
    int jiter;
    boolean_T goto60;
    boolean_T goto70;
    boolean_T goto90;
    ifirst = ilo;
    istart = ilo;
    ilast = ihi - 1;
    ilastm1 = ihi - 2;
    iiter = 0;
    goto60 = false;
    goto70 = false;
    goto90 = false;
    jiter = 0;
    int exitg1;
    do {
      exitg1 = 0;
      if (jiter <= 30 * ((ihi - ilo) + 1) - 1) {
        boolean_T b_guard1{false};
        boolean_T exitg2;
        b_guard1 = false;
        if (ilast + 1 == ilo) {
          goto60 = true;
          b_guard1 = true;
        } else {
          b_i = ilast + 18 * ilastm1;
          nm1 = ilast + 18 * ilast;
          i = ilastm1 + 18 * ilastm1;
          if (std::abs(A[b_i].re) + std::abs(A[b_i].im) <=
              std::fmax(2.2250738585072014E-308,
                        2.2204460492503131E-16 *
                            ((std::abs(A[nm1].re) + std::abs(A[nm1].im)) +
                             (std::abs(A[i].re) + std::abs(A[i].im))))) {
            A[b_i].re = 0.0;
            A[b_i].im = 0.0;
            goto60 = true;
            b_guard1 = true;
          } else {
            boolean_T guard3{false};
            j = ilastm1;
            guard3 = false;
            exitg2 = false;
            while ((!exitg2) && (j + 1 >= ilo)) {
              if (j + 1 == ilo) {
                guard3 = true;
                exitg2 = true;
              } else {
                b_i = j + 18 * (j - 1);
                nm1 = j + 18 * j;
                if (std::abs(A[b_i].re) + std::abs(A[b_i].im) <=
                    std::fmax(2.2250738585072014E-308,
                              2.2204460492503131E-16 *
                                  ((std::abs(A[nm1].re) + std::abs(A[nm1].im)) +
                                   (std::abs(A[b_i - 1].re) +
                                    std::abs(A[b_i - 1].im))))) {
                  A[b_i].re = 0.0;
                  A[b_i].im = 0.0;
                  guard3 = true;
                  exitg2 = true;
                } else {
                  j--;
                  guard3 = false;
                }
              }
            }
            if (guard3) {
              ifirst = j + 1;
              goto70 = true;
            }
            if (goto70) {
              b_guard1 = true;
            } else {
              for (i = 0; i < 18; i++) {
                alpha1[i].re = rtNaN;
                alpha1[i].im = 0.0;
                beta1[i].re = rtNaN;
                beta1[i].im = 0.0;
              }
              for (b_i = 0; b_i < 324; b_i++) {
                Z[b_i].re = rtNaN;
                Z[b_i].im = 0.0;
              }
              *info = 1;
              exitg1 = 1;
            }
          }
        }
        if (b_guard1) {
          if (goto60) {
            goto60 = false;
            alpha1[ilast] = A[ilast + 18 * ilast];
            ilast = ilastm1;
            ilastm1--;
            if (ilast + 1 < ilo) {
              failed = false;
              guard2 = true;
              exitg1 = 1;
            } else {
              iiter = 0;
              eshift_re = 0.0;
              eshift_im = 0.0;
              jiter++;
            }
          } else {
            if (goto70) {
              double ad22_im;
              double ad22_re;
              goto70 = false;
              iiter++;
              if (iiter - iiter / 10 * 10 != 0) {
                i = ilast + 18 * ilast;
                anorm = ascale * A[i].re;
                t = ascale * A[i].im;
                if (t == 0.0) {
                  ad22_re = anorm / 0.23570226039551587;
                  ad22_im = 0.0;
                } else if (anorm == 0.0) {
                  ad22_re = 0.0;
                  ad22_im = t / 0.23570226039551587;
                } else {
                  ad22_re = anorm / 0.23570226039551587;
                  ad22_im = t / 0.23570226039551587;
                }
                i = ilastm1 + 18 * ilast;
                anorm = ascale * A[i].re;
                t = ascale * A[i].im;
                if (t == 0.0) {
                  stemp.re = anorm / 0.23570226039551587;
                  stemp.im = 0.0;
                } else if (anorm == 0.0) {
                  stemp.re = 0.0;
                  stemp.im = t / 0.23570226039551587;
                } else {
                  stemp.re = anorm / 0.23570226039551587;
                  stemp.im = t / 0.23570226039551587;
                }
                b_sqrt(&stemp);
                i = ilast + 18 * ilastm1;
                anorm = ascale * A[i].re;
                t = ascale * A[i].im;
                if (t == 0.0) {
                  y.re = anorm / 0.23570226039551587;
                  y.im = 0.0;
                } else if (anorm == 0.0) {
                  y.re = 0.0;
                  y.im = t / 0.23570226039551587;
                } else {
                  y.re = anorm / 0.23570226039551587;
                  y.im = t / 0.23570226039551587;
                }
                b_sqrt(&y);
                ctemp.re = stemp.re * y.re - stemp.im * y.im;
                ctemp.im = stemp.re * y.im + stemp.im * y.re;
                if ((ctemp.re != 0.0) || (ctemp.im != 0.0)) {
                  double x_im;
                  i = ilastm1 + 18 * ilastm1;
                  anorm = ascale * A[i].re;
                  t = ascale * A[i].im;
                  if (t == 0.0) {
                    anorm /= 0.23570226039551587;
                    t = 0.0;
                  } else if (anorm == 0.0) {
                    anorm = 0.0;
                    t /= 0.23570226039551587;
                  } else {
                    anorm /= 0.23570226039551587;
                    t /= 0.23570226039551587;
                  }
                  colssq = 0.5 * (anorm - ad22_re);
                  x_im = 0.5 * (t - ad22_im);
                  colscale = std::abs(colssq) + std::abs(x_im);
                  ssq = std::fmax(std::abs(ctemp.re) + std::abs(ctemp.im),
                                  colscale);
                  if (x_im == 0.0) {
                    stemp.re = colssq / ssq;
                    stemp.im = 0.0;
                  } else if (colssq == 0.0) {
                    stemp.re = 0.0;
                    stemp.im = x_im / ssq;
                  } else {
                    stemp.re = colssq / ssq;
                    stemp.im = x_im / ssq;
                  }
                  if (ctemp.im == 0.0) {
                    y.re = ctemp.re / ssq;
                    y.im = 0.0;
                  } else if (ctemp.re == 0.0) {
                    y.re = 0.0;
                    y.im = ctemp.im / ssq;
                  } else {
                    y.re = ctemp.re / ssq;
                    y.im = ctemp.im / ssq;
                  }
                  anorm = stemp.re * stemp.re - stemp.im * stemp.im;
                  t = stemp.re * stemp.im;
                  scale = y.re * y.im;
                  stemp.re = anorm + (y.re * y.re - y.im * y.im);
                  stemp.im = (t + t) + (scale + scale);
                  b_sqrt(&stemp);
                  y.re = ssq * stemp.re;
                  y.im = ssq * stemp.im;
                  if (colscale > 0.0) {
                    if (x_im == 0.0) {
                      t = colssq / colscale;
                      anorm = 0.0;
                    } else {
                      if (colssq == 0.0) {
                        t = 0.0;
                      } else {
                        t = colssq / colscale;
                      }
                      anorm = x_im / colscale;
                    }
                    if (t * y.re + anorm * y.im < 0.0) {
                      y.re = -y.re;
                      y.im = -y.im;
                    }
                  }
                  scale = colssq + y.re;
                  ssq = x_im + y.im;
                  if (ssq == 0.0) {
                    if (ctemp.im == 0.0) {
                      colssq = ctemp.re / scale;
                      anorm = 0.0;
                    } else if (ctemp.re == 0.0) {
                      colssq = 0.0;
                      anorm = ctemp.im / scale;
                    } else {
                      colssq = ctemp.re / scale;
                      anorm = ctemp.im / scale;
                    }
                  } else if (scale == 0.0) {
                    if (ctemp.re == 0.0) {
                      colssq = ctemp.im / ssq;
                      anorm = 0.0;
                    } else if (ctemp.im == 0.0) {
                      colssq = 0.0;
                      anorm = -(ctemp.re / ssq);
                    } else {
                      colssq = ctemp.im / ssq;
                      anorm = -(ctemp.re / ssq);
                    }
                  } else {
                    colscale = std::abs(scale);
                    anorm = std::abs(ssq);
                    if (colscale > anorm) {
                      t = ssq / scale;
                      anorm = scale + t * ssq;
                      colssq = (ctemp.re + t * ctemp.im) / anorm;
                      anorm = (ctemp.im - t * ctemp.re) / anorm;
                    } else if (anorm == colscale) {
                      if (scale > 0.0) {
                        t = 0.5;
                      } else {
                        t = -0.5;
                      }
                      if (ssq > 0.0) {
                        anorm = 0.5;
                      } else {
                        anorm = -0.5;
                      }
                      colssq = (ctemp.re * t + ctemp.im * anorm) / colscale;
                      anorm = (ctemp.im * t - ctemp.re * anorm) / colscale;
                    } else {
                      t = scale / ssq;
                      anorm = ssq + t * scale;
                      colssq = (t * ctemp.re + ctemp.im) / anorm;
                      anorm = (t * ctemp.im - ctemp.re) / anorm;
                    }
                  }
                  ad22_re -= ctemp.re * colssq - ctemp.im * anorm;
                  ad22_im -= ctemp.re * anorm + ctemp.im * colssq;
                }
              } else {
                if (iiter - iiter / 20 * 20 == 0) {
                  i = ilast + 18 * ilast;
                  anorm = ascale * A[i].re;
                  t = ascale * A[i].im;
                  if (t == 0.0) {
                    anorm /= 0.23570226039551587;
                    t = 0.0;
                  } else if (anorm == 0.0) {
                    anorm = 0.0;
                    t /= 0.23570226039551587;
                  } else {
                    anorm /= 0.23570226039551587;
                    t /= 0.23570226039551587;
                  }
                  eshift_re += anorm;
                  eshift_im += t;
                } else {
                  i = ilast + 18 * ilastm1;
                  anorm = ascale * A[i].re;
                  t = ascale * A[i].im;
                  if (t == 0.0) {
                    anorm /= 0.23570226039551587;
                    t = 0.0;
                  } else if (anorm == 0.0) {
                    anorm = 0.0;
                    t /= 0.23570226039551587;
                  } else {
                    anorm /= 0.23570226039551587;
                    t /= 0.23570226039551587;
                  }
                  eshift_re += anorm;
                  eshift_im += t;
                }
                ad22_re = eshift_re;
                ad22_im = eshift_im;
              }
              j = ilastm1;
              i = ilastm1 + 1;
              exitg2 = false;
              while ((!exitg2) && (j + 1 > ifirst)) {
                istart = j + 1;
                nm1 = j + 18 * j;
                ctemp.re = ascale * A[nm1].re - ad22_re * 0.23570226039551587;
                ctemp.im = ascale * A[nm1].im - ad22_im * 0.23570226039551587;
                ssq = std::abs(ctemp.re) + std::abs(ctemp.im);
                i += 18 * j;
                colscale = ascale * (std::abs(A[i].re) + std::abs(A[i].im));
                anorm = ssq;
                if (colscale > ssq) {
                  anorm = colscale;
                }
                if ((anorm < 1.0) && (anorm != 0.0)) {
                  ssq /= anorm;
                  colscale /= anorm;
                }
                b_i = j + 18 * (j - 1);
                if ((std::abs(A[b_i].re) + std::abs(A[b_i].im)) * colscale <=
                    ssq * b_atol) {
                  goto90 = true;
                  exitg2 = true;
                } else {
                  i = j;
                  j--;
                }
              }
              if (!goto90) {
                istart = ifirst;
                nm1 = (ifirst + 18 * (ifirst - 1)) - 1;
                ctemp.re = ascale * A[nm1].re - ad22_re * 0.23570226039551587;
                ctemp.im = ascale * A[nm1].im - ad22_im * 0.23570226039551587;
              }
              goto90 = false;
              i = istart + 18 * (istart - 1);
              stemp.re = ascale * A[i].re;
              stemp.im = ascale * A[i].im;
              xzlartg(ctemp, stemp, &scale, &y);
              j = istart;
              nm1 = istart - 2;
              while (j < ilast + 1) {
                if (j > istart) {
                  col = j + 18 * nm1;
                  xzlartg(A[col - 1], A[col], &scale, &y,
                          &A[(j + 18 * nm1) - 1]);
                  A[col].re = 0.0;
                  A[col].im = 0.0;
                }
                for (nm1 = j; nm1 < 19; nm1++) {
                  row = j + 18 * (nm1 - 1);
                  anorm = A[row].im;
                  ssq = A[row].re;
                  colscale = A[row - 1].re;
                  stemp.re = scale * colscale + (y.re * ssq - y.im * anorm);
                  t = A[row - 1].im;
                  stemp.im = scale * t + (y.re * anorm + y.im * ssq);
                  A[row].re = scale * ssq - (y.re * colscale + y.im * t);
                  A[row].im = scale * A[row].im - (y.re * t - y.im * colscale);
                  A[row - 1] = stemp;
                }
                y.re = -y.re;
                y.im = -y.im;
                nm1 = j;
                if (ilast + 1 < j + 2) {
                  nm1 = ilast - 1;
                }
                for (i = 1; i <= nm1 + 2; i++) {
                  row = (i + 18 * (j - 1)) - 1;
                  ssq = A[row].im;
                  anorm = A[row].re;
                  col = (i + 18 * j) - 1;
                  t = A[col].re;
                  stemp.re = scale * t + (y.re * anorm - y.im * ssq);
                  colscale = A[col].im;
                  stemp.im = scale * colscale + (y.re * ssq + y.im * anorm);
                  A[row].re = scale * A[row].re - (y.re * t + y.im * colscale);
                  A[row].im = scale * A[row].im - (y.re * colscale - y.im * t);
                  A[col] = stemp;
                }
                for (i = 0; i < 18; i++) {
                  row = i + 18 * (j - 1);
                  anorm = Z[row].im;
                  ssq = Z[row].re;
                  col = i + 18 * j;
                  colscale = Z[col].re;
                  stemp.re = scale * colscale + (y.re * ssq - y.im * anorm);
                  t = Z[col].im;
                  stemp.im = scale * t + (y.re * anorm + y.im * ssq);
                  Z[row].re = scale * ssq - (y.re * colscale + y.im * t);
                  Z[row].im = scale * Z[row].im - (y.re * t - y.im * colscale);
                  Z[col] = stemp;
                }
                nm1 = j - 1;
                j++;
              }
            }
            jiter++;
          }
        }
      } else {
        guard2 = true;
        exitg1 = 1;
      }
    } while (exitg1 == 0);
  } else {
    guard1 = true;
  }
  if (guard2) {
    if (failed) {
      *info = ilast + 1;
      for (i = 0; i <= ilast; i++) {
        alpha1[i].re = rtNaN;
        alpha1[i].im = 0.0;
        beta1[i].re = rtNaN;
        beta1[i].im = 0.0;
      }
      for (b_i = 0; b_i < 324; b_i++) {
        Z[b_i].re = rtNaN;
        Z[b_i].im = 0.0;
      }
    } else {
      guard1 = true;
    }
  }
  if (guard1) {
    b_i = static_cast<unsigned char>(ilo - 1);
    for (j = 0; j < b_i; j++) {
      alpha1[j] = A[j + 18 * j];
    }
  }
}

} // namespace reflapack
} // namespace internal
} // namespace coder

//
// File trailer for xzhgeqz.cpp
//
// [EOF]
//
