

// Include Files
#include "xdhseqr.h"
#include "rt_nonfinite.h"
#include "xdlanv2.h"
#include "xzlarfg.h"
#include <cmath>

// Function Definitions
//
// Arguments    : double h[324]
//                double z[324]
// Return Type  : int
//
namespace coder {
namespace internal {
namespace reflapack {
int eml_dlahqr(double h[324], double z[324])
{
  double v[3];
  double aa;
  double ab;
  double ba;
  double bb;
  double rt1r;
  double rt2r;
  double s;
  double s_tmp;
  double tst;
  int b_i;
  int i;
  int info;
  int kdefl;
  boolean_T exitg1;
  info = 0;
  v[0] = 0.0;
  v[1] = 0.0;
  v[2] = 0.0;
  for (int j{0}; j < 15; j++) {
    i = j + 18 * j;
    h[i + 2] = 0.0;
    h[i + 3] = 0.0;
  }
  h[287] = 0.0;
  kdefl = 0;
  b_i = 17;
  exitg1 = false;
  while ((!exitg1) && (b_i + 1 >= 1)) {
    int L;
    int hoffset;
    int i1;
    int its;
    int k;
    int nr;
    int temp_tmp;
    boolean_T exitg2;
    boolean_T goto150;
    L = 1;
    goto150 = false;
    its = 0;
    exitg2 = false;
    while ((!exitg2) && (its < 541)) {
      boolean_T exitg3;
      k = b_i;
      exitg3 = false;
      while ((!exitg3) && (k + 1 > L)) {
        i = k + 18 * (k - 1);
        ba = std::abs(h[i]);
        if (ba <= 1.8037515240080755E-291) {
          exitg3 = true;
        } else {
          nr = k + 18 * k;
          bb = std::abs(h[nr]);
          tst = std::abs(h[i - 1]) + bb;
          if (tst == 0.0) {
            if (k - 1 >= 1) {
              tst = std::abs(h[(k + 18 * (k - 2)) - 1]);
            }
            if (k + 2 <= 18) {
              tst += std::abs(h[nr + 1]);
            }
          }
          if (ba <= 2.2204460492503131E-16 * tst) {
            tst = std::abs(h[nr - 1]);
            if (ba > tst) {
              ab = ba;
              ba = tst;
            } else {
              ab = tst;
            }
            tst = std::abs(h[i - 1] - h[nr]);
            if (bb > tst) {
              aa = bb;
              bb = tst;
            } else {
              aa = tst;
            }
            s = aa + ab;
            if (ba * (ab / s) <=
                std::fmax(1.8037515240080755E-291,
                          2.2204460492503131E-16 * (bb * (aa / s)))) {
              exitg3 = true;
            } else {
              k--;
            }
          } else {
            k--;
          }
        }
      }
      L = k + 1;
      if (k + 1 > 1) {
        h[k + 18 * (k - 1)] = 0.0;
      }
      if (k + 1 >= b_i) {
        goto150 = true;
        exitg2 = true;
      } else {
        int m;
        kdefl++;
        if (kdefl - kdefl / 20 * 20 == 0) {
          s = std::abs(h[b_i + 18 * (b_i - 1)]) +
              std::abs(h[(b_i + 18 * (b_i - 2)) - 1]);
          tst = 0.75 * s + h[b_i + 18 * b_i];
          aa = -0.4375 * s;
          ab = s;
          bb = tst;
        } else if (kdefl - kdefl / 10 * 10 == 0) {
          s = std::abs(h[(k + 18 * k) + 1]) +
              std::abs(h[(k + 18 * (k + 1)) + 2]);
          tst = 0.75 * s + h[k + 18 * k];
          aa = -0.4375 * s;
          ab = s;
          bb = tst;
        } else {
          nr = b_i + 18 * (b_i - 1);
          tst = h[nr - 1];
          ab = h[nr];
          aa = h[(b_i + 18 * b_i) - 1];
          bb = h[b_i + 18 * b_i];
        }
        s = ((std::abs(tst) + std::abs(aa)) + std::abs(ab)) + std::abs(bb);
        if (s == 0.0) {
          rt1r = 0.0;
          ba = 0.0;
          rt2r = 0.0;
          bb = 0.0;
        } else {
          tst /= s;
          ab /= s;
          aa /= s;
          bb /= s;
          ba = (tst + bb) / 2.0;
          tst = (tst - ba) * (bb - ba) - aa * ab;
          ab = std::sqrt(std::abs(tst));
          if (tst >= 0.0) {
            rt1r = ba * s;
            rt2r = rt1r;
            ba = ab * s;
            bb = -ba;
          } else {
            rt1r = ba + ab;
            rt2r = ba - ab;
            if (std::abs(rt1r - bb) <= std::abs(rt2r - bb)) {
              rt1r *= s;
              rt2r = rt1r;
            } else {
              rt2r *= s;
              rt1r = rt2r;
            }
            ba = 0.0;
            bb = 0.0;
          }
        }
        m = b_i - 1;
        exitg3 = false;
        while ((!exitg3) && (m >= k + 1)) {
          nr = m + 18 * (m - 1);
          tst = h[nr];
          s_tmp = h[nr - 1];
          ab = s_tmp - rt2r;
          s = (std::abs(ab) + std::abs(bb)) + std::abs(tst);
          aa = tst / s;
          nr = m + 18 * m;
          v[0] = (aa * h[nr - 1] + (s_tmp - rt1r) * (ab / s)) - ba * (bb / s);
          tst = h[nr];
          v[1] = aa * (((s_tmp + tst) - rt1r) - rt2r);
          v[2] = aa * h[nr + 1];
          s = (std::abs(v[0]) + std::abs(v[1])) + std::abs(v[2]);
          v[0] /= s;
          v[1] /= s;
          v[2] /= s;
          if (m == k + 1) {
            exitg3 = true;
          } else {
            i = m + 18 * (m - 2);
            if (std::abs(h[i - 1]) * (std::abs(v[1]) + std::abs(v[2])) <=
                2.2204460492503131E-16 * std::abs(v[0]) *
                    ((std::abs(h[i - 2]) + std::abs(s_tmp)) + std::abs(tst))) {
              exitg3 = true;
            } else {
              m--;
            }
          }
        }
        for (int b_k{m}; b_k <= b_i; b_k++) {
          nr = (b_i - b_k) + 2;
          if (nr >= 3) {
            nr = 3;
          }
          if (b_k > m) {
            hoffset = (b_k + 18 * (b_k - 2)) - 1;
            for (int j{0}; j < nr; j++) {
              v[j] = h[j + hoffset];
            }
          }
          tst = v[0];
          s_tmp = xzlarfg(nr, &tst, v);
          v[0] = tst;
          if (b_k > m) {
            h[(b_k + 18 * (b_k - 2)) - 1] = tst;
            i = b_k + 18 * (b_k - 2);
            h[i] = 0.0;
            if (b_k < b_i) {
              h[i + 1] = 0.0;
            }
          } else if (m > k + 1) {
            h[(b_k + 18 * (b_k - 2)) - 1] *= 1.0 - s_tmp;
          }
          rt2r = v[1];
          tst = s_tmp * v[1];
          if (nr == 3) {
            rt1r = v[2];
            aa = s_tmp * v[2];
            for (int j{b_k}; j < 19; j++) {
              i = b_k + 18 * (j - 1);
              s = h[i - 1];
              ba = h[i];
              bb = h[i + 1];
              ab = (s + rt2r * ba) + rt1r * bb;
              s -= ab * s_tmp;
              h[i - 1] = s;
              ba -= ab * tst;
              h[i] = ba;
              bb -= ab * aa;
              h[i + 1] = bb;
            }
            if (b_k + 3 <= b_i + 1) {
              i = b_k + 2;
            } else {
              i = b_i;
            }
            for (int j{0}; j <= i; j++) {
              i1 = j + 18 * (b_k - 1);
              s = h[i1];
              temp_tmp = j + 18 * b_k;
              ba = h[temp_tmp];
              hoffset = j + 18 * (b_k + 1);
              bb = h[hoffset];
              ab = (s + rt2r * ba) + rt1r * bb;
              s -= ab * s_tmp;
              h[i1] = s;
              ba -= ab * tst;
              h[temp_tmp] = ba;
              bb -= ab * aa;
              h[hoffset] = bb;
            }
            for (int j{0}; j < 18; j++) {
              i = j + 18 * (b_k - 1);
              s = z[i];
              i1 = j + 18 * b_k;
              ba = z[i1];
              temp_tmp = j + 18 * (b_k + 1);
              bb = z[temp_tmp];
              ab = (s + rt2r * ba) + rt1r * bb;
              s -= ab * s_tmp;
              z[i] = s;
              ba -= ab * tst;
              z[i1] = ba;
              bb -= ab * aa;
              z[temp_tmp] = bb;
            }
          } else if (nr == 2) {
            for (int j{b_k}; j < 19; j++) {
              i = b_k + 18 * (j - 1);
              rt1r = h[i - 1];
              s = h[i];
              ab = rt1r + rt2r * s;
              rt1r -= ab * s_tmp;
              h[i - 1] = rt1r;
              s -= ab * tst;
              h[i] = s;
            }
            for (int j{0}; j <= b_i; j++) {
              i = j + 18 * (b_k - 1);
              rt1r = h[i];
              i1 = j + 18 * b_k;
              s = h[i1];
              ab = rt1r + rt2r * s;
              rt1r -= ab * s_tmp;
              h[i] = rt1r;
              s -= ab * tst;
              h[i1] = s;
            }
            for (int j{0}; j < 18; j++) {
              i = j + 18 * (b_k - 1);
              rt1r = z[i];
              i1 = j + 18 * b_k;
              s = z[i1];
              ab = rt1r + rt2r * s;
              rt1r -= ab * s_tmp;
              z[i] = rt1r;
              s -= ab * tst;
              z[i1] = s;
            }
          }
        }
        its++;
      }
    }
    if (!goto150) {
      info = b_i + 1;
      exitg1 = true;
    } else {
      if ((L != b_i + 1) && (L == b_i)) {
        i = b_i + 18 * b_i;
        rt2r = h[i - 1];
        i1 = 18 * (b_i - 1);
        temp_tmp = b_i + i1;
        rt1r = h[temp_tmp];
        s = h[i];
        xdlanv2(&h[(b_i + 18 * (b_i - 1)) - 1], &rt2r, &rt1r, &s, &tst, &ab,
                &aa, &ba, &bb, &s_tmp);
        h[i - 1] = rt2r;
        h[temp_tmp] = rt1r;
        h[i] = s;
        if (b_i + 1 < 18) {
          i = 16 - b_i;
          nr = b_i + (b_i + 1) * 18;
          for (k = 0; k <= i; k++) {
            hoffset = nr + k * 18;
            tst = h[hoffset];
            ab = h[hoffset - 1];
            h[hoffset] = bb * tst - s_tmp * ab;
            h[hoffset - 1] = bb * ab + s_tmp * tst;
          }
        }
        if (b_i - 1 >= 1) {
          nr = b_i * 18;
          i = static_cast<unsigned char>(b_i - 1);
          for (k = 0; k < i; k++) {
            hoffset = nr + k;
            tst = h[hoffset];
            temp_tmp = i1 + k;
            ab = h[temp_tmp];
            h[hoffset] = bb * tst - s_tmp * ab;
            h[temp_tmp] = bb * ab + s_tmp * tst;
          }
        }
        nr = b_i * 18;
        for (k = 0; k < 18; k++) {
          hoffset = nr + k;
          tst = z[hoffset];
          temp_tmp = i1 + k;
          ab = z[temp_tmp];
          z[hoffset] = bb * tst - s_tmp * ab;
          z[temp_tmp] = bb * ab + s_tmp * tst;
        }
      }
      kdefl = 0;
      b_i = L - 2;
    }
  }
  return info;
}

} // namespace reflapack
} // namespace internal
} // namespace coder

//
// File trailer for xdhseqr.cpp
//
// [EOF]
//
