

#ifndef XZGGEV_H
#define XZGGEV_H

// Include Files
#include "rtwtypes.h"
#include <cstddef>
#include <cstdlib>

// Function Declarations
namespace coder {
namespace internal {
namespace reflapack {
void xzggev(creal_T A[324], int *info, creal_T alpha1[18], creal_T beta1[18],
            creal_T V[324]);

}
} // namespace internal
} // namespace coder

#endif
//
// File trailer for xzggev.h
//
// [EOF]
//
