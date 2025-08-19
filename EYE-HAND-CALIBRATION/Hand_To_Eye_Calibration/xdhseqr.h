

#ifndef XDHSEQR_H
#define XDHSEQR_H

// Include Files
#include "rtwtypes.h"
#include <cstddef>
#include <cstdlib>

// Function Declarations
namespace coder {
namespace internal {
namespace reflapack {
int eml_dlahqr(double h[324], double z[324]);

}
} // namespace internal
} // namespace coder

#endif
//
// File trailer for xdhseqr.h
//
// [EOF]
//
