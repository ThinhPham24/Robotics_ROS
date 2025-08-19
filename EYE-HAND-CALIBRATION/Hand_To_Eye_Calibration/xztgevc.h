

#ifndef XZTGEVC_H
#define XZTGEVC_H

// Include Files
#include "rtwtypes.h"
#include <cstddef>
#include <cstdlib>

// Function Declarations
namespace coder {
namespace internal {
namespace reflapack {
void xztgevc(const creal_T A[324], creal_T V[324]);

}
} // namespace internal
} // namespace coder

#endif
//
// File trailer for xztgevc.h
//
// [EOF]
//
