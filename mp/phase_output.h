#pragma once

#include <mp/mp.h>

enum PhaseField : unsigned {
    PHASE_RHO = 1, PHASE_UX = 2, PHASE_UY = 4, PHASE_UZ = 8, PHASE_ALL = 15
};

// Download selected fields from the latest completed batch without advancing.
extern "C" MP_EXPORT void cuda_download(unsigned mask);
// Advance ten steps. Unselected host arrays retain their previous contents.
extern "C" MP_EXPORT void cuda_calc_fields(unsigned mask);

// Physical cells, including wall rows. Accumulate in double on every branch.
struct PhaseStats {
    double mass, rho_min, rho_max, speed_max;
};
extern "C" MP_EXPORT PhaseStats cuda_stats();

// One callback per ten steps, numbered from one. Read selected host fields
// in the callback. Do not reenter the solver or change parameters there.
using PhaseVisitor = void (*)(int batch);
extern "C" MP_EXPORT void cuda_run_batches(int count, unsigned mask, PhaseVisitor visit);
