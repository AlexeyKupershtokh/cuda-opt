#pragma once

#include <mp/phase_output.h>
#include <mp/phase_kernels.cuh>
#include <cub/block/block_reduce.cuh>
#include <cfloat>

namespace phase {

constexpr int statsBlock = 256;

__host__ __device__ inline PhaseStats empty_stats() { return {0, DBL_MAX, -DBL_MAX, 0}; }

struct CombineStats {
    __host__ __device__ PhaseStats operator()(PhaseStats a, PhaseStats b) const {
        return {a.mass+b.mass, fmin(a.rho_min,b.rho_min), fmax(a.rho_max,b.rho_max),
                fmax(a.speed_max,b.speed_max)};
    }
};

// First reduce physical cells to one partial per block, then reduce exactly
// one block of partials. Keep squared speed until the host merges all slabs.
template<bool Walls, bool Final>
__global__ void reduce_stats(Grid g, Fields f, PhaseStats* partials) {
    using Block = cub::BlockReduce<PhaseStats,statsBlock>;
    __shared__ typename Block::TempStorage scratch;
    PhaseStats a = empty_stats();
    if (Final) {
        a = partials[threadIdx.x];
    } else {
        const int plane = g.nx*g.ny;
        for (size_t i = plane + blockIdx.x*blockDim.x + threadIdx.x; i < (g.nz-1)*plane;
             i += blockDim.x*gridDim.x) {
            const int x = i%g.nx, y = (i/g.nx)%g.ny;
            if (x == 0 || x == g.nx-1 || (!Walls && (y == 0 || y == g.ny-1))) continue;
            const double r = f.rho[i], u = f.ux[i], v = f.uy[i], w = f.uz[i];
            a = CombineStats{}(a,{r,r,r,u*u+v*v+w*w});
        }
    }
    const PhaseStats result = Block(scratch).Reduce(a,CombineStats{});
    if (threadIdx.x == 0) partials[blockIdx.x] = result;
}

} // namespace phase
