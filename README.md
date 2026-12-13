# cuda-opt

CUDA optimization experiments for the two D3Q19 phase-transition examples in CUP 0.208.

The `main` branch contains all 217 original distribution files, including the shipped build artifacts. Its tree matches the archive byte-for-byte. Upstream authors are A. L. Kupershtokh, D. A. Medvedev, D. I. Karpov and E. R. Pruuel of the Lavrentyev Institute of Hydrodynamics, SB RAS. [Project and upstream usage terms](https://ancient.hydro.nsc.ru/labsimflow/index.html)

Archive SHA256 is `d6559e95cb458a17f6b4c52d64919920f5ee61cb4732f7a47dcdbfafc3da3008`. [Original archive](https://ancient.hydro.nsc.ru/labsimflow/download/cup-0.208.zip)

Use `lossless` for bitwise FP64 checks, `fast-fp64` for FP64 with different rounding, and `lossy` for FP32. The three branches share the output API. The FP32 branch requires rebuilding callers with its headers.

Build from an x64 Visual Studio developer terminal on Windows, or a C++/CUDA toolchain on Linux.

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_CUDA_ARCHITECTURES=86
cmake --build build
```

The periodic example uses a 256×256×8 padded lattice, tau 0.6 and effective temperature 0.85. The wall example reads `ini` from the process working directory. Its stock padded lattice is 512×256×3, with tau 0.55 and gy 5e-6.

`init()` resets the state. `cuda_calc()` advances ten iterations and downloads `rho`, `ux`, `uy`, `uz` once per call. Its CUDA-event timer excludes this download.

### Output options

Use the declarations in each example's `cuda_core.h`. The usual `cuda_calc()` still fills all four host arrays. Registration of selected host arrays is lazy and released on reset. Keep the exported arrays owned by the library.

- `cuda_calc_fields(PHASE_RHO | PHASE_UX)` advances ten steps and updates just the selected host fields. Use mask zero to keep all fields on the device. Later, `cuda_download(PHASE_ALL)` fetches the latest snapshot without advancing.
- `cuda_stats()` returns the density sum, density minimum and maximum, and maximum speed for the current snapshot. It uses FP64 reductions, excludes periodic ghosts and includes both wall rows. Reduction order can change the last bits of the sum.
- `cuda_run_batches(8, PHASE_ALL, visit)` delivers eight ten-step snapshots in order. The optional callback `void visit(int batch)` sees the requested host arrays until it returns, starting at batch 1. Keep parameters fixed and do not call the solver inside the callback. A single GPU uses a second set of four device fields to overlap copies with computation. Multiple slabs use serial output. The timer reports the last batch.

### Checks and timing

Run `python tests/check_output.py --case periodic --library build/d3q19_phase_tr/cuda_core.dll --fp32 --output timings.json` for the output checks. Use `--case walls` and the force library for walls. Timings include output and use 24 runs of eight batches after warm-up. The NumPy baseline downloads all four arrays and computes the same diagnostics on the CPU.

Compare a candidate library with the corrected archive FP64 library using Python and NumPy.

```sh
git worktree add ../cuda-opt-reference 059e107
cmake -S ../cuda-opt-reference -B reference -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_CUDA_ARCHITECTURES=86
cmake --build reference
python tests/check_phase.py --case periodic --reference reference/d3q19_phase_tr/cuda_core.dll --candidate build/d3q19_phase_tr/cuda_core.dll --fp32
python tests/check_phase.py --case walls --reference reference/d3q19_phase_tr_force/cuda_core.dll --candidate build/d3q19_phase_tr_force/cuda_core.dll --fp32
```

Use `--fast-fp64` to report rounding differences on fast-fp64 and `--same-fp32` to require equality against a separate FP32 library. The default compares two FP64 builds bitwise.

The check covers all four macroscopic fields at 200, 1000 and 5000 iterations. A zero-error FP64 result must be bitwise equal. Device time is the median of 31 ten-step batches at iterations 1001–1310. Pass `--fp32` for a single-precision candidate and `--output result.json` to save samples and errors.

On RTX 3070 with CUDA 12.6, the earlier FP64 checkpoint run at `3329250` measured 1.047 ms/step for periodic and 0.375 ms/step for walls. The paired corrected archive reference measured 2.732 and 2.009 ms/step. All four fields matched bitwise at 200, 1000 and 5000 steps.

The current lossless build matched `3329250` bitwise at all three checkpoints. Median full-call times on RTX 3070 dropped from 1.148 to 1.064 ms/step (periodic) and 0.490 to 0.446 (walls). Kernel times were unchanged within 1%.

Additional FP64 checks matched bitwise after 100 steps on a 64×32×7 wall lattice, a 35×19×5 wall lattice, and two logical Z slabs sharing one GPU. The last check exercises decomposition and halo ordering on the available RTX 3070.

On `lossy`, `LBE_T` and the lattice constants use FP32. This also changes the public fields and scalar parameters to `float`. Rebuild callers against `cuda_core.h`. Use a separate FP64 reference build and pass `--fp32` to the checker.

### FP32 stepping

A single slab uses shared-memory tiles for six periodic physical planes or one plane with walls. All other depths, split domains and grids taller than 65535 tiles use the two-kernel path. The tile stores all four macroscopic fields on the final step of each batch. The first batch reads the initial ghosts directly. Later ten-step batches use a CUDA graph per output buffer, recaptured when parameters change.

### RTX 3070 results

Release builds with CUDA 12.6, sm_86, one GPU. Median ms/step over 80 interleaved ten-step batches at steps 1001–1800. Full time includes all four host fields and ghost reconstruction. GPU time excludes downloads. Setup and first graph capture are outside the sample window.

| Revision | Periodic GPU | Periodic full | Walls GPU | Walls full |
|---|---:|---:|---:|---:|
| Corrected archive `059e107` | 2.562 | 2.768 | 1.822 | 1.984 |
| lossless `f2a1054` | 0.984 | 1.088 | 0.374 | 0.467 |
| fast-fp64 `8edcf7e` | 0.826 | 0.927 | 0.289 | 0.381 |
| Previous FP32 `ee83280` | 0.273 | 0.370 | 0.0941 | 0.160 |
| lossy `e0168f0` | 0.155 | 0.210 | 0.0531 | 0.101 |

The four FP32 fields matched `ee83280` bitwise at all three checkpoints, including ghost cells. The table gives relative L2 density errors against `059e107` in fractions. The lossless fields matched the corrected archive bitwise on physical cells.

| Branch | Example | 200 | 1000 | 5000 |
|---|---|---:|---:|---:|
| fast-fp64 | Periodic | 4.33e-15 | 4.69e-13 | 5.12e-11 |
| fast-fp64 | Walls | 3.99e-15 | 5.08e-13 | 4.03e-12 |
| lossy | Periodic | 5.95e-6 | 4.72e-4 | 4.75e-3 |
| lossy | Walls | 7.01e-6 | 4.94e-4 | 2.25e-3 |

### Output benchmarks

Separate full-call measurements from `tests/check_output.py`, in ms/step. Compare overlap and density-only with full output in the same row. The last two columns compare calculating the same four statistics on the GPU with downloading the arrays and calculating them in NumPy using double precision.

| Branch | Example | Full | Overlap | Density only | No copy | GPU stats | NumPy stats |
|---|---|---:|---:|---:|---:|---:|---:|
| lossless | Periodic | 1.058 | 1.014 | 1.002 | 0.985 | 0.991 | 1.441 |
| lossless | Walls | 0.423 | 0.410 | 0.391 | 0.379 | 0.383 | 0.548 |
| fast-fp64 | Periodic | 0.910 | 0.868 | 0.854 | 0.827 | 0.835 | 1.284 |
| fast-fp64 | Walls | 0.337 | 0.322 | 0.304 | 0.294 | 0.298 | 0.465 |
| lossy | Periodic | 0.202 | 0.175 | 0.170 | 0.156 | 0.166 | 0.731 |
| lossy | Walls | 0.0772 | 0.0702 | 0.0633 | 0.0542 | 0.0609 | 0.259 |

Overlap includes all eight transfers and the final wait with no callback work. The NumPy comparison depends on CPU and library performance. The output benchmarks do not measure graphics or file I/O. Only logical slab splitting on one card was tested.
