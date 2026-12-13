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

Run `python tests/check_output.py --case periodic --library build/d3q19_phase_tr/cuda_core.dll --output timings.json` for the output checks. Use `--case walls` and the force library for walls, and add `--fp32` on lossy. Timings include output and use 24 runs of eight batches after warm-up. The NumPy baseline downloads all four arrays and computes the same diagnostics on the CPU.

Compare a candidate library with the corrected archive FP64 library using Python and NumPy.

```sh
git worktree add ../cuda-opt-reference 059e107
cmake -S ../cuda-opt-reference -B reference -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_CUDA_ARCHITECTURES=86
cmake --build reference
python tests/check_phase.py --case periodic --reference reference/d3q19_phase_tr/cuda_core.dll --candidate build/d3q19_phase_tr/cuda_core.dll
python tests/check_phase.py --case walls --reference reference/d3q19_phase_tr_force/cuda_core.dll --candidate build/d3q19_phase_tr_force/cuda_core.dll
```

Use `--fast-fp64` to report rounding differences on fast-fp64 and `--same-fp32` to require equality against a separate FP32 library. The default compares two FP64 builds bitwise.

The check covers all four macroscopic fields at 200, 1000 and 5000 iterations. A zero-error FP64 result must be bitwise equal. Device time is the median of 31 ten-step batches at iterations 1001–1310. Pass `--fp32` for a single-precision candidate and `--output result.json` to save samples and errors.

On RTX 3070 with CUDA 12.6, the earlier FP64 checkpoint run at `3329250` measured 1.047 ms/step for periodic and 0.375 ms/step for walls. The paired corrected archive reference measured 2.732 and 2.009 ms/step. All four fields matched bitwise at 200, 1000 and 5000 steps.

The current lossless build matched `3329250` bitwise at all three checkpoints. Median full-call times on RTX 3070 dropped from 1.148 to 1.064 ms/step (periodic) and 0.490 to 0.446 (walls). Kernel times were unchanged within 1%.

Additional FP64 checks matched bitwise after 100 steps on a 64×32×7 wall lattice, a 35×19×5 wall lattice, and two logical Z slabs sharing one GPU. The last check exercises decomposition and halo ordering on the available RTX 3070.

On `lossy`, `LBE_T` and the lattice constants use FP32. This also changes the public fields and scalar parameters to `float`. Rebuild callers against `cuda_core.h`. Use a separate FP64 reference build and pass `--fp32` to the checker.

The paired RTX 3070 run measured these device times and relative L2 density errors against the parent `lossless` FP64 implementation, which is bitwise equal to the corrected archive.

| Example | FP64 ms/step | FP32 ms/step | Speedup | Error at 200 steps | Error at 1000 steps | Error at 5000 steps |
|---|---:|---:|---:|---:|---:|---:|
| Periodic | 1.044 | 0.272 | 3.84× | 0.000595% | 0.0472% | 0.4746% |
| Walls | 0.377 | 0.094 | 4.02× | 0.000701% | 0.0494% | 0.2252% |
