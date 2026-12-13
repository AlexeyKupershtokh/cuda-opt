"""Check field masks, statistics and overlapping output against synchronous calls."""
import argparse
import ctypes as ct
import json
from pathlib import Path
import time
import numpy as np
from check_phase import Library, example


class Stats(ct.Structure):
    _fields_ = [(name,ct.c_double) for name in ("mass","lo","hi","speed")]


Visitor = ct.CFUNCTYPE(None,ct.c_int)


def cpu_stats(fields, region):
    r,x,y,z = (a[region].astype(np.float64,copy=False) for a in fields)
    return r.sum(), r.min(), r.max(), np.sqrt((x*x+y*y+z*z).max())


def check(lib, region):
    dll = lib.dll
    frames = []
    for _ in range(5):
        lib.batch()
        frames.append([a.copy() for a in lib.fields])

    def matches(frame):
        return all(np.array_equal(a.view("u1"),b.view("u1")) for a,b in zip(lib.fields,frame))

    dll.init()
    dll.cuda_calc_fields(0)
    assert matches(frames[-1])
    dll.cuda_download(15)
    assert matches(frames[0])
    dll.cuda_calc_fields(5)
    assert matches([frames[1 if i%2 == 0 else 0][i] for i in range(4)])
    dll.cuda_download(10)
    assert matches(frames[1])
    dll.init()
    seen = []
    for start,count in ((0,3),(3,2)):
        def visit(i):
            seen.append((start+i,matches(frames[start+i-1])))
        dll.cuda_run_batches(count,15,Visitor(visit))
        dll.cuda_download(15)
        assert matches(frames[start+count-1])
    assert seen == [(i+1,True) for i in range(5)]
    stats = dll.cuda_stats()
    np.testing.assert_allclose([stats.mass,stats.lo,stats.hi,stats.speed],
                               cpu_stats(lib.fields,region),rtol=5e-14)


def measure(lib, region):
    dll = lib.dll
    empty = Visitor()
    results = {}
    for mode in ("full","overlap","rho","none","gpu_stats","numpy_stats"):
        dll.init()
        def run():
            if mode == "overlap":
                dll.cuda_run_batches(8,15,empty)
                return
            for _ in range(8):
                if mode in ("full","numpy_stats"):
                    dll.cuda_calc()
                    if mode == "numpy_stats":
                        cpu_stats(lib.fields,region)
                else:
                    dll.cuda_calc_fields(int(mode == "rho"))
                    if mode == "gpu_stats":
                        dll.cuda_stats()
        for _ in range(3):
            run()
        samples = []
        for _ in range(24):
            start = time.perf_counter()
            run()
            samples.append((time.perf_counter()-start)*1000/80)
        results[mode] = samples
        print(mode, round(float(np.median(samples)),6), "ms/step",flush=True)
    return results


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--case", choices=("periodic","walls"), required=True)
    ap.add_argument("--library", type=Path, required=True)
    ap.add_argument("--fp32", action="store_true")
    ap.add_argument("--output", type=Path, help="also measure and save full-call times")
    args = ap.parse_args()
    path = args.library.resolve()
    with example(args.case) as (dims,region):
        lib = Library(path,dims,args.fp32)
        lib.dll.cuda_stats.restype = Stats
        lib.dll.cuda_run_batches.argtypes = [ct.c_int,ct.c_uint,Visitor]
        for func in (lib.dll.cuda_calc_fields,lib.dll.cuda_download,lib.dll.cuda_run_batches):
            func.restype = None
        check(lib,region)
        print("Output checks passed",flush=True)
        if args.output:
            samples = measure(lib,region)
    if args.output:
        args.output.write_text(json.dumps(samples,indent=2,allow_nan=False)+"\n")
