"""Check AVX-512 drainage on Linux x86-64 against a previously compiled library.

    python3 drainage_compare.py /path/to/reference.so /path/to/candidate.so

Uses NumPy, a fixed seed, four soil layers, and the wflow_drainage_v1 ABI.
"""
import ctypes as ct
from statistics import median
import sys
from time import perf_counter

import numpy as np


def load_kernel(path):
    kernel = ct.CDLL(path).wflow_drainage_v1
    kernel.argtypes = [ct.c_int64, ct.c_double] + [ct.c_void_p] * 11
    kernel.restype = ct.c_int
    return kernel


def inputs(rng, n):
    water = rng.uniform(-1e-5, 0.3, (n, 4))
    thickness = rng.uniform(0.01, 1.5, (n, 4))
    layers = rng.integers(0, 5, n, dtype=np.int64)
    rain = rng.uniform(0, 1e-6, n)
    saturated = rng.uniform(0.3, 0.7, n)
    residual = rng.uniform(0.01, 0.2, n)
    exponent = rng.uniform(1.001, 30, (n, 4))
    factor = rng.uniform(0, 3, (n, 4))
    conductivity = 10 ** rng.uniform(-13, -1, n)
    decay = rng.uniform(0, 20, n)
    return [water, np.full(n, -1.0), thickness, layers, rain, saturated, residual,
            exponent, factor, conductivity, decay]


def invoke(kernel, arrays, dt, repetitions=1, success=1):
    water, transfer = arrays[0].copy(), arrays[1].copy()
    args = [a.ctypes.data for a in [water, transfer, *arrays[2:]]]
    start = perf_counter()
    for _ in range(repetitions):
        status = kernel(len(transfer), dt, *args)
        if status != success:
            raise RuntimeError(f"Expected return {success}, got {status}. Check AVX-512 support and inputs.")
    return perf_counter() - start, (water, transfer)


def compare(a, b):
    for x, y in zip(a, b):
        np.testing.assert_array_equal(x.view(np.uint64), y.view(np.uint64))


def check(kernels, rng):
    count = 0
    for n in [*range(18), 31, 32, 33, 511, 512, 513, 1023, 1024, 1025, 50063]:
        for layers in [None, 0, 1, 2, 3, 4]:
            arrays = inputs(rng, n)
            if layers is not None:
                arrays[3].fill(layers)
            active = np.arange(4) < arrays[3][:, None]
            for index in (0, 2, 7, 8):
                arrays[index][~active] = np.nan
            arrays[0][::5][active[::5]] = 0
            arrays[9][::7] = 0
            for dt in [3600.0, 86400.0]:
                compare(*(invoke(k, arrays, dt)[1] for k in kernels))
                count += 1
    for n in [1, 8, 15, 512, 513]:
        for index, value in [(0, np.inf), (2, 0), (3, -1), (3, 5), (4, np.nan),
                             (5, 0), (6, 1), (7, 1), (8, -1), (9, -1), (10, -1)]:
            arrays = inputs(rng, n)
            arrays[3][-1] = 4
            arrays[index].flat[-1] = value
            for k in kernels:
                compare(arrays[:2], invoke(k, arrays, 3600.0, success=0)[1])
            count += 1
    print(f"{count} comparisons passed, including rejected inputs with unchanged outputs")


def benchmark(kernels, rng):
    arrays = inputs(rng, 50063)
    arrays[3][:] = rng.choice([1, 2, 3, 4], len(arrays[3]), p=[0.5, 0.35, 0.11, 0.04])
    samples = [[], []]
    for i in range(16):
        results = []
        for j in [i % 2, 1 - i % 2]:
            elapsed, outputs = invoke(kernels[j], arrays, 86400.0, repetitions=4)
            samples[j].append(elapsed)
            results.append(outputs)
        compare(*results)
    ref, candidate = map(median, samples)
    print(f"4 passes of 50063 columns, median {ref:.6f} vs {candidate:.6f} s, {ref/candidate:.3f}x")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    kernels = [load_kernel(path) for path in sys.argv[1:]]
    rng = np.random.default_rng(42)
    check(kernels, rng)
    benchmark(kernels, rng)
