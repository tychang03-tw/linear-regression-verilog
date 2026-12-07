"""
Step 1: verify the reformulated (accumulator) equations with floating point.
Compares three methods: original OLS (with means), accumulator form, numpy.polyfit.
usage: python step1_float_check.py
"""
import numpy as np


def ols_original(x, y):
    xm, ym = x.mean(), y.mean()
    b1 = np.sum((x - xm) * (y - ym)) / np.sum((x - xm) ** 2)
    b0 = ym - b1 * xm
    mse = np.mean((y - b0 - b1 * x) ** 2)
    return b1, b0, mse


def ols_accumulate(x, y):
    # one pass over the data, only 6 running sums (what the hardware keeps)
    n = sx = sy = sxx = sxy = syy = 0
    for xi, yi in zip(x, y):
        n += 1
        sx += xi
        sy += yi
        sxx += xi * xi
        sxy += xi * yi
        syy += yi * yi
    cxy = n * sxy - sx * sy
    d = n * sxx - sx * sx
    cyy = n * syy - sy * sy
    b1 = cxy / d if d != 0 else 0.0
    b0 = (sy - b1 * sx) / n
    mse = (cyy - b1 * cxy) / n ** 2
    return b1, b0, mse


def check(name, x, y):
    x = np.asarray(x, dtype=np.int64)
    y = np.asarray(y, dtype=np.int64)
    a = ols_accumulate(x.tolist(), y.tolist())     # Python ints: exact sums
    print(f"--- {name} (N = {len(x)})")
    if len(set(x.tolist())) > 1:
        o = ols_original(x.astype(float), y.astype(float))
        p = np.polyfit(x, y, 1)
        print(f"  b1 : original {o[0]:.6f}  accumulate {a[0]:.6f}  polyfit {p[0]:.6f}")
        print(f"  b0 : original {o[1]:.6f}  accumulate {a[1]:.6f}  polyfit {p[1]:.6f}")
        print(f"  MSE: original {o[2]:.4f}  accumulate {a[2]:.4f}")
    else:
        print("  D = 0 (all x equal): b1 undefined, hardware sets b1 = 0")
        print(f"  b1 {a[0]}, b0 {a[1]:.4f} (= mean y), MSE {a[2]:.4f} (= var y)")


if __name__ == "__main__":
    rng = np.random.default_rng(0)

    x = rng.integers(-32768, 32768, 100)
    y = np.clip(np.round(3 * x / 10 + 500 + 1000 * rng.standard_normal(100)), -32768, 32767)
    check("noisy line", x, y)

    x = np.arange(-25, 25)
    check("perfect line y = 3x + 5", x, 3 * x + 5)

    check("max slope", [0, 1], [-32768, 32767])

    check("all x equal", [7] * 10, rng.integers(-32768, 32768, 10))

    x = rng.integers(-32768, 32768, 256)
    check("random, N = 256", x, rng.integers(-32768, 32768, 256))