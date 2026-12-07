"""
Bit-accurate golden model of lin_reg.v + test-vector generator.

usage:  python golden.py [out_dir]
writes  stim.mem  : one line per sample  {gap[3:0], eos, x[15:0], y[15:0]}  (hex)
        gold.mem  : one line per sequence {beta1[32:0], beta0[48:0], mse[47:0]} (hex)
        tb_params.vh
It also checks every bit-width assumption of the RTL and compares the
fixed-point result with a floating-point least-squares fit.
"""
import sys, os, random
import numpy as np
from gen_recip import recip_div

FW = 16


def lr_fixed(xs, ys):
    n = len(xs)
    sx, sy = sum(xs), sum(ys)
    sxx = sum(x * x for x in xs)
    sxy = sum(x * y for x, y in zip(xs, ys))
    syy = sum(y * y for y in ys)
    # --- width checks of the accumulators
    assert abs(sx) < 2**24 and abs(sy) < 2**24
    assert sxx < 2**39 and syy < 2**39 and abs(sxy) < 2**39

    cxy = n * sxy - sx * sy
    d = n * sxx - sx * sx
    cyy = n * syy - sy * sy
    assert 0 <= d < 2**47 and 0 <= cyy < 2**47 and abs(cxy) <= 2**47

    if d == 0:
        b1 = 0
    else:
        dvd = abs(cxy) << FW
        assert dvd < 2**64 and (dvd >> 32) < d          # no divider overflow
        q = dvd // d
        b1 = -q if cxy < 0 else q
    assert abs(b1) < 2**32                              # fits Q17.16

    b0num = (sy << FW) - b1 * sx
    assert abs(b0num) < 2**57
    q = abs(b0num) // n
    assert (abs(b0num) >> 48) < n
    b0 = -q if b0num < 0 else q

    msenum = (cyy << FW) - b1 * cxy
    assert 0 <= msenum < 2**63                          # 66-bit modular math is exact
    assert (msenum >> 48) < n * n
    mse = msenum // (n * n)

    # --- optimization B: the RTL divides by multiplying with ceil(2^k / N)
    #     (see gen_recip.py). It must give exactly the same quotients.
    assert recip_div(abs(b0num), n, "b0") == abs(b0num) // n
    t = recip_div(msenum, n, "mse_step1")
    assert t == msenum // n and t < 2**56
    assert recip_div(t, n, "mse_step2") == mse
    return b1, b0, mse


def float_check(xs, ys, b1, b0, mse):
    x = np.array(xs, dtype=np.float64)
    y = np.array(ys, dtype=np.float64)
    n = len(x)
    d = n * np.sum(x * x) - np.sum(x) ** 2
    if d == 0:
        fb1 = 0.0
    else:
        fb1 = (n * np.sum(x * y) - np.sum(x) * np.sum(y)) / d
    fb0 = (np.sum(y) - fb1 * np.sum(x)) / n
    fmse = np.mean((y - fb0 - fb1 * x) ** 2)
    e1 = abs(b1 / 2**FW - fb1)
    e0 = abs(b0 / 2**FW - fb0)
    em = abs(mse / 2**FW - fmse)
    return e1, e0, em, fmse


def tc(v, bits):
    return v & ((1 << bits) - 1)


def make_cases(rng):
    cases = []
    cases.append(([123], [-456]))                                   # N = 1
    cases.append(([0, 1], [-32768, 32767]))                         # max slope
    cases.append(([7] * 10, [rng.randint(-32768, 32767) for _ in range(10)]))  # D = 0
    xs = list(range(-25, 25))
    cases.append((xs, [3 * x + 5 for x in xs]))                     # perfect line, MSE = 0
    cases.append(([(-32768 if i % 2 else 32767) for i in range(256)],
                  [(32767 if i % 3 else -32768) for i in range(256)]))   # extremes, N = 256
    cases.append(([-32768] * 128 + [32767] * 128, [32767] * 128 + [-32768] * 128))
    for _ in range(30):
        n = rng.randint(2, 256)
        if rng.random() < 0.5:
            a, b = rng.uniform(-4, 4), rng.uniform(-2000, 2000)
            xs = [rng.randint(-6000, 6000) for _ in range(n)]
            ys = [max(-32768, min(32767, int(a * x + b + rng.gauss(0, 300)))) for x in xs]
        else:
            xs = [rng.randint(-32768, 32767) for _ in range(n)]
            ys = [rng.randint(-32768, 32767) for _ in range(n)]
        cases.append((xs, ys))
    return cases


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else "."
    os.makedirs(out, exist_ok=True)
    rng = random.Random(2026)
    cases = make_cases(rng)

    stim, gold = [], []
    worst = [0.0, 0.0, 0.0]
    for ci, (xs, ys) in enumerate(cases):
        b1, b0, mse = lr_fixed(xs, ys)
        e1, e0, em, fmse = float_check(xs, ys, b1, b0, mse)
        worst = [max(worst[0], e1), max(worst[1], e0), max(worst[2], em / max(fmse, 1.0))]
        gold.append((tc(b1, 33) << 97) | (tc(b0, 49) << 48) | tc(mse, 48))
        # half of the sequences are sent back-to-back, the rest with random idle gaps
        back2back = ci % 2 == 0
        for i, (x, y) in enumerate(zip(xs, ys)):
            gap = 0 if back2back else (rng.randint(0, 3) if rng.random() < 0.2 else 0)
            eos = 1 if i == len(xs) - 1 else 0
            stim.append((gap << 33) | (eos << 32) | (tc(x, 16) << 16) | tc(y, 16))

    with open(os.path.join(out, "stim.mem"), "w") as f:
        f.writelines(f"{w:010x}\n" for w in stim)
    with open(os.path.join(out, "gold.mem"), "w") as f:
        f.writelines(f"{w:033x}\n" for w in gold)
    with open(os.path.join(out, "tb_params.vh"), "w") as f:
        f.write(f"`define NSAMP {len(stim)}\n`define NSEQ {len(gold)}\n")

    print(f"sequences: {len(gold)}, samples: {len(stim)}")
    print(f"max |b1 - float| = {worst[0]:.3e}  (LSB = {2**-FW:.3e})")
    print(f"max |b0 - float| = {worst[1]:.3e}")
    print(f"max rel. MSE err = {worst[2]:.3e}")


if __name__ == "__main__":
    main()
