"""Certify long finite catalogued cooling schedules using rational error bounds."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import exp, isqrt, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
# n, k, total collisions. Derived from convergents and checked without floats.
SCHEDULE = {
    7: (2371904687397460, 4150833202945555, 90643785570238374695290079022986),
    6: (1202262853825489, 1648352585574382, 1074998828460532040931266589944),
}
SCALE = 10**100
RHO = Q(1, 10**15)
DETUNE = Q(1, 10**14)


def turn(lam, n):
    """Approximate exp(i n theta) with Euclidean error at most 5 n / SCALE."""
    assert 0 < n <= 10**18
    x = (18 - lam) * SCALE // 18
    y = isqrt(lam * (36 - lam) * SCALE**2) // 18

    def mul(a, b):
        u, v = a
        w, z = b
        return ((u * w - v * z) // SCALE, (u * z + v * w) // SCALE)

    def binary(j):
        if j == 1:
            return x, y
        p = binary(j // 2)
        square = mul(p, p)
        return mul(square, (x, y)) if j % 2 else square

    u, v = binary(n)
    return Q(u, SCALE), Q(v, SCALE), Q(5 * n, SCALE)


def certify(lam, n, k, m):
    assert lam in (6, 7) and 0 < n < k
    _, s, _ = turn(lam, 1)
    lo, hi = 3 * s, 3 * (s + Q(1, SCALE))
    assert 2 < lo < hi < 3
    x, _, err = turn(lam, n)
    # q = 4|a|^2 = 8 lambda (1-cos n theta)/(18 Omega).
    qmin = 8 * lam * (1 - x - err) / (18 * hi)
    qmax = 8 * lam * (1 - x + err) / (18 * lo)
    assert 0 < qmin <= qmax < 4 * RHO**2
    _, y, err = turn(lam, k)
    assert 2 * (1 + y + err) < DETUNE**2
    z, _, err = turn(lam, 2 * (n + k))
    assert 2 * (1 - z - err) > 1
    assert m * qmax <= 1 < (m + 1) * qmin
    return dict(
        rho=sqrt(qmax) / 2,
        detune=sqrt(2 * (1 + y + err)),
        gap=sqrt(2 * (1 - z - err)),
        time_deficit=float(1 - m * qmin),
    )


def errors():
    # Uniform for both receipts, including the zero-displacement control.
    M = 55
    q = 4 * RHO**2
    transient = 5 * RHO * M**2 + (Q(5, 2) * DETUNE + q) * M
    oscillation = q * M * Q(11, 2)
    energy = transient + oscillation + q / 2
    count = energy + 3 * DETUNE * M + 15 * RHO * M**2 + q / 2
    # From m q to one, the remaining change in either ideal mean is at most q.
    assert energy + q < Q(2, 10**11)
    assert count + q < Q(7, 10**11)
    return dict(number=float(energy + q), count=float(count + q))


def run():
    raw = (HERE.parents[2] / "readings.json").read_bytes()
    source = json.loads(raw)
    cases = []
    for pair in source["examples"]:
        lam = pair["lam"]
        H = Q(pair["energy"])
        assert H == Q(1, 8 * lam) and pair["N"] == 2
        n, k, m = SCHEDULE[lam]
        check = certify(lam, n, k, m)
        omega = sqrt(lam * (1 - lam / 36))
        w = (12 - lam) / 18
        kept = float(H) * exp(-1)
        clicks = (float(H) - kept) / omega
        cases.append(
            dict(
                face=pair["face"],
                lam=lam,
                H=str(H),
                n=str(n),
                k=str(k),
                rounds=str(m),
                paired_counts=str(m * (n + k)),
                checks=check,
                ideal=dict(
                    energy=kept,
                    clicks=clicks,
                    common_work=w * clicks,
                    balance=float(H) - kept - w * clicks,
                ),
            )
        )
    return dict(
        manifest_sha256=source["manifest_sha256"],
        source_sha256=sha256(raw).hexdigest(),
        time=1,
        single_preparation_errors=errors(),
        cases=cases,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    result = run()
    if args.verify:
        assert result == json.loads((HERE / "readings.json").read_bytes())
        print("Verified finite schedules, moment bounds and limiting means.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
