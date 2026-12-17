"""Check the charge timing with D's total receipts and a single-step calibration."""

import argparse
from hashlib import sha256
import json

from flint import arb, arb_series, ctx
import numpy as np

from . import experiment as e

SEED = 202612171909
N = 2**61
OUTPUT = e.HERE / "hand.json"
GRID = 2**39


def distribution(p):
    """Enclose the entire cumulative law before rounding on the dyadic grid."""
    cap = ctx.cap
    try:
        ctx.cap = e.LIMIT + 1
        with ctx.workprec(512):
            p = arb(str(p))
            c = p*p + (1-p)**2
            d = arb(3)/8*(.5 + arb(3).sqrt()/(3*arb.pi())*(p*p/c-.5))
            x = arb_series([0, 1])
            a = arb(7)/32
            top, bottom = (a*x)**4, (1-(1-a)*x)**4
            den = bottom-(1-c)*top
            tick = 1-(bottom-top)*(den*(den-(1-d)*c*top)).rsqrt()
            cumulative = tick/(1-x)
            ends = [int((v*GRID+.5).floor().unique_fmpz()) for v in cumulative.coeffs()]
    finally:
        ctx.cap = cap
    assert len(ends) == e.LIMIT+1 and ends[-1] == GRID and ends[0] == 0
    counts = np.diff(ends)
    assert min(counts) >= 0
    return counts/GRID


def sample(rng, probs):
    counts = np.zeros(e.LIMIT, dtype=np.int64)
    for _ in range(N >> 55):
        counts += rng.multinomial(2**50, probs, size=32).sum(axis=0)
    assert int(counts.sum()) == N
    return {
        "histogram": sha256(counts.astype("<i8").tobytes()).hexdigest(),
        "sum": sum(i*int(a) for i, a in enumerate(counts, 1)),
        "sum2": sum(i*i*int(a) for i, a in enumerate(counts, 1)),
    }


def experiment(root=None):
    info = e.registration()
    rng = np.random.default_rng(SEED)
    native = e.predictions() if root is None else e.collider(root, info["fields"])
    charge = [e.counts(rng, p) for p in (native["single"], *native["clean"][84:86])]
    rows = {}
    for name, p in e.settings():
        if name.startswith("common"):
            continue
        rows[name] = sample(rng, distribution(p))
    return dict(seed=SEED, trials=N, charge_trials=e.N, charge=charge, receipts=rows)


def phase(data):
    n = data["charge_trials"]
    error = (arb(16)/n).sqrt() + arb("2e-11")
    l, first, second = [arb(k)/n + arb(0, error) for k in data["charge"]]
    h = .5-2*(l-.5)**2
    step = (second/h-1).acos() - (first/h-1).acos()
    if not 0 < step < arb.pi():
        raise ValueError("No resolved positive phase increment.")
    return step


def mean(record, n):
    # Hoeffding for the second moment, then Bernstein for the mean.
    upper = arb(record["sum2"])/n + e.LIMIT**2*(arb(16)/n).sqrt()
    error = (64*upper/n).sqrt() + arb(64*e.LIMIT)/(3*n) + arb("2e-8")
    return arb(record["sum"])/n + arb(0, error)


def rates(data):
    step = phase(data)
    means = {k: mean(row, data["trials"]) for k, row in data["receipts"].items()}
    # The same positive phase per delivery cancels in each relative rate.
    return step*means["vacuum"], {k: (means["vacuum"]/v)**2
                                 for k, v in means.items() if k != "vacuum"}


def delayed(law):
    """Hide a delay at the end of a tick while preserving the charge fringe."""
    old = np.array([20, 200])
    new = np.array([561, 789, 1017])

    def features(j):
        return np.array([np.ones(len(j)), np.cos(j/108), np.sin(j/108)])

    weights = np.linalg.solve(features(new), features(old).sum(axis=1))
    out = law.copy()
    out[old] -= 1e-4
    out[new] += 1e-4*weights
    assert min(weights) > 0 and min(out) >= 0
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write and args.ldc is None:
        parser.error("Use the Collider to generate the record.")
    data = experiment(args.ldc)
    if args.write:
        OUTPUT.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8", newline="\n")
    else:
        assert data == json.loads(OUTPUT.read_bytes())
    duration, estimates = rates(data)
    print("radians per receipt", phase(data))
    print("vacuum radians per tick", duration)
    for name, rate in estimates.items():
        print(name, "squared rate change in ppb", ((rate-1)*10**9).str(10, more=True))
