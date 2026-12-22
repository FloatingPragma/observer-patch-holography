"""Test an invariant interior correlation against a responsive optimal-cut obstruction."""

import argparse
import json
import math
import numpy as np
from scipy.stats import binom
from native import EDGES, HERE, clock, entropy, law, protocol

N = 2**18
PAIRS = 2**20
GATEWAYS = {0, 8, 10}
HIDDEN = (4, 7)


def correlation(r):
    return np.array([r / 2, (1 - r) / 2, (1 - r) / 2, r / 2])


def controller(rng, r):
    z7 = rng.integers(0, 2, N)
    z4 = np.where(rng.random(N) < r, z7, 1 - z7)
    z2 = rng.integers(0, 2, N)
    x = rng.integers(0, 2, N)
    # Native sharp reporter at 10 visits (2,10) then (7,10).
    # Its sign rate is 1/3 for an isotropic matching sector, 1/2 otherwise.
    first = rng.random(N) < np.where(x == z2, 1 / 3, 0.5)
    challenge = x ^ first
    second = rng.random(N) < np.where(challenge == z7, 1 / 3, 0.5)
    word = 4 * x + 2 * first + second
    return dict(
        observed=np.bincount(word, minlength=8).tolist(),
        paired_core=np.bincount(2 * z4 + z7, minlength=4).tolist(),
        boundary_truth=np.bincount(4 * z2 + 2 * z7 + x, minlength=8).tolist(),
    )


def responsive_controls(rng):
    fixed = np.diag([1 / 3] * 3 + [0.0] * 3)
    sharp = np.diag([1.0] + [0.0] * 5)
    results = []
    for label, stock in (("isotropic", fixed), ("sharp", sharp)):
        detector = sharp
        for t in (0.0, math.sqrt(2)):
            state = law.channel(law.seam_kraus((2, 10), t), stock)
            p = float(np.trace(state @ detector).real)
            results.append(
                dict(stock=label, setting=t, aligned=int(rng.binomial(N, p)), model=p)
            )
    assert (
        abs(results[0]["model"] - results[1]["model"]) < 1e-14
        and results[2]["model"] - results[3]["model"] > 0.01
    )
    return results


def core_instrument(rng, r, cal):
    # Repeated attempts and threshold are unchanged from the independently
    # registered prior study. For these two paths the terminal is gateway 10.
    probs = correlation(r)
    true = rng.multinomial(PAIRS, probs)
    branches = []
    for label, number in enumerate(true):
        z4, z7 = divmod(label, 2)
        p = []
        for i, z in ((4, z4), (7, z7)):
            e = np.asarray(cal["routes"]["effective"][i][:3])
            mark = np.mean(e) * (2 / 3 if z == 0 else 1.0)
            wrong = float(
                binom.sf(853, 2**22, mark) if z == 0 else binom.cdf(853, 2**22, mark)
            )
            p.append(wrong if z == 0 else 1 - wrong)
        a, b = p
        nums = rng.multinomial(
            number, [(1 - a) * (1 - b), (1 - a) * b, a * (1 - b), a * b]
        )
        branches.append(nums.tolist())
    table = np.sum(branches, axis=0).tolist()
    return dict(
        true=np.asarray(true).tolist(),
        audit=branches,
        decoded=table,
        matches=table[0] + table[3],
    )


def collect():
    spec = protocol("stationary-protocol", "STATIONARY_DESIGN")
    rng = np.random.default_rng(spec["seed"])
    core = set(j if i == 4 else i for i, j in EDGES if 4 in (i, j))
    assert not GATEWAYS.intersection(core | {4}) and (4, 7) not in EDGES
    cal = json.loads((HERE.parent / "regional_capacity/capacity.json").read_bytes())
    assert (cal["routes"]["paths"][4], cal["routes"]["paths"][7]) == (
        [4, 2, 10],
        [7, 10],
    )
    results = []
    for r in (0.75, 0.625, 0.875, 0.5):
        e = controller(rng, r)
        c = core_instrument(rng, r, cal)
        results.append(
            dict(
                r=r,
                source_tag_pair_entropy=entropy(correlation(r)),
                exterior=e,
                illuminated=c,
                clock=clock(rng, True),
            )
        )
    fixed = []
    for e in EDGES:
        for s in (0, 1):
            rho = np.diag([int(j // 3 == s) / 3 for j in range(6)])
            for t in (0.0, 0.5, math.sqrt(2)):
                W = law.seam_kraus(e, t)
                for b, k in enumerate(W):
                    error = np.max(abs(k @ rho @ k.conj().T - (rho if s == b else 0)))
                    assert error < 1e-13
                    fixed.append(float(error))
    return dict(
        protocol=spec["sha256"],
        seed=spec["seed"],
        histories=N,
        pair_trials=PAIRS,
        hidden_neighbors=sorted(core),
        exterior_gateways=sorted(GATEWAYS),
        conditional_channel_checks=len(fixed),
        maximum_fixed_stock_error=max(fixed),
        coherent_support=False,
        panels=results,
        collar_control=responsive_controls(rng),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    d = collect()
    buf = json.dumps(d, separators=(",", ":"), allow_nan=False) + "\n"
    dst = HERE / "stationary.json"
    if cli.parse_args().write:
        dst.write_text(buf)
    else:
        assert json.loads(dst.read_bytes()) == json.loads(buf)
    for p in d["panels"]:
        print(
            p["r"],
            p["illuminated"]["matches"],
            p["source_tag_pair_entropy"],
            p["clock"]["convex_shape"],
        )
    print(d["collar_control"])
