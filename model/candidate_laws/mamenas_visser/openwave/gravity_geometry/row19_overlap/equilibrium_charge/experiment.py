"""A single native comparison controls an overlap-only source on a stationary cell."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
STATION = HERE.parents[1] / "row26_stationarity"
sys.path.insert(0, str(STATION / "ordinary_equilibrium"))
from acquire import ACTIVE, cycle_counts  # noqa: E402
from sector_words import PAIR, SPINS, distribution  # noqa: E402
from surface import EDGES, MATCH, VECTORS, candidate, orbit_geometry  # noqa: E402

DESIGN = "e86d9e4d4a07ced525f85a083cf75e7925bdf347d5cdd834ed0ea08083ea6d70"
RHO = 2 / 71
P0 = distribution(RHO)
MATCHED = PAIR[:, MATCH].mean(axis=1)
CROSSING = PAIR[:, ~MATCH].mean(axis=1)
BASIS = np.column_stack([MATCHED - RHO, CROSSING])
RESPONSE = BASIS.T @ (P0[:, None] * BASIS)
HERALD = 8 / 27
MATCH_SIGN = (7 + PAIR[:, MATCH]) / 12
ORDINARY_GATE = np.prod(1 - HERALD * (1 - MATCH_SIGN), axis=1)
WORD_STARTS = 2**48
CLOCK_STARTS = 2**49
SEED = 421967
MENU = [("ordinary", 0.0)] + [
    (k, a)
    for k in ("fixed_volume", "free_volume", "fair_sign")
    for a in (-1 / 32, -1 / 64, 1 / 64, 1 / 32)
]
RAW = HERE / "records.json.gz"


def signs():
    """All eight native SWAP outcomes on angular ranging stocks, plus source calibration."""
    swap = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    minus = (np.eye(36) - swap) / 2

    def neg(a, b):
        return candidate.probability(np.kron(a, b), minus)

    iso = [p / 3 for p in candidate.SECTORS]
    assert np.allclose([neg(iso[0], iso[z]) for z in (0, 1)], [1 / 3, 1 / 2])
    assert np.isclose((1 - neg(iso[0], iso[0]) ** 2) * neg(iso[0], iso[0]), HERALD)

    def stock(i, z):
        axis = np.argmin(abs(VECTORS[i]))
        proj = np.eye(6)[3 * z + axis]
        return 2 * iso[z] / 3 + np.outer(proj, proj) / 3

    routes = {}
    for i, j in EDGES:
        d = int(np.argmin(abs(VECTORS[i])) != np.argmin(abs(VECTORS[j])))
        for equal in (0, 1):
            a, b = stock(i, 0), stock(j, 1 - equal)
            rates = [neg(a, a), neg(b, b), neg(a, b)]
            probs = np.prod(
                [
                    [p if w & bit else 1 - p for w in range(8)]
                    for p, bit in zip(rates, (4, 2, 1), strict=True)
                ],
                axis=0,
            )
            if (d, equal) in routes:
                assert np.allclose(probs, routes[d, equal], atol=2e-15)
            routes[d, equal] = probs
    means = np.array(
        [[0.5 / routes[d, eq][list(ACTIVE)].sum() for eq in (0, 1)] for d in (0, 1)]
    )
    return routes, means.mean(axis=1), (means[:, 1] - means[:, 0]) / 2


def settings(name, a, center, gain):
    m0 = np.array([RHO, 0])
    lens = center + gain * m0
    v0 = orbit_geometry(*lens)[1]

    def volume(b):
        return orbit_geometry(*(lens + gain * (RESPONSE @ [a, b])))[1] - v0

    b = (
        0.0
        if name in ("ordinary", "free_volume")
        else brentq(volume, -0.07, 0.07, xtol=1e-15)
    )
    for coef, offset in ((a, RHO), (b, 0.0)):
        assert all(0 <= 0.5 + coef * (6 * y - 1 - offset) <= 1 for y in (1, -1))
    # Replacing the physical sign by a fair sign changes only the total acceptance.
    if name == "fair_sign":
        prob = np.full(4096, 0.5 - 0.5 * (a * (1 + RHO) + b))
    else:
        prob = 0.5 + 0.5 * (BASIS @ [a, b])
    return b, prob


def direct(rng, a, b, fair, n=65536):
    """One-by-one source check from all fair starts, including the two actual veto stages."""
    tags = rng.integers(0, 2, (n, 12))
    pair = 1 - 2 * (tags[:, EDGES[:, 0]] ^ tags[:, EDGES[:, 1]])
    match = pair[:, MATCH]
    attempts = rng.random((n, 6)) < HERALD
    ab_plus = rng.random((n, 6)) < (7 + match) / 12
    vetoes = attempts & ~ab_plus
    prior = ~np.any(vetoes, axis=1)
    which = rng.integers(2, size=n)
    first = rng.integers(6, size=n)
    second = rng.integers(24, size=n)
    x = np.where(
        which == 0, match[np.arange(n), first], pair[:, ~MATCH][np.arange(n), second]
    )
    y = np.where(rng.random(n) < (0.5 if fair else (7 + x) / 12), 1, -1)
    keep = rng.random(n) < (
        0.5 + np.where(which == 0, a * (6 * y - 1 - RHO), b * (6 * y - 1))
    )
    return {
        "starts": n,
        "clear_six": int(prior.sum()),
        "clear_both": int((prior & keep).sum()),
        "heralds": int(attempts.sum()),
        "ordinary_veto_bits": int(vetoes.sum()),
        "intervention_signs": [
            int(np.count_nonzero(prior & (which == z) & (y == s)))
            for z in (0, 1)
            for s in (-1, 1)
        ],
    }


def collect():
    if hashlib.sha256((HERE / "DESIGN.md").read_bytes()).hexdigest() != DESIGN:
        raise ValueError("Different registered source")
    assert np.max(abs(ORDINARY_GATE / ORDINARY_GATE.sum() - P0)) < 5e-18
    law, center, gain = signs()
    norm = np.array([RHO, 0])
    out = {
        "design": DESIGN,
        "seed": SEED,
        "starts_per_word_panel": WORD_STARTS,
        "starts_per_clock_orbit": CLOCK_STARTS,
        "ordinary_gate_fraction": float(ORDINARY_GATE.mean()),
        "panels": [],
    }
    for index, (name, a) in enumerate(MENU):
        coins = np.random.SeedSequence([SEED, index]).spawn(4)
        source, clock, pairs, trial = map(np.random.default_rng, coins)
        b, prob = settings(name, a, center, gain)
        p = P0 * prob
        p /= p.sum()
        mm = np.array([p @ MATCHED, p @ CROSSING])
        assert np.max(abs(p @ SPINS)) < 3e-14
        assert (
            np.max(
                abs(mm - (norm if name == "fair_sign" else norm + RESPONSE @ [a, b]))
            )
            < 1e-14
        )
        first = source.multinomial(WORD_STARTS, np.full(4096, 1 / 4096))
        passed = source.binomial(first, ORDINARY_GATE)
        kept = source.binomial(passed, prob)
        clocks = []
        for d, m in enumerate(mm):
            same = int(clock.binomial(CLOCK_STARTS, (1 + m) / 2))
            clocks.append(
                [
                    cycle_counts(clock, n, law[d, eq], ACTIVE)
                    for eq, n in enumerate((CLOCK_STARTS - same, same))
                ]
            )
        plus = int(pairs.binomial(CLOCK_STARTS, (7 + mm[0]) / 12))
        out["panels"].append(
            {
                "source": name,
                "a": a,
                "b": b,
                "before": first.tolist(),
                "ordinary": passed.tolist(),
                "retained": kept.tolist(),
                "ab_plus": plus,
                "clock_orbits": clocks,
                "commissioning": direct(trial, a, b, name == "fair_sign"),
            }
        )
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    obj = collect()
    data = (json.dumps(obj, sort_keys=True, separators=(",", ":")) + "\n").encode()
    if args.write and not RAW.exists():
        with (
            RAW.open("wb") as target,
            gzip.GzipFile(fileobj=target, filename="", mode="wb", mtime=0) as f,
        ):
            f.write(data)
    if gzip.decompress(RAW.read_bytes()) != data:
        raise ValueError("Source or observer banks differ on regeneration")
    print(f"Verified {len(MENU)} independent fair-start, SWAP-sign and clock panels")


if __name__ == "__main__":
    main()
