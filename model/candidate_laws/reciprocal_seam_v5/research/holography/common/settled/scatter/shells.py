"""The radial sample from witnessed random words, with no radius input."""

import json
from math import asin, log, sqrt

import numpy as np

from ..sky import balls
from . import path

SEED = 202612171243
WORDS = 1 << 16
SHOTS = 1 << 20
CUTS = (0.4, 19 / 32, 0.75, 7 / 8, 0.95)
STOPS = (1, 4, 8, 16, 32, 64)
PAIRS = np.array((*path.PAIRS, (0, 0), (0, 0)))
PHASES = np.array([1, -1j, -1, 1j])


def step(v, settings, phase=True):
    # Three fair bits select one of six paired moves or two waits.
    # Eight more give independent integer powers of the four phase turns.
    rows = np.arange(len(v))
    i, j = PAIRS[settings & 7].T
    a, b = v[rows, i], v[rows, j]
    v[rows, i], v[rows, j] = (a + b - 1j * (a - b)) / 2, (a + b + 1j * (a - b)) / 2
    if phase:
        for k in range(4):
            v[:, k] *= PHASES[(settings >> (3 + 2 * k)) & 3]


def angular(v):
    # The high bit is analyzed in X,Y,Z without resolving the low bit.
    a, b = v[:, :2], v[:, 2:]
    xy = 2 * (a.conj() * b).sum(axis=1)
    return np.c_[xy.real, xy.imag, 2 * (abs(a) ** 2).sum(axis=1) - 1]


def kernel(r, R):
    # Dimensionless ratio of the de Sitter diamond weight to a*N.
    y = np.minimum(r, R)
    return np.maximum((1 - np.sqrt((1 - R**2) / (1 - y**2))) / R, 0)


def read_means(v, rng):
    u = angular(v)
    s = rng.binomial(SHOTS, np.clip((1 + u) / 2, 0, 1))
    return s * 2 / SHOTS - 1


def profile(u):
    rad2 = (u**2).sum(axis=1)
    return {
        "mean": u.mean(axis=0).tolist(),
        "gram": (u.T @ u / len(u)).tolist(),
        "r2": float(rad2.mean()),
        "r4": float((rad2**2).mean()),
        "fraction": [float((rad2 <= R * R).mean()) for R in CUTS],
    }


def predicted(turns):
    return 0.6 + 0.4 * (11 / 16) ** turns


def source_traces(rng):
    # The D and B primary positions are fair conditional on BD. Vary
    # exposure before the endpoint answer. Make a real sharp comparison.
    gate = path.hardware()[0][0]
    flip = abs(gate[0, 1]) ** 2
    assert abs(flip - 0.5) < 1e-12 and abs(gate[1, 0]) ** 2 > 0.499999
    result = []
    for p in (0.25, 0.75):
        trials = 1 << 9
        inside = rng.binomial(trials, p, WORDS)
        hits = rng.binomial(inside, flip)
        result.append((trials, inside, hits))
    t, low, hl = result[0]
    _, high, hh = result[1]
    total = [int(x.sum()) for x in (low, hl, high, hh)]
    return 4 * (hh - hl) / t, {"trials_per_setting": t, "BD_and_flip_counts": total}


def costs(reg, ledger, rng):
    # One activation per source trial, followed by a preparation and a Z sign.
    # Reserve the first 1024 of the final Z bank in every word for them.
    source = WORDS * 2 * ledger["trials_per_setting"]
    assert source <= WORDS * SHOTS
    bank = WORDS * SHOTS * 3 * (len(STOPS) + 1)
    setups = []
    for a, b, _, p in reg["ready"]:
        failures = int(rng.negative_binomial(bank, min(1.0, p)))
        setups.append([a, b, failures])
    return {
        "all_primaries_including_no_phase": bank,
        "with_source_check": source,
        "fair_writes_once_per_word": 11 * STOPS[-1],
        "stock_misses_by_contact": setups,
        "launch_misses": int(rng.negative_binomial(bank, 0.5)),
    }


def budget(R):
    # Split failure 10^-5 over word sampling and source counts at five cuts.
    peak = R / (1 + sqrt(1 - R**2))
    c = log(4 * len(CUTS) / 1e-5)
    return {
        "words": peak * sqrt(c / (2 * WORDS)),
        "activation": 4 * peak * sqrt(c / (WORDS * (1 << 9))),
    }


def run():
    registration = path.checks()
    rng = np.random.default_rng(SEED)
    v = np.zeros((WORDS, 4), complex)
    v[:, 0] = 1
    stripped = v.copy()
    erased = abs(v) ** 2
    banks = []
    archive = []
    for n in range(1, STOPS[-1] + 1):
        flags = rng.integers(2048, size=WORDS, dtype=np.uint16)
        archive.append([int(x) for x in flags[:3]])
        step(v, flags)
        step(stripped, flags, False)
        i, j = PAIRS[flags & 7].T
        rows = np.arange(WORDS)
        # If every phase record is discarded and rerandomized on
        # repetitions, each pair instead has a classical mean split.
        erased[rows, i] = erased[rows, j] = (erased[rows, i] + erased[rows, j]) / 2
        if n in STOPS:
            u = read_means(v, rng)
            banks.append(
                {
                    "turns": n,
                    "predicted_r2": predicted(n),
                    "observed": profile(u),
                    "exact_r2_for_draws": float((angular(v) ** 2).sum() / WORDS),
                }
            )
    coeff, ledger = source_traces(rng)
    radius = np.linalg.norm(u, axis=1)
    bare = read_means(stripped, rng)
    z = erased[:, :2].sum(axis=1) * 2 - 1
    dephased = np.c_[0 * z, 0 * z, z]
    estimates = []
    for R in CUTS:
        w = kernel(radius, R)
        u0 = np.linalg.norm(angular(v), axis=1)
        sample = coeff * w
        estimates.append(
            {
                "aperture": R,
                "prediction": balls.weight(asin(R)),
                "sampling_bounds": budget(R),
                "source_response": float(sample.mean()),
                "se": float(sample.std(ddof=1) / sqrt(WORDS)),
                "exact_kernel_for_draws": float(kernel(u0, R).mean()),
                "readout_shift": float((w - kernel(u0, R)).mean()),
                "with_erasure": float((coeff * kernel(abs(z), R)).mean()),
                "no_local_phase": float(
                    (coeff * kernel(np.linalg.norm(bare, axis=1), R)).mean()
                ),
                "uniform_radius": float(1 - sqrt(1 - R * R) * asin(R) / R),
            }
        )
    return {
        "registration": registration,
        "seed": SEED,
        "words": WORDS,
        "signs_per_axis": SHOTS,
        "first_three_word_codes": np.array(archive).T.tolist(),
        "stops": banks,
        "source": ledger,
        "costs": costs(registration, ledger, rng),
        "dephased": profile(dephased),
        "no_local_phase": profile(bare),
        "held_cuts": estimates,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
