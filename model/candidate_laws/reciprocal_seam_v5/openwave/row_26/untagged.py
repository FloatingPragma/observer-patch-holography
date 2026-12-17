"""Reconstruct delivery frequencies and measure public entropy without a route tape."""

import json
from hashlib import sha256
from math import log2
from pathlib import Path

import numpy as np

from ...research.holography.common.settled.scatter import echo, radii
from . import enclosing as e

PIN = "3b9ec300846cf6e826fa41e482bd19d7911bc2b8cbd4d0499d27ba30fa2ff1b6"
SEED = 202612171426
N = 1 << 26
OUT = Path(__file__).with_suffix(".json")
MIX = np.array([5 / 8, 3 / 8])
ROUTES = ("centre", "plus")
READERS = (*ROUTES, "minus")


def native():
    """All shutters are completed before the random receiver choice."""
    v = []
    for name in ROUTES:
        word = radii.BALANCED[name]
        _, entry = echo.budget(echo.packed(word), echo.basis(echo.COMPLEMENT))
        cost, sent = echo.budget([echo.LEFT, echo.RIGHT], entry)
        echo.d.close(cost, 2 * echo.ACTIVE)
        v.append(sent)
    both = np.hstack(v)
    matrices = []
    for name in READERS:
        reverse = echo.ph.reverse(radii.BALANCED[name])
        assert len(reverse) == 162
        received = echo.strip(reverse) @ both
        matrix = (abs(received) ** 2).reshape(4, 2, 6).sum(axis=1)
        table = np.rint(8 * matrix).astype(int)
        echo.d.close(8 * matrix, table)
        matrices.append(table)
    echo.d.close(v[0][:, 0] + v[0][:, 1], v[1][:, 0] + v[1][:, 1])
    return np.array(matrices)


def recover(freq):
    """Accept only two four-outcome receiver frequencies. Keep the signed errors."""
    x = freq[:, :3] - freq[:, 3:]
    return (4 * x - 2 * x[::-1]) / 3


def preparations():
    for group in ("load", "transfer"):
        for sign in (-1, 1):
            p = e.changes(sign, group == "transfer")
            yield group, sign, np.array([[x / 4, x / 4, (1 - x) / 2] for x in p])
    yield "unequal", 0, np.array([[1, 7, 4], [8, 9, 3]]) / 32


def replacement(rng, pairs, gain):
    """Fixed detector. Its inputs are the chosen inverse, observed pair and calibration."""
    yes = 0
    records = []
    for row, a in zip(pairs, gain, strict=True):
        kept = rng.binomial(row, abs(a))
        fresh = int(row.sum() - kept.sum())
        substitute = int(rng.binomial(fresh, 0.5))
        yes += int(kept[(slice(2) if a >= 0 else slice(2, None))].sum()) + substitute
        records.append({"retained": kept.tolist(), "fair_positive": substitute})
    first = int(rng.binomial(yes, 0.5))
    answers = [first, yes - first, int(pairs.sum()) - yes]
    return {
        "choices": records,
        "answers": answers,
        "bits": -sum(n / N * log2(n / N) for n in answers),
    }


def tickets():
    data = e.OUT.read_bytes()
    assert sha256(data).hexdigest() == PIN
    spec = json.loads(data)
    for route in ROUTES:
        assert tuple(map(int, "".join(spec["words"][route]))) == radii.BALANCED[route]
    nominal = np.array(
        [
            [r["band"][1] for r in bank["calibration"]["routes"]]
            for bank in spec["stations"]
        ]
    )
    weights = np.rint(e.DEN * nominal).astype(int)
    target = weights / e.DEN
    gain = (4 * target - 2 * target[:, ::-1]) / (3 * MIX)
    assert np.max(abs(gain)) < 1
    return spec, weights, gain


def report():
    spec, weights, gain = tickets()
    opening = echo.d.check()
    for key in ("manifest", "extract"):
        assert opening[key] == spec[key]
    rng = np.random.default_rng(SEED)
    tables = native()
    cases = []
    for mode, sign, population in preparations():
        laws = (tables @ population.flatten()) / 8
        banks = np.array([rng.multinomial(N, law) for law in laws])
        estimate = recover(banks[:2] / N)
        predicted = (tables[2] @ estimate.flatten()) / 8
        tests = []
        for values, calibrated in zip(weights, gain, strict=True):
            # Each copy draws one inverse. Retain all UT replies.
            pairs = rng.multinomial(N, (laws[:2] * MIX[:, None]).ravel()).reshape(2, 4)
            tests.append(
                {
                    "inverse_and_pair": pairs.tolist(),
                    "calibrated": replacement(rng, pairs, calibrated),
                    "guessed": replacement(rng, pairs, values / e.DEN),
                }
            )
        cases.append(
            {
                "mode": mode,
                "sign": sign,
                "preparation": population.tolist(),
                "sharp": banks.tolist(),
                "recovered": estimate.tolist(),
                "prediction_minus": predicted.tolist(),
                "apertures": tests,
            }
        )
    return {
        "manifest": spec["manifest"],
        "extract": spec["extract"],
        "enclosing_sha256": PIN,
        "seed": SEED,
        "offers_per_bank": N,
        "routes": ROUTES,
        "inverses": READERS,
        "seats": [1600534000 + i for i in echo.path.HOMES],
        "words": {name: radii.BALANCED[name] for name in READERS},
        "pair_tables_eighths": tables.tolist(),
        "rims": e.RIMS,
        "choice": MIX.tolist(),
        "tickets_24": weights.tolist(),
        "conditional_gain": gain.tolist(),
        "cases": cases,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
