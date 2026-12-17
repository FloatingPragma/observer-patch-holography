"""Match a single supplier sign to H's unchanged activation, then forget the stations."""

import json
import sys
from fractions import Fraction as F
from math import ceil, sqrt

import numpy as np

from .. import experiment, panel
from . import reader

SEED = 202612171521
TAIL = 31
ROOT = reader.ROOT


def signs(f, mixed):
    passed, values = panel.observe(f, mixed)

    def exact(x):
        return F(round(10240 * float(x)), 10240)

    v, _, mass = panel.design()
    w = [a / n for a, n in zip(mass, (1, 24, 24, 8), strict=True) for _ in range(n)]
    score = [
        (sum(exact(x) * F(float(u)) for x, u in zip(values, row, strict=True)) / 3) ** 2
        for row in v
    ]
    mu = sum(a * b for a, b in zip(w, score, strict=True))
    return exact(passed) ** 2, mu


def table(m, mu, arm, shuffle, activation=F(1, 4)):
    if not 0 <= activation <= F(1, 4):
        raise ValueError("Require valid activation on all opposed scores")

    # Draw two independent scores. Marginalizing both stationary addresses
    # before taking sums is legitimate here because the activation is affine.
    def law(value):
        if value == 0:
            return 1 - m
        return (m + value * mu) / 2

    slots = []
    for z in (-1, 1):
        active = F(0)
        for y in (-1, 0, 1):
            for ref in (-1, 0, 1):
                accept = F(1, 2) + arm * activation * (ref - y)
                tag = (1 + z * mu) / 2 if shuffle else F(1 + z * ref, 2)
                active += law(y) * law(ref) * accept * tag
        slots.append([active / 2, active / 2, (1 + z * mu) / 2 - active])
    probs = np.array(slots, dtype=object)
    assert probs.min() >= 0 and probs.sum() == 1
    assert all(probs.sum(0) == [F(1, 4), F(1, 4), F(1, 2)])
    return probs


def moments(data):
    n = data["n"]
    marks = np.asarray(data["marks"], dtype=np.int64)
    assert marks.shape == (2, 2, 3) and np.all(marks.sum(axis=(1, 2)) == n)
    signed = (marks[:, 1] - marks[:, 0]) / n
    mu = signed.sum() / 2
    raw = 2 * (signed[0, :2].sum() - signed[1, :2].sum())
    # Use independent banks. Each signed mark lies in [-1,1].
    e = sqrt(TAIL / n)
    e2 = 4 * sqrt(2 * TAIL / n)
    return mu, raw, e, e2


def activation_bound(data):
    """No filter gain, unsigned success probability or energy in this bound."""
    mu, raw, e, e2 = moments(data)
    least = max(0, abs(mu) - e)
    lower = max(0, raw - e2) / (4 * (1 - least**2))
    if lower > 0.25:
        raise ValueError("No admissible slope within the sampling bounds")
    return float(lower), 0.25


def grant(probs, response):
    """A binary decision after the same sign and mark, allowing either sense."""
    if not -1 <= response <= 1:
        raise ValueError("Grant probability outside the unit interval")
    # Columns D, B and blank. Rows Z=-1, +1.
    match = np.array([[-1, -1, 1], [1, 1, -1]])
    return (probs * (1 + response * match)).sum() / 2


def infer(data):
    d = float(F(data["gain"]))
    mu, raw, e, e2 = moments(data)
    b = 54 * mu / d**2
    eb = 54 * e / d**2
    energy = (raw + mu**2) / d**2
    ee = (e2 + 2 * abs(mu) * e + e**2) / d**2
    return np.array(
        [
            [raw / d**2, e2 / d**2],
            [b, eb],
            [energy, ee],
            [(3 * energy - b) / 2, (3 * ee + eb) / 2],
        ]
    )


def sample(rng, f, mixed, shuffle):
    n = ceil(F(2**31, 1) / f.gain**4)
    m, mu = signs(f, mixed)
    marks = []
    for arm in (1, -1):
        probs = np.asarray(table(m, mu, arm, shuffle), float)
        marks.append(rng.multinomial(n, probs.ravel()).reshape(2, 3).tolist())
    data = {"gain": str(f.gain), "n": n, "marks": marks}
    data["difference_spatial_energy_pressure"] = infer(data).tolist()
    return data


def run():
    rng = np.random.default_rng(SEED)
    data = {"manifest": panel.sky.registration()["manifest"], "seed": SEED}
    for key, mixed, shuffle in (
        ("ray", False, False),
        ("mixture", True, False),
        ("shuffle", False, True),
    ):
        data[key] = [sample(rng, f, mixed, shuffle) for f in panel.settings()]
    return experiment.rounded(data)


if __name__ == "__main__":
    journal = run()
    file = ROOT / "bit.json"
    if "--write" in sys.argv:
        file.write_text(json.dumps(journal, indent=2, allow_nan=False) + "\n")
    else:
        experiment.replay(journal, json.loads(file.read_text()))
    for label in ("ray", "mixture", "shuffle"):
        rest = journal[label][0]
        print(label, infer(rest))
        if label != "shuffle":
            print("activation interval", activation_bound(rest))
        bank = np.asarray(rest["marks"]) / rest["n"]
        for response in (-1, 0, 1):
            print("grant", response, [float(grant(p, response)) for p in bank])
