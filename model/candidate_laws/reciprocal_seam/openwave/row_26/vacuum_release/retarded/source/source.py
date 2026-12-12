"""Four-owner source, with separate parity and phase-kick probability readers."""

import argparse
from cmath import exp
from fractions import Fraction
from hashlib import sha256
from itertools import permutations, product
import json
from math import fsum, pi, sin, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
MESH = HERE.parent / "release" / "readings.json"
THETA = pi / 3
ELL = sqrt(3) / 6
CORNERS = ((1, 1), (-1, 2), (-2, 1), (-1, -1), (1, -2), (2, -1))
LOWER, UPPER = 5, 4


def plus(a, b):
    return a[0] + b[0], a[1] + b[1]


def diff(a, b):
    return a[0] - b[0], a[1] - b[1]


def chain(e, side):
    """Three times each owner position in the oblique face basis, in C B A D order."""
    a, b = CORNERS[e - 1], CORNERS[e]
    outside = CORNERS[(e + 1 if side == 1 else e - 2) % 6]
    mirror = diff(plus(a, b), outside)
    c, d = (outside, mirror) if side == 1 else (mirror, outside)
    return c, b, a, d


def contacts(sites):
    """All distinct contacts touching the four occupied positions."""
    pairs = set()
    for a in sites:
        for offset in CORNERS:
            b = plus(a, offset)
            if b[0] % 3 and b[0] % 3 == b[1] % 3:
                pairs.add(tuple(sorted((a, b), key=lambda x: x[1])))
    return sorted(pairs)


def bank(means):
    """Random relative signs. The three entries refer to CB, BA, AD."""
    for s, t, u in product((-1, 1), repeat=3):
        w = (1 + s * means[0]) * (1 + t * means[1]) * (1 + u * means[2]) / 8
        if w:
            yield w, (1, s, s * t, s * t * u)


def words(signs):
    """Integer numerators of amplitudes, with common denominator sqrt(24)."""
    return {w: signs[w.index(LOWER)] for w in permutations((1, 2, 3, LOWER))}


def odd_law(signs, visibility):
    """Read all nine odd projectors on separate copies, with colour multiplicity."""
    psi = words(signs)
    odd = []
    for i in range(3):
        terms = []
        for w, a in psi.items():
            v = list(w)
            v[i], v[i + 1] = w[i + 1], w[i]
            overlap = visibility if LOWER in w[i : i + 2] else 1
            terms.append(a * psi[tuple(v)] * overlap)
        odd.append((1 - sum(terms) / 24) / 2)
    # Each exterior exchange puts an upper at an initially occupied site.
    return odd + [Fraction(1, 2)] * 6


def endpoints(sites, signs, visibility, theta):
    """Keep every terminal lower, averaging the three parallel bond matchings."""
    psi = {x: s * exp(1j * theta * x[1]) / 2 for x, s in zip(sites, signs)}
    bins = [0.0] * 4
    for lo, hi in contacts(sites):
        jump = hi[1] - lo[1]
        a, b = psi.get(lo, 0j), psi.get(hi, 0j)
        # Half exchange, with final field and all other stocks traced out.
        for k, (x, y) in enumerate(((1j * a, b), (a, 1j * b))):
            bins[2 * (jump - 1) + k] += (
                abs(x) ** 2 + abs(y) ** 2 + 2 * visibility * (x.conjugate() * y).real
            ) / 6
    return bins


def average(sign_bank, operation):
    samples = [(w, operation(s)) for w, s in sign_bank]
    return [fsum(w * p[i] for w, p in samples) for i in range(len(samples[0][1]))]


def infer(positive, negative):
    """Uses only heights and local kick and exposure settings."""
    a = []
    for j in (0, 2):
        d = positive[j] - positive[j + 1] - negative[j] + negative[j + 1]
        a.append(3 * d / (4 * sin(THETA)))
    return ELL**2 * (a[0] + 4 * a[1])


def measure(means, visibility):
    choices = list(bank(means))
    terms = [(Fraction(w), odd_law(s, Fraction(visibility))) for w, s in choices]
    odd = [float(sum(w * p[i] for w, p in terms)) for i in range(9)]
    ensemble = [
        (w / 12, (chain(e, side), s))
        for w, s in choices
        for e in range(6)
        for side in (-1, 1)
    ]
    kicks = [
        average(ensemble, lambda z, t=t: endpoints(*z, visibility, t))
        for t in (THETA, -THETA)
    ]
    mobility = infer(*kicks)
    return dict(
        adjacent_sign_means=means,
        odd_CB_BA_AD_and_six_outside=odd,
        exchange_work=fsum(odd),
        kick_bins=kicks,
        inverse_inertia=mobility,
        inertia=1 / mobility,
    )


def run():
    raw = MESH.read_bytes()
    band = json.loads(raw)[1]
    F = band["F1"]
    readings = [measure((1, h, 1), F) for h in (0, -0.125, -0.25, -0.5, -1)]
    readings.append(measure((0.875, 0, 0.875), F))
    for row in readings:
        row["work_gap"] = row["exchange_work"] - readings[0]["exchange_work"]
        drive = row["odd_CB_BA_AD_and_six_outside"][1]
        gap = drive - readings[0]["odd_CB_BA_AD_and_six_outside"][1]
        row["drive_gap"] = gap
        row["pair_contrast_multiplier"] = gap / F
        row["predicted_inward_per_rate"] = [
            [gap * r["inward_per_work"] for r in trial["rows"]]
            for trial in band["runs"]
        ]
    return dict(
        mesh_sha256=sha256(raw).hexdigest(),
        base=band["base"],
        F1=F,
        steps=[trial["steps"] for trial in band["runs"]],
        radii=[r["radius"] for r in band["runs"][0]["rows"]],
        probabilities="short high, short low, long high, long low at +pi/3 then -pi/3",
        banks=readings,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    path = HERE / "readings.json"
    output = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.verify:
        if path.read_text() != output:
            raise SystemExit("Four-site readings differ from replay")
    else:
        path.write_text(output)
