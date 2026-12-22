"""Compare the same L1 observer's first active write on nested regions."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
import json
from math import acos, cos, log, prod, sin
from pathlib import Path

import numpy as np

from ....unison_reply import packet
from ..refinement import read
from . import native, radial, reservoir, seats, sky

OUT = Path(__file__).with_suffix(".json")
RADII = (0.35, 0.4, 0.58)
SHIFTS = ((9, 5), (5, 21), (9, 21))
PLACES = reservoir.POSITIONS


def reports(info, tape, h, w, sites, slot):
    lab = tape["lab"][0, sites]
    edges = slot[sites[:, None], lab]
    if np.any(edges < 0):
        raise ValueError("unknown visit")
    rate = tape["rate"][0, np.asarray(info["faces"])[sites]]
    lo, hi, close = (tape[k][0, edges] for k in ("lo", "hi", "close"))
    simple = tuple(w[sites].flat), tuple((lo > hi).flat)
    panel = simple, tuple(lab.flat), *(tuple(x.flat) for x in (lo, hi, close, rate))
    complete = panel, tuple(tape["view"][0, sites].flat), tuple(h[0, sites])
    return simple, panel, complete


def hands(groups, sites):
    """Conditional forecast from the native instrument, never sample another sign."""
    answers = {}
    for g in groups:
        if set(g["sites"]).intersection(sites):
            if len(g["sites"]) != 1:
                raise ValueError("need the joint sign distribution")
            answers[g["sites"][0]] = g["probabilities"]["full"]
    options = [
        ((1, answers[k][0]), (-1, answers[k][1])) if k in answers else ((0, 1.0),)
        for k in sites
    ]
    return {
        tuple(q[0] for q in row): prod(q[1] for q in row) for row in product(*options)
    }


def entropy(p):
    return -sum(z * log(z) for z in p.values())


def exact_counts(by_place):
    counts = Counter(x for row in by_place.values() for x in row.values())
    factors = {k: prod(counts[x] for x in row.values()) for k, row in by_place.items()}
    ratios = {f"{a}_to_{b}": Fraction(factors[a], factors[b]) for a, b in SHIFTS}
    return dict(
        multiplicities={str(k): v for k, v in sorted(Counter(counts.values()).items())},
        ratios={k: str(z) for k, z in ratios.items()},
        slopes={k: log(z) / 8 for k, z in ratios.items()},
    )


def conditional(panel, signs):
    """Average over sign probabilities at fixed real offer and loop records."""
    by_place = {}
    for k, items in panel.items():
        p = Counter()
        for orientation, x in items.items():
            for y, z in signs[k, orientation].items():
                p[x, y] += z / 8
        np.testing.assert_allclose(p.total(), 1, rtol=0, atol=1e-12)
        by_place[k] = p
    ref = sum(by_place.values(), Counter())
    cross = {
        k: -sum(z * log(ref[x] / 5) for x, z in row.items())
        for k, row in by_place.items()
    }
    return dict(
        extra_nats={
            str(k): sum(entropy(signs[k, o]) for o in row) / 8
            for k, row in panel.items()
        },
        slopes={f"{a}_to_{b}": cross[b] - cross[a] for a, b in SHIFTS},
    )


def check_classes(rows, visible):
    # A record determines this key and this key determines the record.
    forward, reverse = {}, {}
    for place, group in rows.items():
        for orient, val in group.items():
            tag = min(place, 21), tuple(orient[j] for j in visible)
            if (
                forward.setdefault(tag, val) != val
                or reverse.setdefault(val, tag) != tag
            ):
                raise ValueError("class partition changed")


def region(sites, slot, cases):
    plain, panel, complete = (defaultdict(dict) for _ in range(3))
    scores, signs = {}, {}
    for info, tape, h, w, groups in cases:
        opening = w[list(PLACES), 0] // 27
        if sorted(opening) != [0, 0, 0, 0, 1]:
            raise ValueError("unexpected placement")
        k = PLACES[int(opening.argmax())]
        o = tuple(int(tape["lo"][0, e] > tape["hi"][0, e]) for e in seats.EDGES)
        if (k, o) in scores:
            raise ValueError("duplicate")
        plain[k][o], panel[k][o], complete[k][o] = reports(
            info, tape, h, w, sites, slot
        )
        strict = np.isin(w[sites], [22, 58]).sum(axis=1)
        if strict.any() or np.any(w[sites, -1] // 3 % 3 == 2):
            raise ValueError("strict receipt or closing double inside")
        scores[k, o] = (w[sites, -1] // 3 % 3 - 1) ** 2 + strict
        signs[k, o] = hands(groups, sites)
        if tuple(h[0, sites]) not in signs[k, o]:
            raise ValueError("unexpected sign response")
    if set(scores) != set(product(PLACES, product((0, 1), repeat=3))):
        raise ValueError("incomplete survey")
    check_classes(plain, (0, 2))
    check_classes(panel, (0, 1, 2))
    # Test the resolution needed to retain the controlled orientation labels.
    rounded = {
        k: {
            o: (*x[:2], *(tuple(np.round(z, 1)) for z in x[2:])) for o, x in row.items()
        }
        for k, row in panel.items()
    }
    check_classes(rounded, (0, 1, 2))
    # The plus/minus detector at each site is fixed whenever it is read.
    for k in (9, 5):
        for o in panel[k]:
            if any(
                a != 0
                for y in signs[k, o]
                for j, a in zip(sites, y, strict=True)
                if j in (0, 16)
            ):
                raise ValueError("new sign measured on the outer annulus")
    return dict(
        homes=sites.tolist(),
        score_sums={
            str(k): sum(scores[k, o] for o in panel[k]).tolist() for k in PLACES
        },
        words_and_orientations=exact_counts(plain),
        before_hand=exact_counts(panel),
        recorded=exact_counts(complete),
        calibrated=conditional(panel, signs),
    )


def weights(angle, beta):
    """Supplied equal-radius geometry, in the units of the return schedule."""
    h = radial.patch(beta)["H"]

    def distance(a):
        return (
            acos(1 - (h * radial.R) ** 2 * (1 - cos(a))) / h
            if h
            else 2 * radial.R * sin(a / 2)
        )

    def weight(L, r):
        if r >= L:
            return 0.0
        if not h:
            return (L * L - r * r) / (2 * L)
        return (cos(h * r) - cos(h * L)) / (h * sin(h * L))

    rows = []
    for a in RADII[1:]:
        length = distance(a)
        u, v = [weight(length, distance(angle[j])) for j in (11, 12)]
        rows.append(dict(radius=length, at11=u, at12=v, contrast=(u - 3 * v) / 4))
    return rows


def report():
    cases = [
        (i, t, h, read.words(i)[0], native.opening(i, t, h))
        for _, (i, t, h) in reservoir.load()
    ]
    info = cases[0][0]
    slot, _ = radial.frames(info)
    n = sky.directions(info)[120:]
    angle = np.arccos(np.clip(n @ n[8], -1, 1))
    for i, _, _, _, _ in cases:
        if i["faces"] != info["faces"] or i["partners"] != info["partners"]:
            raise ValueError("chart or visit order changed")
    return dict(
        receipt=packet.digest(reservoir.BOOK),
        angles={str(k): float(angle[k]) for k in np.flatnonzero(angle < 0.6)},
        regions={str(a): region(np.flatnonzero(angle < a), slot, cases) for a in RADII},
        weights={
            label: weights(angle, beta)
            for label, beta in (("flat", 1.0), ("patch", radial.BETA))
        },
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
