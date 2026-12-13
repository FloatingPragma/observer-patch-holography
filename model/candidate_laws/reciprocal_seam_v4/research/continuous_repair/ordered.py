"""Ordered signed triples, static vacancy dynamics and electric bounds on arbitrary gaps."""

import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from ...runner import check
from ..tie_code.path import path, patterns, prefix, source
from .law import G, PHASE_DENOMINATOR

OUT = Path(__file__).with_name("ordered.json")
STOPS = (0, 1, 2, 4, 8, 16, 32, 64, 128)


def scan(p):
    weights = patterns(p)
    words = list(weights)
    cuts = np.array([prefix(w) for w in words])
    assert set(cuts[:, 9]) == {3 * p}
    bad = Counter()
    for w, row in zip(words, cuts, strict=True):
        missing = tuple(int(k) for k in np.flatnonzero(row[1:9] == 0) + 1)
        assert 3 not in missing and 6 not in missing
        bad[missing] += weights[w] ** 2
    strengths = np.minimum(cuts[:, 3] ** 2, cuts[:, 6] ** 2)
    bound = (
        sum(
            a * a * Fraction(1, int(b))
            for a, b in zip(weights.values(), strengths, strict=True)
        )
        / 162
    )
    return dict(
        zero_internal_cuts={str(k): v for k, v in sorted(bad.items())},
        inverse_square=str(bound),
        gap_limit=float(bound) * G * PHASE_DENOMINATOR,
    )


def propagate(p, stops=STOPS, background=0):
    """Ten sites, one vacancy initially at the left end, fixed companion on the right."""
    words = patterns(p)
    order = list(words)
    cuts = np.array([prefix(w) for w in words])
    amplitudes = np.array(list(words.values())) / np.sqrt(162)
    angles = amplitudes / abs(amplitudes)
    # The 9 active readings omit the last cut unless the vacancy itself is last.
    # One extra gap at j then contributes (background+F_j)^2.
    base = (cuts + background) ** 2
    potential = (base[:, 1:9].sum(axis=1)[:, None] + base) / PHASE_DENOMINATOR
    lap = np.diff(np.eye(10), axis=0)
    h = G * (lap.T @ lap)[None] + potential[:, :, None] * np.eye(10)[None]
    eig, u = np.linalg.eigh(h)
    history = np.einsum(
        "wij,wtj,wj->twi",
        u,
        np.exp(-1j * eig[:, None] * np.array(stops)[None, :, None]),
        u[:, 0, :],
    )
    history *= amplitudes[None, :, None]
    # Signs within each 27-placement block differ by a single overall sign.
    cls = np.array(
        [next(i for i in range(3) if (4 + p) in w[3 * i : 3 * i + 3]) for w in order]
    )
    signs = np.stack([angles * (cls == g) / np.sqrt(27) for g in range(3)])
    assert np.allclose(signs @ signs.T, np.eye(3))
    # Central radius one in path contacts, origin at the fifth occupied rank.
    charges = np.diff(cuts, axis=1) / 3
    core = np.stack(
        [
            charges[:, 4] + (j != 4) * charges[:, 3] + (j != 5) * charges[:, 5]
            for j in range(10)
        ],
        axis=1,
    )
    out = []
    for t, v in zip(stops, history, strict=True):
        prob = abs(v) ** 2
        assert abs(prob.sum() - 1) < 1e-11
        contact = G * (abs(np.diff(v, axis=1)) ** 2).sum()
        electric = (potential * prob).sum()
        assert (
            abs(electric + contact - G - np.dot(amplitudes**2, potential[:, 0])) < 1e-11
        )
        # Compare a second arm initially identical but with the entrance closed.
        # The nine occupied seats do not exchange. Their own charge phases remain.
        relative = np.exp(1j * t * potential[:, 0])[:, None] * v
        readings = dict(
            relative=(abs(signs @ relative) ** 2).sum(),
            relative_original=(abs(amplitudes @ relative) ** 2).sum(),
            alternating=(abs(signs @ v) ** 2).sum(),
            original=(abs(amplitudes @ v) ** 2).sum(),
            vacancy_right=prob[:, 9].sum(),
            between=prob[:, [3, 6]].sum(),
            mean_core=(core * prob).sum(),
            electric=electric,
            contact=contact,
        )
        out.append(
            dict(count=t, **{k: round(float(y), 11) for k, y in readings.items()})
        )
    return out


def run(mounted=False):
    sites, leg = path(mounted)
    chart, _ = source()
    assert chart["rim"] == sites[-10:] and chart["leg"] == leg
    return dict(
        manifest_sha256=chart["manifest_sha256"],
        rim=chart["rim"],
        companion=leg,
        seats=len(sites),
        bounds=[scan(p) for p in (0, 1)],
        zero=[propagate(p) for p in (0, 1)],
        shift=[propagate(p, background=-2) for p in (0, 1)],
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    p.add_argument("--mounted", action="store_true")
    args = p.parse_args()
    r = run(args.mounted)
    if args.write:
        OUT.write_text(json.dumps(r, indent=2) + "\n")
    check(r, json.loads(OUT.read_text()))
    print(r["bounds"])
    for case in r["zero"]:
        print(case[4], case[-1])
