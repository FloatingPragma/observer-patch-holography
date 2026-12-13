"""Full short path replay using physical labels and every electric update."""

import argparse
from itertools import pairwise, permutations
import json
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import expm_multiply

from ...runner import check
from ..tie_code.path import path
from .law import Record, build
from .quartet import profile, envelope

OUT = Path(__file__).with_name("flight.json")


def determinant():
    """Odd outcomes of colour transpositions, with an incoherent permutation control."""
    terms = list(permutations((1, 2, 3)))
    v = np.array(
        [(-1) ** sum(x > y for i, x in enumerate(w) for y in w[i + 1 :]) for w in terms]
    ) / np.sqrt(6)
    for i, j in ((0, 1), (1, 2), (0, 2)):
        swapped = [
            terms.index(tuple(w[j if t == i else i if t == j else t] for t in range(3)))
            for w in terms
        ]
        assert np.allclose(v[swapped], -v)
    probe = np.outer(v, v)
    return float(v @ probe @ v), float(np.trace(probe) / 6)


def trajectory(mounted=False):
    sites, _ = path(mounted)
    sites = sites[208:232]
    n = len(sites)
    edges = tuple(pairwise(range(n)))
    seed = Record(
        (1, 5, 2, 3) + (0,) * (n - 4), (1, -2, -1) + (0,) * (n - 4), (0,) * (n - 1)
    )
    words, k, d, h = build(seed, edges)
    z = profile(6)
    packet = []
    seats = []
    for w in words:
        assert tuple(x for x in w.tags if x) == (1, 5, 2, 3) and not any(w.collars)
        s = [i for i, x in enumerate(w.tags) if x]
        gaps = tuple(b - a - 1 for a, b in pairwise(s))
        amp = complex(*z.get(gaps, (0, 0)))
        packet.append(1j ** (s[0] % 4) * amp * envelope(s[0] - 6, 5))
        seats.append(s)
    initial = np.asarray(packet) / np.linalg.norm(packet)
    seats = np.array(seats)
    span = seats[:, 3] - seats[:, 0] + 1
    assert len(words) == 10626 and span[abs(initial) > 0].max() == 10
    centre = seats.mean(axis=1)
    assert np.max(abs(np.sum(abs(initial) ** 2) - 1)) < 1e-12
    cases = {}
    for name, v, operator in [
        ("forward", initial, h),
        ("reverse", initial.conj(), h),
        ("no_electric", initial, k),
    ]:
        samples = []
        for t, a in enumerate(
            expm_multiply(-1j * operator, v, start=0, stop=32, num=33)
        ):
            if t not in (0, 1, 2, 4, 8, 16, 32):
                continue
            p = abs(a) ** 2
            assert abs(sum(p) - 1) < 1e-11
            electric = p @ d
            exchange = np.vdot(a, k @ a).real
            if name != "no_electric":
                assert abs(electric + exchange - np.vdot(v, h @ v).real) < 1e-10
            obs = dict(
                centre=p @ centre,
                span=p @ span,
                within_ten=p[span <= 10].sum(),
                within_sixteen=p[span <= 16].sum(),
                same=abs(np.vdot(v, a)) ** 2,
                electric=electric,
                exchange=exchange,
            )
            samples.append(
                dict(count=t, **{j: round(float(x), 10) for j, x in obs.items()})
            )
        cases[name] = samples
    return dict(
        sites=sites, placements=len(words), colour=list(determinant()), cases=cases
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    p.add_argument("--mounted", action="store_true")
    args = p.parse_args()
    r = trajectory(args.mounted)
    if args.write:
        OUT.write_text(json.dumps(r, indent=2) + "\n")
    check(r, json.loads(OUT.read_text()))
    for name, rows in r["cases"].items():
        print(name, rows[3], rows[-1])
