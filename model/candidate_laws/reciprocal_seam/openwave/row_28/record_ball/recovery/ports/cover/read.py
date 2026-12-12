"""A winding certificate on the observed held signed counts, without ideal angles."""

from collections import defaultdict
from itertools import combinations
import json
from math import exp
from pathlib import Path

import numpy as np
import sympy as sp
from model.executable_model.carrier import CELL_SEAMS
from .....normal_transport import stations as src

HERE = Path(__file__).resolve().parent
EDGES = {tuple(sorted(edge)) for edge in CELL_SEAMS}
FACES = [f for f in combinations(range(12), 3) if set(combinations(f, 2)) <= EDGES]
BLADES = (13, 7, 5)
RAY = (1, 1, 1)
TARGET = 105


def load():
    meta, _ = src.survey()
    summary = src.CUT / "signed-detector-summary.json"
    s = json.loads(summary.read_bytes())
    counts = src.CUT / "signed-detector-counts.npz"
    assert src.digest(counts) == s["bin_sha256"]
    assert s["release"] == meta["release"]
    assert (
        s["rows_sha256"] == meta["files"][src.CUT.name + "/material/rows.u8"]["sha256"]
    )
    with np.load(counts, allow_pickle=False) as data:
        held = data["held"]
    assert held.shape == (120, 24, 24, 3)
    assert np.all(held >= 0) and np.all(held[..., 1:] <= held[..., 0:1])
    assert held[..., 0].sum() == s["held_signed_trials"]
    assert np.flatnonzero(held[..., 0].sum(axis=(1, 2))).tolist() == [30, 31]
    return held, dict(
        release=s["release"],
        manifest_sha256=src.MANIFEST,
        summary_sha256=src.digest(summary),
        counts_sha256=s["bin_sha256"],
        rows_sha256=s["rows_sha256"],
        seed=s["seed"],
    )


def sample(panel, arm=2, blades=BLADES):
    xs, ns = [], []
    for j in range(12):
        row = []
        for blade, sign in zip(blades, (1, -1, 1), strict=True):
            plus, minus = panel[2 * j : 2 * j + 2, blade]
            a, b = int(plus[0]), int(minus[0])
            assert a and b
            ns.append(4 * a * b // (a + b))
            row.append(
                sign
                * (sp.Rational(int(plus[arm]), a) - sp.Rational(int(minus[arm]), b))
            )
        xs.append(row)
    return sp.Matrix(xs), min(ns)


def threshold(x, n):
    # Largest integer strictly below n times the squared least singular value.
    y = n * x.T * x

    def ok(k):
        a = y - k * sp.eye(3)
        return all(a[:i, :i].det() > 0 for i in (1, 2, 3))

    lo, hi = -1, int(y.trace()) + 1
    while hi - lo > 1:
        k = (hi + lo) // 2
        if ok(k):
            lo = k
        else:
            hi = k
    return lo


def certificate(data, n, ray=RAY):
    seams = defaultdict(list)
    hits = []
    margins = []
    signs = []
    for face in FACES:
        x = data.extract(face, (0, 1, 2))
        sign = int(sp.sign(x.det()))
        assert sign
        signs.append(sign)
        margins.append(threshold(x, n))
        coeff = x.T.inv() * sp.Matrix(ray)
        assert all(coeff)
        if min(coeff) > 0:
            hits.append(list(face))
        for a, b in zip(face, face[1:] + face[:1], strict=True):
            seams[tuple(sorted((a, b)))].append(sign if a < b else -sign)
    assert set(seams) == EDGES and all(len(s) == 2 for s in seams.values())
    return dict(
        orientations=signs,
        folds=sorted([list(edge) for edge, s in seams.items() if sum(s)]),
        containing=hits,
        n=n,
        nsigma2_lower=margins,
        least=min(margins),
    )


def panel(panel, arm=2, blades=BLADES):
    x, n = sample(panel, arm, blades)
    r = certificate(x, n)
    return dict(trials=int(panel[:, blades, 0].sum()), **r)


def record():
    held, meta = load()
    total = held[30] + held[31]
    combined = panel(total)
    assert (
        combined["least"] >= TARGET
        and combined["folds"] == []
        and len(combined["containing"]) == 1
    )
    # Gaussian integral bound on the nine entries, with t = (1-9/TARGET)/2.
    error = 20 * (TARGET / 9) ** 4.5 * exp(-(TARGET - 9) / 2)
    return dict(
        **meta,
        blades=list(BLADES),
        ray=list(RAY),
        faces=list(map(list, FACES)),
        pooled=combined,
        first=panel(held[30]),
        second=panel(held[31]),
        raw=panel(total, 1),
        erased=panel(total, 2, (22, 23, 10)),
        threshold=TARGET,
        bound=float(f"{error:.7g}"),
    )


if __name__ == "__main__":
    print(json.dumps(record(), indent=2))
