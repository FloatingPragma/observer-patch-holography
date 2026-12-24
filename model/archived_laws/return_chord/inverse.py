"""Infer a return law from two consecutive deliveries, ignoring the proposal trace."""

from argparse import ArgumentParser
import gzip
from hashlib import sha256
import json
from math import hypot, log, sqrt
from pathlib import Path

import numpy as np
from scipy.stats import binomtest

from . import audit, read, run, stopping

RATES = {"majority": 41 / 81, "unanimous": 41 / 1296}
U = read.VECTORS[0]
V = U.conj().T
PREP = V @ read.INITIAL @ U
INVERSE = V @ (2 * np.eye(3) - 5 * read.QUAD + read.SPIN) @ U
ENERGY = read.VALUES[0]
ANGLE = (
    (ENERGY[:, None] - ENERGY[None, :]) * 5 * (read.instrument.P - read.instrument.phi)
)


def gamma(rate):
    return rate / (rate + np.expm1(1j * ANGLE))


def law(rate):
    state = U @ (PREP * gamma(rate)) @ V
    scores = np.einsum("uvij,xji->uvx", state, read.EFFECTS)
    if abs(scores.imag).max() > 1e-12 or scores.real.min() < -1e-12:
        raise ArithmeticError("invalid effect")
    p = scores.real.copy()
    p[p < 1e-14] = 0.0
    if abs(p.sum(axis=-1) - 1).max() > 1e-12:
        raise ArithmeticError("not a distribution")
    return p


def frequency(k, i, j):
    n = k.sum(axis=-1)
    z = PREP[:, :, i, j]
    w = z.conj()[:, :, None] * INVERSE[None, None, :, i, j]
    norm = float(np.sum(n * abs(z) ** 2))
    if norm <= 0:
        raise ValueError("unexcited mode")
    estimate = np.sum(k * w) / norm

    def half(values):
        spread = np.ptp(values, axis=-1)
        return sqrt(0.5 * log(2 * 24 / 0.01) * np.sum(n * spread**2)) / norm

    er, ei = half(w.real), half(w.imag)
    radius = hypot(er, ei)
    angle = float(ANGLE[i, j])
    lower = max(0.0, abs(estimate - 1) - radius) / abs(angle)
    # Under a geometric count law, (1/gamma-1)/(exp(i angle)-1)
    # is the mean. Bound the inversion error on the whole disk.
    interval = None
    if radius < abs(estimate):
        step = np.expm1(1j * angle)
        mean = (1 / estimate - 1) / step
        error = radius / (abs(step) * abs(estimate) * (abs(estimate) - radius))
        interval = [float(max(1, mean.real - error)), float(mean.real + error)]
    return dict(
        angle=angle,
        real=float(estimate.real),
        imag=float(estimate.imag),
        half_widths=[er, ei],
        radius=radius,
        excludes_fixed=bool(abs(estimate) + radius < 1),
        min_mean=float(lower),
        geometric_interval=interval,
    )


def grade(table, arm, neighbours):
    k = np.zeros((12, 12, 12), dtype=int)
    for u, v, *items in table:
        k[u, v] = items
    other = next(a for a in RATES if a != arm)
    rate = RATES[arm]
    pred = law(rate)
    used = k > 0
    if np.any(pred[used] <= 0) or k.sum() == 0:
        raise ValueError("unexpected record")

    def score(alt):
        impossible = int(k[alt == 0].sum())
        seen = used & (alt > 0)
        value = float(k[seen] @ np.log(pred[seen] / alt[seen]))
        return dict(
            forbidden=impossible,
            finite_log_ratio=value,
            passed=bool(impossible or value > log(1000)),
        )

    modes = []
    for i, j in [(1, 0), (2, 1), (2, 0)]:
        result = frequency(k, i, j)
        target = gamma(rate)[i, j]
        gap = complex(result["real"], result["imag"]) - target
        modes.append(
            dict(
                **result,
                prediction=[float(target.real), float(target.imag)],
                inside=bool(abs(gap) <= result["radius"]),
            )
        )
    return dict(
        n=int(k.sum()),
        neighbours=neighbours,
        tail=float(binomtest(neighbours, int(k.sum()), 7 / 41).pvalue),
        alternate=score(law(RATES[other])),
        uniform=score(np.ones_like(pred) / 12),
        stopped=score(read.forecast(0)[0][0]),
        once=score(law(1.0)),
        modes=modes,
        counts=table,
    )


def measure(size, directory):
    raw = (directory / "manifest.json").read_bytes()
    sealed = json.loads(raw)
    if set(sealed) != {str(seed) for seed in stopping.SEEDS[size]}:
        raise ValueError("missing trials")
    plans = run.setup(size)[2]
    book = run.booking(size)
    counts = {a: {} for a in stopping.ARMS}
    neighbours = dict.fromkeys(stopping.ARMS, 0)

    def home(doc, index):
        return stopping.local(doc["journal"][str(index)], doc["slots"])

    for seed, expected in sealed.items():
        data = gzip.decompress((directory / f"{seed}.json.gz").read_bytes())
        if sha256(data).hexdigest() != expected:
            raise ValueError("incorrect journal")
        first, *following = json.loads(data)
        init = home(first, 0)
        known = {}
        for corner, (h, p, q, x) in plans.items():
            contacts = book[corner][0]
            key, y, _, _, left = contacts
            before = home(first, h)
            if key != x or any(before[k] != init[k] for k in contacts):
                raise ValueError("different initial readings")
            known[corner] = audit.align(before[p], before[left], before[y])
        for doc, arm in zip(following, stopping.ARMS, strict=True):
            check = home(doc, 0)
            for corner, (h, p, q, x) in plans.items():
                contacts = book[corner][0]
                after = home(doc, h)
                if any(after[k] != check[k] for k in contacts):
                    raise ValueError("different answers")
                a, b, g = known[corner]
                counts[arm].setdefault((a, b), [0] * 12)[g[after[x]]] += 1
                neighbours[arm] += int(after[x] == after[contacts[1]])
    panels = {}
    for arm, rows in counts.items():
        panels[arm] = grade(
            [[u, v, *vls] for (u, v), vls in sorted(rows.items())], arm, neighbours[arm]
        )
    return dict(manifest=sha256(raw).hexdigest(), seeds=len(sealed), panels=panels)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    opt = cli.parse_args()
    print(
        json.dumps(
            {s: measure(s, opt.root / str(s)) for s in stopping.SEEDS},
            indent=2,
            allow_nan=False,
        )
    )
