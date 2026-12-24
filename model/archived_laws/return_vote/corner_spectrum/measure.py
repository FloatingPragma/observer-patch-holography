"""Mask the whole second addition. Read the other two at the incident home."""

from argparse import ArgumentParser
from functools import lru_cache
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.stats import binomtest

from .. import run
from ..frames import R, opposite, turns
from . import generate, spectrum


@lru_cache(maxsize=144)
def align(p, q):
    if q == opposite[p]:
        raise ValueError("impossible first pair")
    group = 0 if p == q else 1 if q in R[p] else 2
    return group, min(g for g in turns if g[p] == 0 and g[q] == group)


def readings(doc, plans, calibration):
    pages = doc["journal"]

    def decode(index):
        a, b = doc["slots"][index]
        if a != b:
            raise ValueError("mismatched commands")
        i, s = calibration[tuple(map(tuple, a))]
        return i if s > 0 else opposite[i]

    # The observer's decoder addresses only additions one and three.
    chosen = []
    for h, p, q, x in plans.values():
        log = pages[str(h)]
        first = {tuple(k): index for k, index in log[0][1]}
        final = {tuple(k): index for k, index in log[2][1]}
        first_p, first_q = decode(first[p]), decode(first[q])
        group, g = align(first_p, first_q)
        chosen.append(
            (group, g[decode(final[x])], [(p, first[p]), (q, first[q]), (x, final[x])])
        )
    # Separate agreement audit. No second home counts as an additional sample.
    other = {tuple(k): index for _, row in pages["0"] for k, index in row}
    if any(other[k] != value for _, _, keys in chosen for k, value in keys):
        raise ValueError("observer 0 disagrees")
    return [(g, x) for g, x, _ in chosen]


def collect(root, size):
    raw = (root / "manifest.json").read_bytes()
    reports = json.loads(raw)
    if set(reports) != {str(seed) for seed in generate.SEEDS[size]}:
        raise ValueError("different panel")
    plans = generate.setup(size)[-1]
    calibration = run.calibration()
    counts = np.zeros((3, 12), dtype=int)
    for seed, expected in reports.items():
        data = gzip.decompress((root / f"{seed}.json.gz").read_bytes())
        if sha256(data).hexdigest() != expected:
            raise ValueError("different record")
        for group, x in readings(json.loads(data), plans, calibration):
            counts[group, x] += 1
    return counts, sha256(raw).hexdigest()


def grade(counts, digest):
    result = []
    uniform, forbidden, possible = 0.0, 0, 0.0
    for j, k in enumerate(counts):
        n = int(k.sum())
        if not n:
            raise ValueError("missing input orbit")
        with spectrum.ctx.workprec(192):
            _, _, rows = spectrum.coefficients(0, j)
            law = np.array([float(row[3]) for row in rows])
            axes = spectrum.unit_axes()

            def item(a):
                norm = spectrum.dot(a, a)
                return float(
                    (1 + spectrum.dot(axes[0], a) / norm)
                    * (1 + spectrum.dot(axes[j], a) / norm)
                )

            rival = np.array([item(a) for a in axes])
        rival[abs(rival) < 1e-14] = 0.0
        rival /= rival.sum()
        mask = rival > 0
        uniform += float(k @ np.log(12 * law))
        forbidden += int(k[~mask].sum())
        possible += float(k[mask] @ np.log(law[mask] / rival[mask]))
        pvals = [binomtest(int(x), n, p).pvalue for x, p in zip(k, law, strict=True)]
        result.append(
            dict(
                second=j,
                n=n,
                counts=k.tolist(),
                min_tail=float(min(pvals)),
                rejected=[i for i, p in enumerate(pvals) if p < 0.01 / 72],
                profile=spectrum.profile(0, j, k) if j else None,
            )
        )
    return dict(
        manifest=digest,
        observations=int(counts.sum()),
        log_uniform=uniform,
        immediate_zeros=forbidden,
        log_immediate_finite=possible,
        orbits=result,
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    opt = cli.parse_args()
    print(
        json.dumps(
            {s: grade(*collect(opt.root / str(s), s)) for s in generate.SEEDS},
            indent=2,
            allow_nan=False,
        )
    )
