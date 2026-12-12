"""Four-contact test of the orbit interpretation of a receiver's electric sky."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np
from scipy import sparse

from ..spectral_area import read as spectrum

PATH = Path(__file__).with_name("record.json")


def directions(s):
    n = len(s.areas)
    data = np.hstack(
        [
            spectrum.launch(s, list(range(i, min(i + 128, n))), 2, 1 / 3)
            for i in range(0, n, 128)
        ]
    )
    d = spectrum.calibrate(s.curl, *data)
    root = sparse.diags(np.sqrt(d))
    z = root @ (s.curl.T @ s.curl) @ root
    ev, u = sparse.linalg.eigsh(
        z, k=5, sigma=-1e-6, v0=np.random.default_rng(0).standard_normal(n)
    )
    assert abs(ev[0]) < 1e-12 and ev[1] > 0 and ev[4] > ev[3]
    assert np.linalg.norm(z @ u - u * ev) < 1e-10
    x = u[:, 1:4]
    return x / np.linalg.norm(x, axis=1)[:, None]


def seam_records(c, edge):
    """Transpose the step once for all launch trials, reading only one seam."""
    a = list(map(Q, c.areas))
    first = [Q(col.get(edge, 0)) for col in c.curl]
    old = now = first
    history = [first]
    for _ in range(2):
        kick = [Q(0)] * len(c.seams)
        for col, y, w in zip(c.curl, now, a, strict=True):
            if y:
                for e, t in col.items():
                    kick[e] += y * t / (9 * w)
        nxt = [
            2 * y - x - sum(t * kick[e] for e, t in col.items())
            for x, y, col in zip(old, now, c.curl, strict=True)
        ]
        history.append(nxt)
        old, now = now, nxt
    return list(zip(*history, strict=True))


def quartet(n, indices):
    chosen = []
    for j in indices:
        trial = chosen + [j]
        matrix = np.column_stack([n[trial], np.ones(len(trial))])
        if np.linalg.svd(matrix, compute_uv=False)[-1] > 1e-8:
            chosen = trial
        if len(chosen) == 4:
            break
    return chosen


def panel(level, kind):
    c, _, s, _ = spectrum.source.sphere(level, kind)
    n = directions(s)
    shots = seam_records(c, s.seam)
    tests = []
    for t in [1, 2]:
        active = [i for i, row in enumerate(shots) if not any(row[:t]) and row[t]]
        ids = quartet(n, active)
        assert len(ids) == 4
        q = n[ids]
        centred = q - q.mean(axis=0)
        sigma = np.linalg.svd(centred, compute_uv=False)[-1]
        tests.append(
            dict(
                t=t,
                active=len(active),
                ids=ids,
                returns=[[str(y) for y in shots[i]] for i in ids],
                gram=q @ q.T,
                min_rms_cosine=sigma / 2,
                min_signal=str(min(abs(shots[i][t]) for i in active)),
            )
        )
    return dict(
        name=s.name,
        seam=list(c.seams[s.seam]),
        faces=c.faces,
        tests=tests,
        initially_quiet=sum(not r[0] for r in shots),
        still_quiet=sum(not any(row) for row in shots),
    )


def measure():
    return spectrum.portable(
        dict(
            **spectrum.checks(),
            panels=[
                panel(level, kind)
                for level in (3, 4)
                for kind in ("registered", "full")
            ],
        )
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--create", action="store_true")
    args = cli.parse_args()
    obj = measure()
    if args.create:
        with PATH.open("x") as f:
            f.write(json.dumps(obj, indent=2) + "\n")
    spectrum.check(json.loads(PATH.read_bytes()), obj)
    print(
        [(p["name"], [s["min_rms_cosine"] for s in p["tests"]]) for p in obj["panels"]]
    )
