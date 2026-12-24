"""Compare native stocks with independent closing and loop errors on each cut."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from .. import clock_trial
from ..diamond import capacity as cap, fair, records as r
from ..wall_clock import replication
from . import archive, generate, stock

TAU = np.log(5 * 200 * 12 / 0.01)


def contrasts(group, gain):
    t, edges, hi, word, case, branches = group
    shifts = np.zeros((len(t), branches.shape[1], gain.shape[1]))
    i = np.arange(len(t))
    delta = branches - gain[t[:, None], edges][:, None]
    shifts[
        i[:, None, None], np.arange(branches.shape[1])[None, :, None], edges[:, None]
    ] = delta
    np.testing.assert_array_equal(shifts[i, case], 0)
    return shifts


def joint(inst, tape, t, shifts):
    """One actual reading. Return its transformed values and full joint errors."""
    n, m, _ = shifts.shape
    P = inst["P"][:, :8]
    V = inst["sgn"][:, None] * inst["V"][:, :8]
    theta = r.kg.H * (shifts @ (inst["C"] * inst["sgn"]))
    turns = fair.turn(tape["rate"][t + 1, None], theta)
    g = (0.4 * turns[..., 1] - 0.6 * turns[..., 3]) @ V
    y = np.column_stack([tape["close"][t] @ P, g.reshape(n, m * 8)])
    cov = np.zeros((n, 8 + 8 * m, 8 + 8 * m))
    cov[:, :8, :8] = 3 * np.eye(8)
    for i in range(m):
        for j in range(i + 1):
            a = theta[:, i] - theta[:, j]
            w = (4 * np.cos(a / 3) + 9 * np.cos(a / 2)) / 25
            block = 3 * (V.T @ (w[:, :, None] * V))
            s, u = slice(8 + 8 * i, 16 + 8 * i), slice(8 + 8 * j, 16 + 8 * j)
            cov[:, s, u], cov[:, u, s] = block, block.transpose(0, 2, 1)
    return y, cov, shifts @ P


def compare(cal, factor, k, proxy, y, cov, delta):
    D = cap.forms(cal, factor)[0]
    n, m, _ = delta.shape
    coef = np.array([1.0] + [-1 / (m - 1)] * (m - 1))
    L = np.eye(y.shape[1])
    A = np.stack([np.vstack([L[:8], L[8 + 8 * i : 16 + 8 * i]]) for i in range(m)])
    H = np.einsum("a,aij->ij", coef, A.transpose(0, 2, 1) @ D @ A) / 2
    obs = (y @ A.transpose(0, 2, 1)).transpose(1, 0, 2)
    obs[:, :, :8] += delta
    gap = ((obs @ D * obs).sum(2) / 2) @ coef
    grad = np.einsum("nai,aij,a->nj", obs @ D, A, coef)
    B = H @ cov
    np.testing.assert_allclose(B.trace(axis1=1, axis2=2), 0, atol=1e-10)
    square = np.einsum("nij,nji->n", B, B)
    if square.min() < -1e-10:
        raise ArithmeticError("invalid noise cost")
    square = np.maximum(square, 0)
    length = np.einsum("ni,nij,nj->n", grad, cov, grad)
    b = np.einsum("a,nai->ni", coef, delta) @ D[:8, :8]
    value = (proxy * b).sum(1)
    w = value / (b * b).sum(1)
    if not np.isfinite(w).all():
        raise ArithmeticError("blind proxy")
    lam = 6 * r.kg.H * r.kg.ACTION / cal[0]

    def collect(weight):
        return dict(
            count=int(np.count_nonzero(weight)),
            entropy=weight.sum() * k * np.log(2),
            target=-weight.sum() * k * np.log(2) * lam / np.pi,
            actual=weight @ gap,
            gradient=(weight * weight) @ length,
            frob2=(weight * weight) @ square,
            norm=max(weight * np.sqrt(square)),
        )

    return dict(positive=collect(np.maximum(w, 0)), negative=collect(np.maximum(-w, 0)))


def read(info, tape):
    mesh, gain, groups = stock.groups(info, tape)
    inst = r.kg.instrument(info)
    cal = r.drive.scales(inst)
    out = {}
    for k, group in groups.items():
        t, edges, hi, word, case, branches = group
        shifts = contrasts(group, gain)
        y, cov, delta = joint(inst, tape, t, shifts)
        opening = (tape["lo"][t] + tape["hi"][t]) / 2
        shift = (shifts[:, 0] + shifts[:, 1:].mean(1)) / 2
        proxy = (opening + gain[t] + shift) @ inst["P"][:, :8]
        d = np.zeros_like(gain, dtype=float)
        d[t, edges[:, 0]] = (
            2 * (tape["lo"][t, edges[:, 0]] > tape["hi"][t, edges[:, 0]]).astype(int)
            - 1
        ) / 2
        signal = fair.signals(inst, tape, gain, d)
        out[k] = dict(
            counts=np.bincount(word, minlength=2 ** (k + 1)).tolist(),
            reports=np.bincount(case, minlength=1 + 2**k).tolist(),
            first=dict(
                write=int(t[0] + 1),
                edges=edges[0].tolist(),
                ends=mesh.pair[edges[0]].tolist(),
                high=int(hi[0]),
                word=int(word[0]),
                case=int(case[0]),
            ),
            meter={name: signal[name] for name in ("edge", "band", "null")},
            **{
                name: compare(cal, factor, k, proxy, y, cov, delta)
                for name, factor in zip(cap.METHODS, [1 / 3, 1], strict=True)
            },
        )
    return out


def combine(reports):
    if not reports:
        return {}

    def total(name, sign):
        rows = [x[name][sign] for x in reports]
        row = {
            key: (max if key == "norm" else sum)(x[key] for x in rows)
            for key in rows[0]
        }
        radius = cap.radius(row, TAU)
        return dict(
            **row,
            radius=radius,
            lower=row["actual"] - radius,
            upper=row["actual"] + radius,
        )

    def meter(key):
        return fair.regression(
            *(
                sum(r["meter"][key][field] for r in reports)
                for field in ("cross", "precision")
            )
        )

    return dict(
        counts={
            str(k): np.sum(
                [z["counts"] for z in reports if len(z["counts"]) == 2 ** (k + 1)],
                axis=0,
            ).tolist()
            for k in [1, 2]
            if any(len(z["counts"]) == 2 ** (k + 1) for z in reports)
        },
        meter={key: meter(key) for key in ("edge", "band", "null")},
        **{
            name: {sign: total(name, sign) for sign in ("positive", "negative")}
            for name in cap.METHODS
        },
    )


def process(job):
    panel, key, base, row = job
    if base is None:
        _, pin, info, tape, _, _ = replication.deliveries(row)
    else:
        pin = None
        info, tape, _ = clock_trial.read(base, key, row)
    return panel, key, pin, read(info, tape)


def run(root, extra, new, workers):
    jobs = list(archive.jobs(root, extra))
    book = generate.HERE / "spindle.json"
    if (new / "manifest.json").read_bytes() != book.read_bytes():
        raise ValueError("booking")
    jobs.extend(
        ("new", key, new, row) for key, row in json.loads(book.read_bytes()).items()
    )
    cases, pins = {}, {}
    with ProcessPoolExecutor(max_workers=workers) as executor:
        for panel, key, pin, row in executor.map(process, jobs):
            if key in cases:
                raise ValueError("repeated sphere")
            if pin is not None:
                pins[key] = pin, None
            cases[key] = dict(panel=panel, groups=row)
            print(panel, key, [sum(x["counts"]) for x in row.values()], flush=True)
    replication.combine(pins, lambda z: len(z))
    if len(cases) != 176:
        raise ValueError("sphere count")
    panels = {}
    for name in ("earlier", "new", "all"):
        group = [
            z["groups"]
            for z in cases.values()
            if name == "all" or (z["panel"] == "new") == (name == "new")
        ]
        panels[name] = {
            str(i): combine(
                [row for g in group for k, row in g.items() if not i or k == i]
            )
            for i in (0, 1, 2)
        }
    return dict(tau=TAU, panels=panels, cases=cases)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("root", "extra", "new"):
        p.add_argument(arg, type=Path)
    p.add_argument("--workers", type=int, default=3)
    args = p.parse_args()
    data = run(args.root, args.extra, args.new, args.workers)
    (generate.HERE / "surface.json").write_text(
        json.dumps(data, indent=1, allow_nan=False) + "\n"
    )
