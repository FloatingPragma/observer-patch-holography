"""Test time-varying electric circulation on wires away from the chosen transfer."""

from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.stats import norm

from ...unison_loom import reader
from ..cycles import prices
from . import early, drive, front

HERE = drive.HERE
Z = float(norm.isf(0.01 / 400))


def matrices(mesh):
    a, b = mesh.pair.T
    A = prices.kick_matrix(mesh)
    A.data = np.sign(A.data).astype(np.int64)
    B = csr_matrix(
        (
            np.tile([1, -1], len(a)),
            (mesh.pair.ravel(), np.repeat(np.arange(len(a)), 2)),
        ),
        shape=(mesh.n, len(a)),
    )
    if (B @ A).nnz:
        raise ValueError("ring is open")
    return A, B


def masks(mesh, current, steps, A):
    assert current.shape == (32, len(mesh.pair))
    moved = np.unique(mesh.pair[np.any(current != 0, axis=0)])
    busy = np.isin(mesh.pair, moved).any(1)
    incidence = abs(A.T)
    far = incidence @ (steps < 12).astype(int) == 0
    quiet = far & (incidence @ busy.astype(int) == 0)
    return dict(far=far, quiet=quiet)


def weights(A, B, mask, d):
    raw = np.rint(1024 * (A.T @ d.T)).astype(np.int64)
    raw[~mask] = 0
    if np.max(np.abs(raw)) >= 2**24:
        raise ValueError("unexpected overflow risk")
    w = A @ (len(d) * raw - raw.sum(axis=1, keepdims=True))
    if np.any(w.sum(axis=1)) or np.any(B @ w):
        raise ValueError("offset or potential failed to cancel")
    return np.ascontiguousarray(w.T, dtype="<i8")


def assess(w, y, p, q):
    total = sum(int(x) ** 2 for x in w.ravel())
    h = sha256(w.tobytes()).hexdigest()
    if not total:
        return dict(digest=h, squares=0)
    m = float(np.sum(w * y))
    se = float(np.sqrt(3.0 * total))
    record = float(np.sum(w * p))
    other = float(np.sum(w * q))
    a = (m - record) / se
    b = (m - other) / se
    return dict(
        digest=h,
        squares=total,
        contrast=m,
        se=se,
        expected=record,
        alternative=other,
        full_z=a,
        other_z=b,
        detected=abs(a) <= Z and b > Z and record > other,
        signal_floor=float(3 * max(0, abs(m) / se - Z) ** 2),
    )


def measurement(root, receiver):
    src, row, ad, y = early.read(root, receiver)
    t = row["label"]
    g, c, f, e = src
    options = {
        name: v for name, v in early.controls(src, row).items() if name in early.MODELS
    }
    forecasts = drive.forecasts(src, receiver != 0, t, t + 64, drives=options)
    mesh = reader.layout(g)
    A, B = matrices(mesh)
    # Labels t+32...t+63 are immediately before the scored opening means.
    groups = masks(mesh, f[t + 31 : t + 63], ad[1], A)
    electric = {key: pair[0][32:] for key, pair in forecasts.items()}
    p = electric["recorded"]
    results = {}
    for key, mask in groups.items():
        values = {}
        for name in early.MODELS:
            q = np.zeros_like(p) if name == "recorded" else electric[name]
            w = weights(A, B, mask, p - q)
            values["zero" if name == "recorded" else name] = assess(w, y[0][32:], p, q)
        results[key] = dict(
            corners=int(mask.sum()),
            edges=int(np.count_nonzero(abs(A) @ mask.astype(int))),
            mask=sha256(mask.tobytes()).hexdigest(),
            tests=values,
        )
    return row, results, electric


def one(root):
    row, a, u = measurement(root, 0)
    meta, b, v = measurement(root, 1279)
    assert row == meta
    gap = {
        key: float(np.linalg.norm((u[key] - v[key]).ravel()) / np.sqrt(3)) for key in u
    }
    for group in a:
        assert a[group]["mask"] == b[group]["mask"]
        keep = []
        for key, test in a[group]["tests"].items():
            other = b[group]["tests"][key]
            if (
                max(gap.values()) < 0.1
                and test.get("detected")
                and other.get("detected")
            ):
                keep.append(key)
        a[group]["detected"] = keep
    return dict(
        manifest=row["manifest"],
        label=row["label"],
        edge=row["edge"],
        gap=gap,
        native=a,
        independent=b,
    )


def run(*roots):
    with ProcessPoolExecutor(2) as pool:
        data = dict(zip((*front.SEEDS, "1130007"), pool.map(one, roots), strict=True))
    meta = json.loads((HERE / "early.json").read_bytes())["histories"]
    meta["1130007"] = json.loads((HERE / "fresh.json").read_bytes())
    for key, value in data.items():
        assert all(value[k] == meta[key][k] for k in ("manifest", "label", "edge"))
    return dict(
        plan=sha256((HERE / "BALANCE_PLAN.md").read_bytes()).hexdigest(),
        threshold=float(Z),
        histories=data,
    )


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
