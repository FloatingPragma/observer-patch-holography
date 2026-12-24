"""Measure paired angular response from a full verified Thread delivery."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

from ...chime import sphere
from ...unison_loom import reader
from .. import run

HERE = Path(__file__).parent
CUTS = [1.5, 2.5, 4.5, 8.5, 16.5]
KEYS = {"phase": "L3-1503001", "confirm": "L3-1513001"}


def frame(info, check=False):
    n = len(info["faces"])
    if check:
        # Triangles sharing two vertex labels give an independent adjacency.
        faces = np.asarray(info["faces"])
        sites = np.zeros((n, 1 + faces.max()), dtype=float)
        sites[np.arange(n)[:, None], faces] = 1
        lap = 3 * np.eye(n) - (sites @ sites.T == 2)
        pairs = np.array(
            sorted(
                (i, j) for i, row in enumerate(info["neighbors"]) for j in row if i < j
            )
        )
    else:
        pairs = reader.layout(info).pair
        lap = 3 * np.eye(n)
        lap[np.arange(n)[:, None], np.asarray(info["neighbors"])] = -1
    # The check receives meters in their delivered order, independent of the
    # sorted pair order used only to verify the adjacency.
    if check:
        assert (lap[tuple(pairs.T)] == -1).all()
        sides = {}
        for i, f in enumerate(info["faces"]):
            for j in range(3):
                sides.setdefault(tuple(sorted((f[j - 1], f[j]))), []).append(i)
        pairs = np.array([sides[k] for k in sorted(sides)])
    a, b = pairs.T
    assert len(a) * 2 == 3 * n and (a < b).all() and (lap[a, b] == -1).all()
    val, v = eigh(lap, driver="evd" if check else "evr")
    assert abs(val[0]) < 1e-10 and val[1] > 1e-6
    val = val[1:]
    v = v[:, 1:]
    error = max(abs(lap @ v - v * val).max(), abs(v.T @ v - np.eye(n - 1)).max())
    starts = np.r_[0, np.flatnonzero(np.diff(val) > 1e-9) + 1]
    dims = np.diff(np.r_[starts, n - 1])
    width = np.max(val[starts + dims - 1] - val[starts])
    if width >= 1e-10 or error >= 1e-9:
        raise ValueError("uncertain eigenspace")
    eig = np.add.reduceat(val, starts) / dims
    nu = np.sqrt(0.25 + 2 * eig / eig[0]) - 0.5
    group = np.repeat(np.arange(len(eig)), dims)
    meta = dict(
        n=n,
        lambda1=float(eig[0]),
        width=float(width),
        eigen_error=float(error),
        singletons=int((dims == 1).sum()),
        dimensions=dims.tolist(),
        degrees=nu.tolist(),
    )
    return v, val, pairs, group, starts, dims, nu, meta


def predictors(info, check=False):
    v, val, pairs, g, starts, dims, nu, meta = frame(info, check)
    words = sphere._codes(info)
    t = info["passes"] - 1
    q = words[:, 2 : 3 * t : 3].T // 3 % 3
    assert q.shape == (t, len(v))
    delta = q.astype(float) - np.asarray(info["initial_loads"])
    if not (delta.sum(axis=1) == 0).all():
        raise ValueError("changed total load")
    p = (delta @ v) / np.sqrt(val)
    m = t // 2
    d = p[:m] - p[-m:]
    s = p[:m] + p[-m:]
    if check:
        r = np.zeros_like(d)
        for k, (j, n) in enumerate(zip(starts, dims, strict=True)):
            if n == 1:
                continue
            sl = slice(j, j + n)
            norm = np.linalg.norm(s[:, sl], axis=1)
            u = s[:, sl] / np.where(norm > 1e-10, norm, 1)[:, None]
            r[:, sl] = d[:, sl] - u * np.einsum("ij,ij->i", u, d[:, sl])[:, None]
    else:
        ss = np.add.reduceat(s * s, starts, axis=1)
        ds = np.add.reduceat(d * s, starts, axis=1)
        mult = np.divide(ds, ss, out=np.zeros_like(ss), where=ss > 1e-20)
        r = d - mult[:, g] * s
        r[:, dims[g] == 1] = 0
    power = np.add.reduceat(r * r, starts, axis=1)
    residual = max(
        abs(np.add.reduceat(r * s, starts, axis=1)).max(),
        abs(np.add.reduceat(r * d, starts, axis=1) - power).max(),
    )
    if residual > 1e-8:
        raise ValueError("projection drift")
    meta.update(pairs=m, cuts=t, projection_error=float(residual))
    return v, val, pairs, r, power, g, nu, meta


def measure(info, tape, check):
    v, val, pairs, r, power, g, nu, meta = predictors(info, check)
    a, b = pairs.T
    m = len(r)
    rows = np.arange(m)
    ends = rows + info["passes"] - 1 - m
    active = sha256()
    for k in ("lo", "hi"):
        active.update(np.ascontiguousarray(tape[k]).view("u1"))
    meta["openings"] = active.hexdigest()
    z = np.empty_like(r)
    # Current at close t is read on the opening of t+1, at tape index t.
    for start in range(0, m, 128):
        batch = slice(start, start + 128)
        if check:

            def divergence(i):
                x = (tape["lo"][i + 1] + tape["hi"][i + 1]) / 2
                return np.stack(
                    [
                        np.bincount(a, h, minlength=len(v))
                        - np.bincount(b, h, minlength=len(v))
                        for h in x
                    ]
                )

            z[batch] = (
                (divergence(rows[batch]) - divergence(ends[batch])) @ v
            ) / np.sqrt(val)
        else:
            y = (
                sum(
                    tape[k][rows[batch] + 1] - tape[k][ends[batch] + 1]
                    for k in ("lo", "hi")
                )
                / 2
            )
            z[batch] = y @ ((v[a] - v[b]) / np.sqrt(val))
    band = np.searchsorted(CUTS, nu)
    return np.stack(
        [(r[:, band[g] == k] * z[:, band[g] == k]).sum(axis=1) for k in range(6)],
        axis=1,
    ), meta


def export(root, dest):
    key = KEYS[root.name]
    records = []
    for i, who in enumerate([0, 1279]):
        info, tape, _, seals = run.receive(key, who, root)
        if (
            "seed" in info
            or len(info["faces"]) != 1280
            or seals[0]["active_sha256"] != seals[1]["active_sha256"]
        ):
            raise ValueError("receiver information")
        data, meta = measure(info, tape, bool(i))
        del tape
        records.append((data, meta))
    (x, left), (y, right) = records
    if (
        left["openings"] != right["openings"]
        or left["dimensions"] != right["dimensions"]
    ):
        raise ValueError("copies or modes disagree")
    deviation = float(abs(x - y).max())
    if deviation > 1e-7:
        raise ValueError(("different projected reports", deviation))
    dest.mkdir(parents=True, exist_ok=True)
    path = dest / (root.name + ".npz")
    np.savez_compressed(path, home0=x, home1279=y)
    meta = dict(
        key=key,
        manifest=run.booking.digest(root / "manifest.json"),
        plan=run.booking.digest(HERE / "PLAN.md"),
        seals=seals,
        file=run.booking.digest(path),
        difference=deviation,
        copies=[
            {
                k: d[k]
                for k in (
                    "openings",
                    "projection_error",
                    "eigen_error",
                    "width",
                    "lambda1",
                    "cuts",
                    "pairs",
                    "singletons",
                )
            }
            for d in (left, right)
        ],
    )
    (dest / (root.name + ".json")).write_text(json.dumps(meta, indent=1) + "\n")
    print(key, meta["copies"][0], deviation, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("dest", type=Path)
    args = parser.parse_args()
    export(args.root, args.dest)
