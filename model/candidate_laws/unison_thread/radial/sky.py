"""Compare the unique vacancy and the positive population with later meters."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import sph_harm_y

from ...chime import sphere
from ...unison.round_screen.geometry import chart
from ...unison_loom.reader import layout
from .. import run, window
from .project import KEYS, HERE


def directions(info, other=False):
    faces = np.asarray(info["faces"])
    n = chart(faces).xyz[faces].sum(axis=1)
    n /= np.linalg.norm(n, axis=1, keepdims=True)
    x, y, z = n.T
    if other:
        a, b = np.arccos(z), np.arctan2(y, x)

        def real(degree, order):
            ylm = sph_harm_y(degree, order, a, b)
            return (
                (-1) ** order
                * ylm
                * np.sqrt((8 if order else 4) * np.pi / (2 * degree + 1))
            )

        a1 = real(1, 1)
        a2, b2 = real(2, 1), real(2, 2)
        return np.column_stack(
            (
                a1.real,
                a1.imag,
                real(1, 0).real,
                b2.imag,
                a2.imag,
                a2.real,
                b2.real,
                real(2, 0).real,
            )
        )
    u = np.sqrt(3)
    return np.column_stack(
        (
            n,
            u * x * y,
            u * y * z,
            u * x * z,
            u * (x * x - y * y) / 2,
            (3 * z * z - 1) / 2,
        )
    )


def source(info):
    # cuts 1..T-1 are read on openings 2..T
    T, n = info["passes"], len(info["faces"])
    words = sphere._codes(info).reshape(n, T, 3).transpose(1, 0, 2)
    q = (words[:-1, :, -1] // 3 % 3).astype(np.int8) - 1
    keep = np.flatnonzero((q < 0).sum(axis=1) == 1)
    if not len(keep) or not np.array_equal(keep, np.arange(keep[0], T - 1)):
        raise ValueError("missing final stint")
    return keep, q[keep], words


def follow(word, partners, first, targets):
    """Follow every within-write comparison of the single vacancy."""
    at = int(targets[0])
    path = []
    for t, goal in enumerate(targets[1:], first + 1):
        slot = 0
        while slot < 3:
            c = int(word[t, at, slot])
            j = int(partners[t, at, slot])
            (back,) = np.flatnonzero(partners[t, j] == at)
            other = int(word[t, j, back])
            if (
                c // 27 != 0
                or c // 9 % 3 != 1
                or c not in (10, 12)
                or other != (30 if c == 10 else 28)
            ):
                raise ValueError(("unmatched vacancy", c, other))
            path.append((t + 1, at, j, slot, int(back), c))
            if c == 12:
                at, slot = j, int(back)
            slot += 1
        if at != goal:
            raise ValueError("lost vacancy")
    return np.asarray(path, dtype="<i4")


def meter(info, tape, check):
    keep, q, words = source(info)
    path = follow(words, tape["lab"], int(keep[0]), q.argmin(axis=1))
    z = directions(info, check)
    if check:
        # Reconstruct the physical edge addresses from its two corner labels.
        shared = {}
        for i, f in enumerate(info["faces"]):
            for j in range(3):
                shared.setdefault(tuple(sorted((f[j - 1], f[j]))), []).append(i)
        a, b = np.asarray([shared[k] for k in sorted(shared)]).T

        def measure(t):
            vals = (tape["lo"][t + 1] + tape["hi"][t + 1]) / 2
            return (
                np.bincount(a, vals, minlength=len(z))
                - np.bincount(b, vals, minlength=len(z))
            ) @ z

        obs = np.stack([measure(t) for t in keep])
    else:
        a, b = layout(info).pair.T
        obs = ((tape["lo"][keep + 1] + tape["hi"][keep + 1]) / 2) @ (z[a] - z[b])
    return obs, path


def export(root, dest):
    key = KEYS[root.name]
    copies = []
    for who in (0, 1279):
        info, tape, _, seals = run.receive(key, who, root)
        if "seed" in info or seals[0]["active_sha256"] != seals[1]["active_sha256"]:
            raise ValueError("wrong delivery")
        copies.append(meter(info, tape, who == 1279))
        del tape
    (x, path), (y, other) = copies
    np.testing.assert_array_equal(path, other)
    deviation = float(abs(x - y).max())
    if deviation > 1e-8:
        raise ValueError(("inconsistent sky", deviation))
    dest.mkdir(parents=True, exist_ok=True)
    name = root.name + "_sky"
    f = dest / (name + ".npz")
    np.savez_compressed(f, home0=x, home1279=y, path=path)
    meta = dict(
        key=key,
        manifest=run.booking.digest(root / "manifest.json"),
        plan=run.booking.digest(HERE / "LIGHT_PLAN.md"),
        seals=seals,
        file=run.booking.digest(f),
        difference=deviation,
        path=sha256(path.tobytes()).hexdigest(),
    )
    (dest / (name + ".json")).write_text(json.dumps(meta, indent=1) + "\n")
    print(key, x.shape, path.shape, deviation, flush=True)


def read(panel):
    base = HERE / "observed" / (panel + "_sky")
    meta = json.loads(base.with_suffix(".json").read_bytes())
    if panel == "phase":
        root = run.HERE / "phase"
        info = run.receive(meta["key"], 0, root)[0]
    else:
        root = window.VIEW
        info = window.read()[0]
    f = base.with_suffix(".npz")
    pin = root / "manifest.json"
    if (
        meta["manifest"] != run.booking.digest(pin)
        or meta["plan"] != run.booking.digest(HERE / "LIGHT_PLAN.md")
        or meta["key"] != KEYS[panel]
        or meta["file"] != run.booking.digest(f)
        or meta["seals"] != json.loads(pin.read_bytes())["cases"][meta["key"]]["seals"]
    ):
        raise ValueError("archive binding")
    with np.load(f) as d:
        path = d["path"]
        obs = d["home0"]
        np.testing.assert_allclose(obs, d["home1279"], atol=1e-8, rtol=0)
    if meta["path"] != sha256(path.tobytes()).hexdigest():
        raise ValueError("unexpected motions")
    return info, obs, path


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("dest", type=Path)
    args = parser.parse_args()
    export(args.root, args.dest)
