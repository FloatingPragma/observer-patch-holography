"""Test first moves at matched outlets in ordinary settled Shuttle histories."""

from hashlib import sha256
from pathlib import Path
import json
import sys

import numpy as np
from scipy.special import logsumexp
from scipy.stats import norm

from ...chime import sphere
from ...unison_loom import reader
from ..cycles import prices
from ..transit import surveys
from .read import HERE, SEEDS

KEYS = (
    "t",
    "i",
    "q",
    "a",
    "b",
    "f",
    "J",
    "actual",
    "winner",
    "y",
    "past",
    "kick",
    "gradient",
    "next",
    "close",
)
BET = 2.0 ** -np.arange(1, 11)
NTEST = 160
ALPHA = 0.01 / NTEST


def extract(info, tape):
    T = info["passes"]
    mesh = reader.layout(info)
    p, q = mesh.pair.T
    word = sphere._codes(info).reshape(mesh.n, T, 3).transpose(1, 0, 2)
    after = (word[:, :, -1] // 3 % 3).astype(np.int8) - 1
    assert np.array_equal(after[:-1] + 1, word[1:, :, 0] // 27)
    assert np.all(np.abs(after[:-1]).sum(1) > 0) and not after[-1].any()
    # D and its three incident sides in increasing reported edge order.
    E = len(p)
    D = np.zeros((mesh.n, E), dtype=np.int8)
    D[p, np.arange(E)] = 1
    D[q, np.arange(E)] = -1
    spokes = np.nonzero(D)[1].reshape(mesh.n, 3)
    peers = np.asarray(info["neighbors"])
    active = after != 0
    near = active[:, peers].sum(2)
    t, i = np.nonzero(active & (near == 0) & np.all(near[:, peers] == 1, axis=2))
    t, i = t[t >= 1], i[t >= 1]
    assert np.all(t < T - 1)
    lab = tape["lab"]
    f = np.empty((T, E), np.int8)
    for first in range(0, T, 128):
        z = slice(first, first + 128)
        slot = (lab[z, p] == q[:, None]).argmax(2)
        w = word[z][np.arange(len(slot))[:, None], p, slot].astype(np.int16)
        f[z] = w // 3 % 3 - w // 27
    J = np.cumsum(f, axis=0, dtype=np.int32)
    candidates = spokes[i]
    orientation = D[i[:, None], candidates] * after[t, i, None]

    def oriented(data):
        return data[t[:, None], candidates] * orientation

    ft, net = oriented(f), oriented(J)
    aa, bb = np.triu_indices(3, k=1)
    ties = (ft[:, aa] == ft[:, bb]) & (net[:, aa] == net[:, bb])
    use = np.any(ties, axis=1)
    choice = ties[use].argmax(1)
    rows = np.arange(len(choice))
    t, i = t[use], i[use]
    charge = after[t, i]
    edges = candidates[use]
    pair_idx = np.column_stack((aa[choice], bb[choice]))
    pair = edges[rows[:, None], pair_idx]
    a, b = pair.T
    sign = charge[:, None] * D[i[:, None], pair]

    def project(x):
        return (x * sign) @ np.array([1.0, -1.0])

    def mean(at):
        return project(
            (tape["lo"][at[:, None], pair] + tape["hi"][at[:, None], pair]) / 2
        )

    def closing(at):
        return project(tape["close"][at[:, None], pair])

    B = prices.kick_matrix(mesh)
    z = (2 * tape["rate"][:, :, 1] - 3 * tape["rate"][:, :, 3]) / 5
    kick = -project((B @ z.T).T[t[:, None], pair])
    # Minimum-norm incidence gradient with the same accumulated divergence.
    d = D.astype(float)
    inverse = np.linalg.inv(d @ d.T + 1 / mesh.n)
    source = after + 1 - np.asarray(info["initial_loads"])
    potentials = source @ inverse
    gradient = project(
        potentials[t[:, None], p[pair]] - potentials[t[:, None], q[pair]]
    )
    np.testing.assert_allclose(
        3 * potentials - potentials[:, peers].sum(2), source, rtol=0, atol=1e-10
    )
    # The event and measured next opening are read only after pair selection.
    priorities = orientation[use] * tape["close"][t[:, None], edges] - 0.5
    best = priorities.argmax(1)
    picked = edges[rows, best]
    positive = priorities[rows, best] > 0
    j = lab[t + 1, i, 0]
    assert np.array_equal(p[picked] + q[picked], i + j)
    assert np.all(lab[t[positive] + 1, j[positive], 0] == i[positive])
    w = word[t + 1, i, 0]
    assert np.all(w[positive] // 9 % 3 == 1)
    winner = ((picked == a).astype(int) - (picked == b)) * positive
    actual = winner * (w // 3 % 3 == 1)
    return dict(
        t=t + 1,
        i=i,
        q=charge,
        a=a,
        b=b,
        f=ft[use][rows, aa[choice]],
        J=net[use][rows, aa[choice]],
        actual=actual,
        winner=winner,
        y=mean(t),
        past=closing(t - 1),
        kick=kick,
        gradient=gradient,
        next=mean(t + 1),
        close=closing(t),
    )


def digest(data):
    h = sha256()
    for name in KEYS:
        h.update(data[name].astype("<i4" if name in KEYS[:9] else "<f8").tobytes())
    return h.hexdigest()


def bet(trials, reverse):
    hits = int((trials > 0).sum())
    misses = int((trials < 0).sum())

    def e(a, b):
        return float(
            logsumexp(a * np.log1p(BET) + b * np.log1p(-BET)) - np.log(len(BET))
        )

    return dict(
        hit=hits,
        miss=misses,
        log_e=e(hits, misses),
        reverse=e(misses, hits) if reverse else None,
    )


def score(data):
    primary = (data["y"] + data["past"]) / 2
    readings = dict(
        combined=primary + data["kick"],
        incoming=data["y"],
        kick=data["kick"],
        average=primary,
    )
    out = {}
    for key, x in readings.items():
        direction = np.sign(x)
        results = {}
        for name, keep in (
            ("all", direction != 0),
            ("against", direction * data["gradient"] < -1e-8),
        ):
            trial = direction[keep]
            confirm = keep & (data["t"] % 2 == 0) & (data["actual"] != 0)
            meter = direction[confirm] * data["next"][confirm]
            results[name] = dict(
                n=int(keep.sum()),
                motion=bet(trial * data["actual"][keep], name == "all"),
                order=bet(trial * data["winner"][keep], name == "all"),
                meters=len(meter),
                meter_z=float(meter.sum() / np.sqrt(6 * len(meter)))
                if len(meter)
                else None,
            )
        out[key] = results
    return out


def run(out, roots):
    rows = {}
    pins = json.loads((HERE / "receipts.json").read_bytes())["histories"]
    for seed, root in zip(SEEDS, roots, strict=True):
        info, tape, manifest = surveys.open_survey(root, 0)
        assert pins[seed]["manifest"] == manifest
        data = extract(info, tape)
        rows[seed] = dict(manifest=manifest, digest=digest(data), scores=score(data))
        np.savez_compressed(out / (seed + "-exit.npz"), **data)
        print(seed, len(data["t"]), file=sys.stderr, flush=True)
        del info, tape
    return dict(
        plan=sha256((HERE / "EXIT_PLAN.md").read_bytes()).hexdigest(),
        log_cutoff=float(-np.log(ALPHA)),
        normal_cutoff=float(norm.isf(ALPHA / 2)),
        histories=rows,
    )


if __name__ == "__main__":
    print(
        json.dumps(
            run(Path(sys.argv[1]), map(Path, sys.argv[2:])), indent=1, allow_nan=False
        )
    )
