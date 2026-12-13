"""One analyser for two stopping counts, leaving one end contact unresolved."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import centre, coincidence as c, fragment_shape as f
from ..row_13 import escape as e

TRAIN = (52, 64)
HELD = (56, 60)
UNIT = f.UNIT


def layouts(data, side):
    w, stride, codes, _ = data
    # Exactly one member of the last pair is occupied. Its label is known
    # but its address and the last electric write are still coherent.
    i = np.flatnonzero((w[:, 10] == 4 + side) & (w[:, 11] == 0))
    j = codes.searchsorted(codes[i] + (4 + side) * (stride[11] - stride[10]))
    assert len(i) == 2520
    np.testing.assert_array_equal(w[i, :10], w[j, :10])
    np.testing.assert_array_equal(w[i, 10:], w[j, 11:9:-1])
    return np.column_stack((i, j))


def scores(words):
    x = np.nonzero(words[:, :10])[1].reshape(-1, 9)
    q = np.asarray(e.m.Q)[words[np.arange(len(words))[:, None], x]] / 3
    live = q != 0
    mean = x.mean(1)
    centres = dict(
        mean=mean,
        median=x[:, 4],
        midpoint=(x[:, 0] + x[:, -1]) / 2,
        charged=(x * live).sum(1) / live.sum(1),
    )
    g = dict(pass_rate=np.ones(len(x)))
    for name, a in centres.items():
        g[name] = (q * (x - a[:, None]) ** 2).sum(1)
    dx = x - mean[:, None]
    g["cosine"] = (q * np.cos(np.pi * dx / 6)).sum(1)
    for r in (1, 2, 3, 4):
        g[f"enclosed{r}"] = (q * (abs(dx) <= r)).sum(1)
    triple = ((q > 0).reshape(-1, 3, 3).sum(2) == 2).all(1)
    return g, triple


def detector(rows, line, opposing):
    """Six opposing rays, plus both endpoint versions of the fragment control."""
    B = np.zeros((len(rows), 10, 8), complex)
    B[:, :, :6] = opposing[rows].reshape(-1, 10, 6)
    B[:, :5, 6] = line[rows[:, 0]]
    B[:, 5:, 7] = line[rows[:, 1]]
    u, s, _ = np.linalg.svd(B)
    R = u[:, :, 8:].conj().transpose(0, 2, 1)
    assert s.min() > 0.00016 and np.linalg.norm((R @ B).ravel()) < 1e-12
    return R, float(s.min())


def records(z, weights):
    gram = (z.conj().transpose(0, 2, 1) @ z).reshape(-1, 36)
    return {name: f.measure((g @ gram).reshape(6, 6)) for name, g in weights.items()}


def fragment_controls(data, chart):
    """Extend the single nuisance launch to four sweeps."""
    line, first, word = c.fragments(data, chart)
    x = first[:, :, 1:2].copy()
    turns = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in e.m.colour()]
    gates = [e.m.gate(k, data, turns) for k in range(11)]
    phase = np.exp(-1j * (data[3] ** 2).sum(1) / 108)[:, None, None]
    out = [first]
    for _ in range(2):
        for layer in chart["layers"]:
            x *= phase
            for k in layer:
                gates[k](x)
        out.append(x.copy())
    return line, np.concatenate(out, axis=2), word


def trial(data, side, flights, line, control):
    w = data[0]
    last = c.geometry(w)[0]
    rows = layouts(data, side)
    other = slice(3 - 3 * side, 6 - 3 * side)
    opposing = np.concatenate([flights[t][:, :, other] for t in TRAIN], axis=2)
    one = opposing[last == 4 + side]
    single_min = np.linalg.svd(one, compute_uv=False).min()
    assert len(one) == 16632 and single_min > 1e-8
    R, minimum = detector(rows, line, opposing)
    split = R @ control[rows].reshape(-1, 10, 4)
    # A direct determinant input on the final serviced link. It reaches
    # the aperture with certainty. Skipping the last rotation can pass.
    a = np.flatnonzero(
        (w[rows[:, 0], 5] == 1)
        & (w[rows[:, 0], 6] == 1)
        & ((w[rows[:, 0], :6] == 1).sum(1) == 3)
    )[0]
    ray = R[a, :, :5]
    normal = float(np.linalg.norm(ray @ line[rows[a, 0]]) ** 2)
    quiet = float(np.linalg.norm(ray @ e.projection()[1]) ** 2)
    assert normal < 1e-24 and quiet > 1e-5
    g, triple = scores(w[rows[:, 0]])
    rates = dict(pass_rate=g["pass_rate"])
    train = {}
    held = {}
    for t, v in flights.items():
        y = v[rows].reshape(-1, 10, 6)
        z = R @ y
        if t in TRAIN:
            copied = np.concatenate(
                (R[:, :, :5] @ y[:, :5], R[:, :, 5:] @ y[:, 5:]), axis=1
            )
            train[str(t)] = dict(
                full=records(z, g if side == 0 else rates),
                triples=records(z * triple[:, None, None], g if side == 0 else rates),
                copied=records(copied, rates)["pass_rate"],
                unfiltered=records(y, g if side == 0 else rates),
            )
        else:
            held[str(t)] = records(z, rates)["pass_rate"]
    return dict(
        single_min=float(single_min),
        paired_min=minimum,
        layouts=len(rows),
        encounter=dict(word=w[rows[a, 0]].tolist(), acted=normal, omitted=quiet),
        fragment=(abs(split) ** 2).sum((0, 1)).tolist(),
        train=train,
        held=held,
    )


def read(mounted=False):
    raw = Path(c.__file__).with_suffix(".json").read_bytes()
    prior = json.loads(raw)
    chart = e.m.route(12, mounted)
    manifest = e.m.source(mounted)[0]["manifest_sha256"]
    assert (
        all(prior[k] == val for k, val in chart.items())
        and manifest == prior["manifest"]
    )
    assert TRAIN == centre.STOPS
    data = e.m.sector(12)[0]
    flights = {t: v.copy() for t, _, v, *_ in e.stops(mounted, "release", TRAIN + HELD)}
    line, control, word = fragment_controls(data, chart)
    return dict(
        manifest=manifest,
        **chart,
        coincidence_sha256=sha256(raw).hexdigest(),
        unit=UNIT,
        fragment=word,
        tags={
            name: trial(data, side, flights, line, control)
            for side, name in enumerate(("N", "P"))
        },
    )


if __name__ == "__main__":
    e.cli(read, __file__)
