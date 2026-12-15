"""Read the four switches after the matched end pulse with replica contacts."""

from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path

import numpy as np

from . import free_pair_gap as lines, matched_receiver as m

OUT = Path(__file__).with_suffix(".json")
SCALE = 10**12
LAYERS = m.s.LAYERS[2:] + m.s.LAYERS[:3]
ANGLES = dict(blank=0, whole=np.pi / 2, plus=np.pi / 16, minus=-np.pi / 16)
X = np.array([[0, 1], [1, 0]])
Z = np.diag([1, -1])


def levels(delta, live):
    """Prices relative to the mean electric term. Columns low, high."""
    price = delta * Z + live * m.G * (np.eye(2) - X)
    if not delta:
        return np.array([0, 2 * live * m.G]), np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    return np.linalg.eigh(price)


def meter(d, entering):
    """Input index i,l. Output index j, old pair excitation count k.
    The last replica has the complementary outgoing level 1-j.
    """
    a, p = levels(d / 216, not entering)
    b, q = levels(d / 216, entering)
    overlap = q.T @ p
    v = np.zeros((2, 3, 2, 2))
    for i in range(2):
        for level in range(2):
            v[:, i + level, i, level] = overlap[:, i]
    # Total receiver price before minus that given by the three replicas.
    loss = (
        a.mean() + b.sum() - (2 * a[0] + np.arange(3) * (a[1] - a[0]) + b[::-1, None])
    )
    assert abs(loss).max() < 3
    # k=1 resolves the untouched final-level law at half weight. k=2
    # resolves the incoming high population at half weight.
    tally = (
        b[0]
        - a[0]
        + 2 * (b[1] - b[0]) * np.array([[0, 0, 0], [0, 1, 0]])
        - 2 * (a[1] - a[0]) * np.array([0, 0, 1])
    )
    assert abs(tally).max() < 4
    return p, v, loss, tally


def blocks(g, k, wave):
    """Sum the two-orientation alternatives, retaining every spectator."""
    swap, ix = g.gates[k]
    electric = np.rint(108 * g.d[:, k]).astype(int)
    diff = np.repeat(electric - electric[ix], 5)
    other = (swap @ wave.reshape(len(g.y), -1)).reshape(wave.shape)
    diff = np.repeat(diff, wave.shape[0] // len(g.y))
    for d in np.unique(abs(diff)):
        if d:
            positive = diff == d
            orientations = np.stack((wave[positive], other[positive]))
        else:
            # Equal cut squares. Represent the whole exchange by X, with
            # spectators retaining both orders, even for a fixed word.
            equal = diff == 0
            orientations = np.stack((wave[equal], other[equal])) / np.sqrt(2)
        yield int(d), np.einsum("irk,jrk->ijk", orientations, orientations.conj())


def read_bank(g, k, entering, wave, examples):
    """Two receiver preparations. No answer about the material is selected."""
    hit = np.zeros((2, 2, wave.shape[1]))
    total = np.zeros((2, wave.shape[1]))
    for d, x in blocks(g, k, wave):
        p, v, loss, tally = meter(d, entering)
        for h, sign in enumerate([1, -1]):
            amp = np.einsum("jkil,l,mi->jkm", v, [1, sign], p) / np.sqrt(2)
            rates = np.einsum("jkm,mnr,jkn->jkr", amp, x, amp).real
            assert rates.min() > -1e-13
            total[h] += rates.sum((0, 1))
            hit[h] += np.einsum("ijk,jkr->ir", 0.5 + np.stack((loss, tally)) / 8, rates)
            if examples is not None:
                examples.setdefault(str(d), []).append(rounding(rates[:, :, 0]))
    assert np.max(abs(total - 1)) < 1e-10
    return rounding(hit)


def rounding(v):
    return np.rint(SCALE * np.array(v)).astype(np.int64).tolist()


def trial(g, x, t, example):
    # Receiver orientation is a spectator from here on. Keep both outputs.
    z = x * np.repeat((g.data[0][:, -2:] == [5, 1]).all(axis=1), 5)[:, None]
    alpha = 1j * np.exp(-1j * t) * np.sin(t)
    wave = np.column_stack((x - alpha * z, alpha * (g.gates[8][0] @ z)))
    # Pair columns for each preparation as extra spectators.
    wave = wave.reshape(-1, x.shape[1])
    stops = []
    odd = []
    for step, (old, new) in enumerate(pairwise(LAYERS)):
        guide = wave.reshape(-1, 2, x.shape[1])
        guide = (g.layer(old) @ guide.reshape(len(g.y), -1)).reshape(guide.shape)
        wave = guide.reshape(-1, x.shape[1])
        records = {}
        checks = {}
        for k in old + new:
            exp = example if step == 0 and k == 8 else None
            records[str(k)] = read_bank(g, k, k in new, wave, exp)
            signs = (
                guide
                - (g.gates[k][0] @ guide.reshape(len(g.y), -1)).reshape(guide.shape)
            ) / 2
            checks[str(k)] = rounding((abs(signs) ** 2).sum((0, 1)))
        stops.append(records)
        odd.append(checks)
    return dict(stops=stops, odd=odd)


def panel(side, src):
    data, y = lines.lines(side, json.loads(src.read_bytes()))
    g = m.c.Positive(data)
    x = y.reshape(-1, 2) @ m.s.probes()
    for row in m.s.LAYERS[:2]:
        x = g.layer(row) @ x
    sample = {}
    result = {
        name: trial(g, x, t, sample if name == "whole" else None)
        for name, t in ANGLES.items()
    }
    return dict(controls=sample, **result)


def read():
    parent = Path(m.__file__).with_suffix(".json").read_bytes()
    d = json.loads(parent)
    assert all(d[k] == v for k, v in m.header().items())
    return dict(
        **lines.s.wiring(False),
        companion=d["companion"],
        unit=SCALE,
        matched_receiver_sha256=sha256(parent).hexdigest(),
        N=panel("N", lines.N_PHASE),
        P=panel("P", lines.P_PHASE),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
