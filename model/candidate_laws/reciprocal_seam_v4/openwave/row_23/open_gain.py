"""Coherent release times, unrestricted earlier contacts, a matched last transfer."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..threshold_readout import matched_return as m

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**12
LENGTH = 985
BINS = (0, -1, -2, -4, 2)
CHANNELS = (5, 1)  # previous companion was a lower, or positive colour


def record(a):
    return np.rint(np.asarray(a) * UNIT).astype(int).tolist()


def channels(words, *, incoming):
    i, j = (8, 9) if incoming else (9, 8)
    return [(words[:, i] == 4) & (words[:, j] == c) for c in CHANNELS]


def rates(branches, tags):
    """Rows per output tag. Both quadratures have denominator four."""
    b, *tests = branches
    vectors = [b]
    for v in tests:
        vectors.extend([v, (b + v) / 2, (b - 1j * v) / 2])
    return np.stack([[np.sum(abs(v[t]) ** 2, axis=0) for v in vectors] for t in tags])


def history(g, words, x, lam, native, size=LENGTH, bins=BINS):
    """Accumulate the bright release arm and an independently labelled control."""
    a, b, _, d = [g.layer(j) for j in m.s.LAYERS]
    tags = channels(words, incoming=True)
    freq = np.array(bins) * (2 * np.pi / size)
    t = np.arange(size)[:, None]
    weights = np.exp(1j * t * freq) / lam**t / size
    marked = np.zeros(2)
    y = np.zeros((x.size, len(bins)), complex)
    for w in weights:
        pre = b @ (a @ x)
        y += pre[:, None] * w
        # Copy the release index, then ignore it. Orthogonal alternatives.
        marked += np.array([np.sum(abs(pre[t]) ** 2) for t in tags]) / size**2
        x = d @ (native @ pre)
    assert abs(np.linalg.norm(x) - 1) < 1e-9
    return y, marked


def read():
    raw = Path(m.c.h.m.__file__).with_suffix(".json").read_bytes()
    chart, _, (_, q) = m.c.inputs(False)
    g = m.s.Guide()
    words = np.repeat(g.data[0], 5, axis=0)
    _, gates = m.visits(g)
    tags = channels(words, incoming=False)
    # Independent sharp calibrations immediately before C on fresh copies.
    picks = [np.flatnonzero(t)[0] for t in channels(words, incoming=True)]
    rays = np.zeros((len(words), 2), complex)
    rays[picks, [0, 1]] = 1
    cal = rates([v @ rays for v in gates[:2]], tags).sum(0).T
    mask, held = m.c.sweep(g, 5)
    x = np.zeros(len(words), complex)
    x[mask], lam = m.c.line(held, q)
    y, marked = history(g, words, x, lam, gates[1])
    # Final pre-C answer '9 is not upper'. No distinction of the two inputs.
    y[words[:, 9] == 4] = 0
    d = g.layer(m.s.LAYERS[-1])
    panel = rates([d @ (gate @ y) for gate in gates], tags)
    return dict(
        **chart,
        nine_meter_sha256=sha256(raw).hexdigest(),
        unit=UNIT,
        release_times=LENGTH,
        bins=list(BINS),
        tags_at_8=list(CHANNELS),
        columns=[
            "booked",
            "native",
            "plus",
            "minus_i",
            "changed",
            "changed_plus",
            "changed_minus_i",
        ],
        calibrated=record(cal),
        marked_booked=record(marked),
        per_bin=record(panel.transpose(2, 0, 1)),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
