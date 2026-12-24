"""Cross two pulses on one sphere and change one repair in a separate pair of disks."""

import json
from fractions import Fraction as Q
import numpy as np

from ..hinge import law
from ..hinge.packet_clock.field import unfold
from ..hinge.packet_clock.propagation import toggle
from ..hinge.screen import Screen
from ..hinge_corners.kernel import contacts
from ..hinge_corners.read import decode
from .clocks import CENTRES, arrivals, opening
from .remote import TURNS


def setup(s, pilot, residue):
    op, _, _ = opening(s, pilot, None, residue, turns=TURNS)
    layout = []
    for j, (centre, turn) in enumerate(zip(CENTRES, TURNS, strict=True)):
        chart = unfold(s, centre, 4, origin=(0, 0, 0, turn))
        locate = {v[:3]: h for h, v in chart.items()}
        for k, settings in ((-2, (1, 3, 5)), (2, (2, 3))):
            if j in settings:
                op = toggle(s, op, locate[k, 0, 0], range(3))
        if j >= 4:
            op = toggle(s, op, centre, (2 - turn) % 3)
        labels = sorted(v[:3] for v in chart.values() if v[4] <= 3)
        sites = [locate[v] for v in labels]
        layout.append((sites, [chart[h][3] for h in sites]))
    return op, labels, layout


def read(inputs, replies):
    aligned = np.sign(replies[0]) * replies
    dx = inputs[0] - inputs[0, :, :, :1]
    dy = aligned[1] - aligned[1, :, :, :1]
    if not dx.any():
        raise ValueError("Gain not determined")
    index = next(zip(*np.nonzero(dx)))
    gain, rem = divmod(-dy[index], dx[index])
    if gain <= 0 or rem or (dy + gain * dx).any():
        raise ValueError("Inconsistent returns")
    counts = decode(2 * aligned[:1], 2 * gain)[0].sum(axis=1)
    means = decode(aligned[1:] + gain * inputs[:-1], 2 * gain)
    return int(gain), counts, means


def compare(labels, readings):
    gains, counts, means = zip(*readings, strict=True)
    if len(set(gains)) != 1:
        raise ValueError("Gain mismatch")
    gain = gains[0]
    nil, a, b, both, changed, probe = means
    if np.any(a + b - nil != both):
        raise ValueError("Pulses change transfer")
    first, second, altered = a - nil, b - nil, probe - changed

    def square(y):
        return y.sum(axis=2) ** 2

    intensity = square(both) - square(a) - square(b) + square(nil)
    product = 2 * first.sum(axis=2) * second.sum(axis=2)
    if not np.array_equal(product, intensity):
        raise ValueError("Unexpected intensity")
    panels = []
    for key, time in [((0, 0, 0), 4), ((1, 0, 0), 6)]:
        j = labels.index(key)
        if first[: time - 1, j].any() or altered[: time - 1, j].any():
            raise ValueError("Unexpected early signal")
        x, y = first[time - 1, j], altered[time - 1, j]
        if not x.any():
            raise ValueError("No reference pulse")
        k = np.flatnonzero(x)[0]
        ratio = Q(int(y[k]), int(x[k]))
        if (ratio * x != y).any():
            raise ValueError("Different pulse shape")
        panels.append(
            dict(
                at=list(key),
                time=time,
                counts=[int(v[j]) for v in counts],
                pulse=[str(Q(int(z), gain**time)) for z in x],
                ratio=str(ratio),
            )
        )
    centre = labels.index((0, 0, 0))
    if second[:3, centre].any() or not intensity[3, centre]:
        raise ValueError("Missing simultaneous crossing")
    return dict(
        triples=intensity.size,
        interference=int(np.count_nonzero(intensity)),
        centre=str(Q(int(intensity[3, centre]), gain**8)),
        panels=panels,
    )


def run(seed, control=False):
    s = Screen(5)
    digest = []
    (pilot,) = arrivals(s, law.opening(s, seed), 1, control, digest)
    op, labels, layout = setup(s, pilot, seed - 14130260)
    links = contacts(s, False)
    books = []
    picks = []
    for sites, turns in layout:
        slots = (np.arange(3)[None, :] - np.array(turns)[:, None]) % 3
        pick = np.array(sites)[:, None, None], slots[:, :, None], np.arange(3)
        picks.append((pick, tuple(v[pick] for v in links)))
        books.append([])
    for b in arrivals(s, op, 15, control, digest):
        for book, (local, peer) in zip(books, picks, strict=True):
            book.append([b[local], b[peer]])
    readings = [read(*np.stack(book, axis=1)) for book in books]
    return dict(
        seed=seed,
        control=control,
        pilot=digest[0],
        sha256=digest[1],
        **compare(labels, readings)
    )


if __name__ == "__main__":
    import sys

    print(json.dumps(run(int(sys.argv[1]), "--control" in sys.argv), indent=2))
