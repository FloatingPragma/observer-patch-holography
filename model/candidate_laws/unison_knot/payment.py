"""Check the opposite traveller and the phase-paired comparison at fixed work."""

import json
from math import exp, sqrt
import numpy as np

from ..unison_relay import trace
from ..unison_reply import front, packet
from . import cross, cross_read, predict


def passage(arm):
    """Two unmeasured carriers at the second 2–3 crossing, before reset.

    Trace columns including their phases using the unflipped preparation.
    The reversal at 8 multiplies its doublet column by -1 throughout.
    """
    i, t, h = arm
    field = front.field
    mesh = field.layout(i)
    edges = {tuple(edge): e for e, edge in enumerate(mesh.pair)}
    gains = cross_read.gains(arm)
    paths = {8: [8], 15: [15]}
    columns = {tag: np.eye(5, dtype=complex)[:, [0, 3]] for tag in paths}
    for k, lab in enumerate(t["lab"]):
        for tag in paths:
            columns[tag] = trace._clock() @ columns[tag]
        turns = field.pulses(
            predict.ports.H[mesh.port], (t["lo"][k] - t["hi"][k]) / sqrt(12)
        )
        if k == 0:
            links = turns
        for a, b in front._contacts(lab):
            e = edges[a, b]
            crossing = k == 1 and (a, b) == (2, 3)
            if crossing:
                if [paths[x][-1] for x in (15, 8)] != [2, 3]:
                    raise ValueError("wrong crossing")
                before = columns.copy()
            for tag, route in paths.items():
                site = route[-1]
                if site in (a, b):

                    def oriented(matrix):
                        return matrix[e] if site == a else matrix[e].conj().T

                    columns[tag] = oriented(turns) @ columns[tag]
                    if gains[k, e]:
                        columns[tag] = oriented(links) @ columns[tag]
                        route.append(a + b - site)
            if crossing:
                after = columns.copy()
        for p in paths.values():
            if abs(h[k, p[-1]]) != k:
                raise ValueError("early or missing sign")
        if k == 0:
            _, force = field.loops_and_gradient(mesh, links)
            links = links @ field.drift(
                gains[0, :, None, None] * field.Y - field.H * force
            )
    if paths != {8: [8, 3, 2, 9], 15: [15, 5, 1, 2, 3]}:
        raise ValueError("path changed")
    return before, after, columns[8]


def check_pair(original, reverse, q, cal, reference):
    i, t, h = original
    j, s, g = reverse
    if (
        i != j
        or t.keys() != s.keys()
        or any(not np.array_equal(t[key], s[key]) for key in t)
    ):
        raise ValueError("words, settings or meter mismatch")
    if np.any(h[0] != g[0]) or np.any(np.delete(h[1] != g[1], 9)):
        raise ValueError("another active sign changed")
    # Also checks both sides of every seam, the sole sign interaction
    # on 6–15, the prior gains and the fixed setting at 12 and 3.
    work, *_ = cross_read.compare(original, q, cal)
    word = front._words(i)[1, 2, list(t["lab"][1, 2]).index(3)]
    if word != 22 or not np.allclose(
        t["view"][1, 9], predict.native(9), rtol=0, atol=1e-12
    ):
        raise ValueError("transfer or analyser")
    before, after, end = passage(original)
    for tag in (8, 15):
        np.testing.assert_allclose(before[tag], reference[0][tag], rtol=0, atol=2e-12)
        phase = np.exp(1j * q * np.array([1 / 9, -1 / 6]) * (1 if tag == 15 else -1))
        np.testing.assert_allclose(
            after[tag], reference[1][tag] * phase, rtol=0, atol=2e-12
        )
    predictions = []
    for r, arm in enumerate((original, reverse)):
        p = trace.probabilities(arm, 2 * r, origin=8)[1, 9]
        v = end @ np.array([1, (-1) ** r]) / sqrt(2)
        if abs(p - abs(np.vdot(t["view"][1, 9], v)) ** 2) > 1e-12:
            raise ValueError("wrong hand")
        predictions.append(float(p))
    return [int(h[1, 9] > 0), int(g[1, 9] > 0)], predictions, work


def estimate(x):
    return dict(mean=float(np.mean(x)), se=float(np.std(x, ddof=1) / sqrt(len(x))))


def report():
    cal = cross_read.prepare()
    reference = passage(cal[2])
    ordinary = ((q, k, u, a) for q, k, u, a in cross.load() if q and u is None)
    readings = {-1: [], 1: []}
    expected = {}
    for row, other in zip(ordinary, cross.load(reverse=True), strict=True):
        q, k, u, arm = row
        if row[:3] != other[:3] or len(readings[q]) != k:
            raise ValueError("unpaired")
        signs, targets, work = check_pair(arm, other[3], q, cal, reference)
        np.testing.assert_allclose(
            targets, expected.setdefault(q, targets), atol=2e-12, rtol=0
        )
        readings[q].append((*signs, work))
    results = {}
    for q, observations in readings.items():
        a, b, work = np.array(observations).T
        if len(a) != cross.N:
            raise ValueError("incomplete group")
        # Conditional diagnostic, given the already recorded nominal signs.
        # Same uniform on each pair, both predictions increase on reversal.
        zero, pi = expected[q]
        if not (0 <= zero < pi <= 1):
            raise ValueError("threshold order")
        p = (pi - zero) / (1 - zero)
        minus = int(cross.N - a.sum())
        results[q] = dict(
            conditional=dict(
                negative=minus,
                mean_flips=minus * p,
                sd_flips=sqrt(minus * p * (1 - p)),
                plus_to_minus=int(np.sum(a > b)),
            ),
            positive=[int(a.sum()), int(b.sum())],
            changed=int(np.sum(a != b)),
            p=expected[q],
            flip=estimate(b - a),
            average=estimate((a + b) / 2),
            work=estimate(work),
        )

    def contrast(label):
        x, y = (results[q][label] for q in (1, -1))
        return dict(
            mean=(x["mean"] - y["mean"]) / 2, se=sqrt(x["se"] ** 2 + y["se"] ** 2) / 2
        )

    score = contrast("flip")
    score.update(
        target=sum(q * (p[1] - p[0]) for q, p in expected.items()) / 2,
        upper_tail=exp(-cross.N * max(0, score["mean"]) ** 2),
    )
    return dict(
        paired=cross.N * 2,
        receipts=[packet.digest(book) for book in (cross.BOOK, cross.PAIR_BOOK)],
        groups=results,
        flip=score,
        averaged=contrast("average"),
        work=contrast("work"),
    )


if __name__ == "__main__":
    print(json.dumps(report(), allow_nan=False, indent=1))
