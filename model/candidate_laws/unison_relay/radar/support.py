"""Conditional optical budgets from the archived, fully delivered bearing arms."""

import json
from math import sinh, sqrt

import numpy as np
from scipy.optimize import brentq
from scipy.spatial.distance import cdist
from scipy.special import ndtr
from scipy.stats import binom

from ...unison_reply import front, packet
from ..echo import clock
from ..exchange import bearing_runs as runs, chart

LAST = 25
TOL = 1e-9
EDGES = [e for e, s in runs.GRID if s == 1]
C = 1 / sqrt(5)
# Aperture certificate for a common location on edge 5. Each tuple gives
# the apex, the more heavily weighted end, the 3-write and 4-write targets.
WITNESS = ((0, 1, 10, 9), (0, 5, 24, 15), (9, 1, 13, 12), (9, 5, 23, 25))


def histories():
    """Audit all deliveries before selecting one copy per origin and write."""
    seals = json.loads(runs.BOOK.read_bytes())["cases"]
    signed = []
    trace = []
    trials = []
    writes = []
    faces = None
    for (key, n, j), (name, (i, t, h)) in zip(runs.cases(), runs.load(), strict=True):
        if name != key or len(h) <= LAST or i["stop_flags"][-1] != 0:
            raise ValueError("settlement")
        root = clock.commitment(i, t, h)
        if any(r["active_sha256"] != root for r in seals[key]["seals"]):
            raise ValueError("wrong delivery")
        writes.append(len(h))
        if faces is None:
            faces = np.array(i["faces"])
        np.testing.assert_array_equal(i["faces"], faces)
        mesh = front.field.layout(i)
        np.testing.assert_array_equal(mesh.pair, runs.PAIRS)
        e, s = runs.GRID[j]
        a, b = runs.PAIRS[e]
        q = 1 - 2 * (n % 2)
        opening = np.ones(20, int)
        opening[[a, b, 4, 14]] += [-s, s, q, -q]
        np.testing.assert_array_equal(i["initial_loads"], opening)
        gains = front._gains(mesh, front._words(i), t["lab"])
        expected = np.zeros((LAST, len(runs.PAIRS)), int)
        expected[0, e] = s
        np.testing.assert_array_equal(gains[:LAST], expected)
        if n == runs.N:
            if j != len(signed) or (e, s) != (EDGES[j // 2], 2 * (j % 2) - 1):
                raise ValueError("pairing")
            # Subsequent appointment orders may differ under feedback.
            if s < 0:
                minus = i, t
            else:
                np.testing.assert_array_equal(i["ballots"], minus[0]["ballots"])
                for channel in ("lo", "hi", "lab"):
                    np.testing.assert_array_equal(t[channel][0], minus[1][channel][0])
            trace.append(t["rate"][1:3, :, 1])
            signed.append(t["close"][:LAST])
        else:
            trials.append((EDGES.index(e), s, t["close"][:LAST]))
    provenance = dict(
        receipt=packet.digest(runs.BOOK),
        records=packet.digest(runs.DATA),
        settlements=len(writes),
        seals=20 * len(writes),
        active_writes=[min(writes), max(writes)],
        sweep=len(signed),
        trials=len(trials),
    )
    delta = np.array(trace[1::2]) - np.array(trace[::2])
    half = (np.array(signed[1::2]) - np.array(signed[::2])) / 2
    return provenance, faces, delta, half, trials


def recover(delta):
    _, _, lap = chart.fit(delta[:, 0], delta[:, 1])
    values, v = chart.directions(lap)
    np.testing.assert_allclose(
        values,
        [0] + [5 - sqrt(5)] * 3 + [6] * 5 + [5 + sqrt(5)] * 3,
        rtol=0,
        atol=TOL,
    )
    bands = [values[1:4].mean(), values[4:9].mean()]
    omega2 = (2 * np.arcsin(np.sqrt(np.array(bands) / 30))) ** 2
    speed = sqrt((omega2[1] - omega2[0]) / 4)
    # Use the exact round idealization only after measuring the Gram matrix.
    allowed = np.array([-1, -C, C, 1])
    g = v @ v.T
    exact = allowed[abs(g[:, :, None] - allowed).argmin(axis=2)]
    residual = float(abs(g - exact).max())
    if residual > TOL:
        raise ValueError("outside round calibration")
    return v, exact, speed, residual


def shortest(g, a, b):
    """Minimum unit chord between two closed round arcs or two home patches."""
    block = g[np.ix_(a, b)]
    if block.max() == 1:
        return 0.0
    positive = block > 0
    count = positive.sum()
    if count == 0 and block.max() == -C:
        return sqrt(2 + 2 * C)
    if count == 1:
        return sqrt(2 - 2 * C)
    # Remove apices having no positive pairing. The remaining block has
    # two positives in a row/column or three positives and one negative.
    reduced = block[np.ix_(positive.any(1), positive.any(0))]
    if sorted(reduced.ravel()) in ([C, C], [-C, C, C, C]):
        return sqrt(2 - 2 * C * sqrt(2 / (1 + C)))
    raise ValueError("unexpected patch")


def distances(faces, v, g):
    pair = np.array(runs.PAIRS)
    for face in faces:
        np.testing.assert_array_equal(g[np.ix_(face, face)], C + (1 - C) * np.eye(3))
    seams = [sorted(set(faces[a]).intersection(faces[b])) for a, b in pair]
    q = v[seams].sum(axis=1)
    q /= np.linalg.norm(q, axis=1)[:, None]

    def table(patches):
        return np.array([[shortest(g, a, b) for b in patches] for a in patches])

    homes = table(faces)
    return dict(
        midpoint=cdist(q, q),
        seam=table(seams),
        union=homes[pair[:, None, :, None], pair[None, :, None, :]].min((2, 3)),
    )


def first(response, tol=TOL):
    if not np.isfinite(response).all():
        raise ValueError("missing reading")
    hit = abs(response) > tol
    return np.where(hit.any(1), hit.argmax(1) + 1, 0)


def certificate(faces, g, onset):
    """Check the four geometric cases and the eight *measured* reciprocal lags."""
    x, y = runs.PAIRS[5]
    if {frozenset(faces[x]), frozenset(faces[y])} != {
        frozenset((1, 5, 0)),
        frozenset((1, 5, 9)),
    }:
        raise ValueError("wrong station")
    if {(a, b) for a, b, *_ in WITNESS} != {(a, b) for a in (0, 9) for b in (1, 5)}:
        raise ValueError("station coverage")
    rows = []
    for apex, larger, k3, k4 in WITNESS:
        row = dict(apex=apex, larger=larger, comparisons=[])
        for target, k in ((k3, 3), (k4, 4)):
            vertices = np.unique(faces[list(runs.PAIRS[target])])
            if np.any(g[larger, vertices] > -C) or np.any(
                g[[1, 5]][:, vertices].sum(axis=0) > 0
            ):
                raise ValueError("end directions")
            positive = g[apex, vertices] > 0
            if positive.sum() != 4 - k or np.any(g[apex, vertices] > C):
                raise ValueError("apex")
            forward = int(onset[EDGES.index(5), target])
            reverse = int(onset[EDGES.index(target), 5])
            if (forward, reverse) != (k, k):
                raise ValueError("missing reciprocal comparison")
            row["comparisons"].append(dict(target=target, writes=[forward, reverse]))
        rows.append(row)
    return rows


def gravity(legs, length2, speed):
    """Sum of squared chords at least length2 for one of the named sets."""
    floor = sqrt(length2 / sum(k * k for k in legs))

    def slack(compactness):
        if compactness == 0:
            return (speed / floor) ** 2 - 1
        a = sqrt((1 - compactness) / compactness)
        # Invert the hyperbolic lower bound for each leg's chord.
        return sum((2 * a * sinh(k * speed / (2 * a))) ** 2 for k in legs) / length2 - 1

    return dict(
        speed_floor=floor,
        peak_lapse=max(1.0, floor / speed),
        radial_nec=max(0.0, 1 - (speed / floor) ** 2),
        monotone=brentq(slack, 0, 0.999) if speed < floor else 0.0,
    )


def sensitivity(half, trials, mask):
    """One-history sign readout. Template and mask get the edge, never its sign."""
    template = np.where(mask, half, 0.0)
    template[abs(template) <= TOL] = 0
    hits = 0
    info = []
    llr = []
    for idx, sign, close in trials:
        z = float((template[idx] * close).sum() / 3)
        power = float((template[idx] ** 2).sum() / 3)
        if power == 0:
            raise ValueError("empty template")
        hits += (1 if z > 0 else -1) == sign
        info.append(power)
        llr.append(sign * z - power / 2)
    return dict(
        hits=hits,
        trials=len(trials),
        chance_tail=float(binom.sf(hits - 1, len(trials), 0.5)),
        expected_accuracy=float(ndtr(np.sqrt(info)).mean()),
        expected_log_vs_zero=sum(info) / 2,
        log_vs_zero=sum(llr),
    )


def report():
    source, faces, delta, half, trials = histories()
    v, gram, speed, err = recover(delta)
    d = distances(faces, v, gram)
    onset = first(half)
    for tol in (1e-7, 1e-11):
        np.testing.assert_array_equal(first(half, tol), onset)
    both = half[:, :, EDGES]
    gap = float(abs(both - both.transpose(2, 1, 0)).max())
    if gap > TOL:
        raise ValueError("nonreciprocal")
    w = onset[:, EDGES]
    np.testing.assert_array_equal(w, w.T)
    pairs = np.triu(np.ones_like(w, bool), 1)
    tested = pairs & (w > 0)
    classes = []
    for mid in np.unique(d["midpoint"][EDGES].round(9)):
        mask = d["midpoint"][EDGES].round(9) == mid
        a, b = np.argwhere(mask)[0]
        k = int(onset[a, b])
        if np.any(onset[mask] != k):
            raise ValueError("lag varies within class")
        chords = {}
        for name, dist in d.items():
            same = dist[EDGES][mask]
            if np.ptp(same) > TOL:
                raise ValueError("nonuniform chords")
            chords[name] = float(same.mean())
        classes.append(
            dict(
                chords=chords,
                directed=int(mask.sum()),
                reciprocal=int((mask[:, EDGES] & pairs).sum()),
                first_write=k or None,
                example=[EDGES[a], int(b)],
                first_half=float(half[a, k - 1, b]) if k else None,
                peak_held=float(abs(half[a, :, b]).max()),
            )
        )
    bounds = {}
    checks = {}
    early = np.arange(1, LAST + 1)[None, :, None] * speed
    for name, dist in d.items():
        length = dist[np.ix_(EDGES, EDGES)]
        ratio = np.where(tested, length / np.maximum(1, w), 0.0)
        a, b = np.argwhere(ratio >= ratio.max() - TOL)[0]
        bounds[name] = dict(
            conflicts=int((ratio > speed + TOL).sum()),
            one_period_earlier_floor=float(
                np.max(np.where(tested, length / (w + 1), 0.0))
            ),
            example=[EDGES[a], EDGES[b]],
            **gravity([int(w[a, b])], float(length[a, b]) ** 2, speed),
        )
        mask = dist[EDGES, None, :] > early + TOL
        if (mask & (abs(half) > TOL)).any():
            checks[name] = sensitivity(half, trials, mask)
    checks["held_except_source"] = sensitivity(
        half, trials, d["midpoint"][EDGES, None, :] > TOL
    )
    return dict(
        source=source,
        gram_residual=err,
        reciprocal_residual=gap,
        speed=speed,
        eligible_pairs=int(pairs.sum()),
        both_directions=int(tested.sum()),
        classes=classes,
        pairwise=bounds,
        fixed_edge_5=dict(
            witness=certificate(faces, gram, onset),
            one_period_earlier_floor=2 / sqrt(4**2 + 5**2),
            **gravity([3, 4], 4.0, speed),
        ),
        sensitivity=checks,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
