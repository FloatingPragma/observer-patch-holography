"""Time both legs from the central fan. Group signed returns by reception range."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...pulse import (
    FILTERS,
    SCALE,
    WINDOW,
    collider,
    enroll,
    matches,
    measured,
    open_all,
    release,
    run,
)
from ..measure import digest, load

HERE = Path(__file__).resolve().parent
THRESHOLD = 10
DWELL = 2


def acquire(ch, stepper, home):
    """A complete set of independent positive and reversed loop launches."""
    C = ch.C.toarray()
    e = np.column_stack((C, -C))
    b = np.zeros((ch.F, 2 * ch.F))
    step = stepper(ch)
    roots = np.unique(ch.face[3 * home : 3 * home + 3]).astype(int)
    shots = np.zeros((WINDOW + 1, ch.F))
    seen = np.zeros(ch.F, dtype=int)
    launch = np.full(ch.F, -1, dtype=int)
    counters = np.zeros((ch.F, 2), dtype=np.int64)
    active = np.ones(ch.F, dtype=bool)
    active[roots] = False
    for n in range(1, WINDOW + 1):
        step.step(e, b)
        B = b[:, : ch.F]
        assert np.max(abs(B + b[:, ch.F :])) < 1e-12
        shots[n] = np.diag(B)
        if active.any():
            current = np.rint(B * SCALE).astype(np.int64)
            for f in np.flatnonzero(active):
                candidates = roots[abs(current[f, roots]) > THRESHOLD]
                if len(candidates):
                    g = candidates[0]
                    assert current[f, g] > THRESHOLD and current[g, f] > THRESHOLD
                    seen[f] = n
                    launch[f] = g
                    counters[f] = [current[f, g], current[g, f]]
                    active[f] = False
                else:
                    assert not np.any(abs(current[roots, f]) > THRESHOLD)
    assert not active.any()
    # Replay each first contact as an actual reply to the original sender.
    # Compare to the same incoming pulse with the reply omitted.
    pairs = np.flatnonzero(seen)
    legs = []
    for wait in [0, DWELL]:
        tx = launch[pairs]
        E = np.column_stack((C[:, tx], C[:, tx]))
        m = len(tx)
        magnetic = np.zeros((ch.F, 2 * m))
        sent = np.zeros(m, dtype=int)
        returned = np.zeros(m, dtype=int)
        for n in range(1, 2 * int(seen.max()) + wait + 1):
            step.step(E, magnetic)
            first = np.rint(magnetic[pairs, np.arange(m)] * SCALE)
            picked = (sent == 0) & (abs(first) > THRESHOLD)
            sent[picked] = n
            response = magnetic[tx, np.arange(m)] - magnetic[tx, np.arange(m) + m]
            read = np.rint(response * SCALE).astype(np.int64)
            heard = (returned == 0) & (abs(read) > THRESHOLD)
            np.testing.assert_allclose(
                read[heard], counters[pairs[heard], 1], rtol=0, atol=1
            )
            returned[heard] = n
            issue = np.flatnonzero((sent > 0) & (sent + wait == n))
            E[:, issue] += C[:, pairs[issue]]
        np.testing.assert_array_equal(sent, seen[pairs])
        np.testing.assert_array_equal(returned, 2 * seen[pairs] + wait)
        legs.append(returned)
    events = [
        [int(f), int(g), int(d), int(t), int(u), int(x), int(y)]
        for f, g, d, t, u, (x, y) in zip(
            pairs, launch[pairs], seen[pairs], *legs, counters[pairs], strict=True
        )
    ]
    return roots, seen, shots, events


def cumulative(ch, seen, shots):
    """Retain nonconstant magnetic modes. The aperture side is labelled."""
    m = np.rint(6 * ch.area()).astype(int)
    assert np.array_equal(np.bincount(ch.face[ch.face >= 0], minlength=ch.F), m)
    n = int(seen.max()) + 1
    count = np.bincount(seen, minlength=n).cumsum()
    area = np.bincount(seen, weights=m, minlength=n).astype(int).cumsum()
    responses = []
    series = []
    for level in range(n):
        active = seen <= level
        hist = np.rint(shots[:, active].sum(axis=1) * SCALE).astype(np.int64)
        series.append(hist.tolist())
        rank = int(count[level]) - float(area[level] / area[-1])
        values = [measured(hist / SCALE, 0, z, rank=rank) for z in FILTERS]
        responses.append(values)
    chart = np.array(responses).T
    assert (np.diff(chart, axis=1) > 0).all()
    # Check the static whole-loop diagnostic on each same marked side.
    C = ch.C.toarray()
    X = C @ (seen[:, None] <= np.arange(n))
    k = (C / ch.area()) @ C.T
    inv = np.linalg.pinv(k, hermitian=True)
    J = area / 6 * (1 - area / area[-1])
    np.testing.assert_allclose((X * (inv @ X)).sum(axis=0), J, rtol=0, atol=1e-9)
    return dict(
        count=count.tolist(),
        corner_count=area.tolist(),
        mean_return=series,
        whole_loop=J.round(10).tolist(),
    ), chart


def panel(controls, flashes):
    build, stepper, hashes = collider()
    assert hashes == load("pulses.json")["collider"]
    home = controls["home"]
    assert (home, controls["full"]) == (flashes["home"], flashes["full"])
    w, peers = release({59: 1, 22: 2}[home], home)
    if controls["full"]:
        w["enrolled"][:] = True
    assert peers == controls["priorities"]
    sessions = []
    values = []
    labels = None
    for closed in [None, *peers]:
        net = open_all(w, home) if closed is None else enroll(w, home, closed)
        ch = build(net, observer=home)
        roots, seen, shots, events = acquire(ch, stepper, home)
        receipt, chart = cumulative(ch, seen, shots)
        witness = np.where(ch.face >= 0, seen[np.maximum(ch.face, 0)], -1)
        if labels is None:
            labels = witness
        np.testing.assert_array_equal(labels, witness)
        selected = next(
            v
            for v in controls["rows"]
            if v["mask"] == [int(s == closed) for s in peers]
        )
        assert selected["first"] == (1 if closed == peers[0] else 0)
        if values:
            np.testing.assert_allclose(
                values[0][:, -1] - chart[:, -1], selected["loss"], rtol=0, atol=2e-8
            )
        values.append(chart)
        sessions.append(
            dict(closed=closed, roots=roots.tolist(), events=events, **receipt)
        )
    base, y, b, c = values
    k = 31 / 287

    def profile(bank):
        p = float(Q(bank["y_absent"]))
        return (1 - p) * ((1 - 2 * k) * base + k * (b + c)) + p * y

    low, uniform, high = flashes["predictions"][:3]
    x = profile(low)
    u = profile(uniform)
    z = profile(high)
    dp = float(Q(high["y_absent"]) - Q(low["y_absent"]))
    slope = (x - z) / dp
    gap = np.sqrt(x) - np.sqrt(z)
    assert np.min(gap) > 0
    ratios = gap[:, 1:] / gap[:, :-1]
    tangent = slope / np.sqrt(u)
    tangent_ratio = tangent[:, 1:] / tangent[:, :-1]
    assert np.max(ratios[:, -2:]) < 1 and np.max(tangent_ratio[:, -2:]) < 1
    # Without the strict trigger the four heard masks have fixed, identical weights.
    heard = (225 * base + 31 * (b + c + y)) / (225 + 3 * 31)
    assert np.all(heard > 0)
    return dict(
        home=home,
        full=controls["full"],
        peers=peers,
        sessions=sessions,
        corner_layer_sha256=sha256(labels.astype("<i4").tobytes()).hexdigest(),
        area_without_trigger=heard.round(10).tolist(),
        low=x.round(10).tolist(),
        uniform=u.round(10).tolist(),
        high=z.round(10).tolist(),
        slope=slope.round(10).tolist(),
        gap=gap.round(12).tolist(),
        gap_ratio=ratios.round(10).tolist(),
        tangent_ratio=tangent_ratio.round(10).tolist(),
    )


def calculate():
    pulses = load("pulses.json")
    flash = load("listen.json")
    book = load("all.json")
    assert flash["release"] == run.RELEASE
    assert flash["manifests"] == {str(i): h for i, h in run.MANIFESTS.items()}
    assert flash["source_sha256"] == digest("all.json")
    assert book["pulse_sha256"] == digest("pulses.json")
    return dict(
        release=flash["release"],
        manifests=flash["manifests"],
        journals=pulses["journals"],
        listening_sha256=digest("listen.json"),
        scale=SCALE,
        threshold=THRESHOLD,
        dwell=DWELL,
        filters=FILTERS,
        panels=[
            panel(c, f) for c, f in zip(book["panels"], flash["panels"], strict=True)
        ],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    data = calculate()
    if parser.parse_args().verify:
        assert matches(HERE / "readings.json", data)
        print(
            "Verified paired replies, identical nested sides and all neighbouring angular tests."
        )
    else:
        print(json.dumps(data, separators=(",", ":")))
