"""Compare appointment, ranking and loop dependencies in two sealed L0 reports.

The first input is the π preparation with edge 9 exchanged on write 3.
The second also exchanges edge 10.  All differences are first minus second.
No simulation, seed or hand readout drives the field forecast.
"""

from math import erf, sqrt

import numpy as np

from ..chime import ports, sphere
from ..unison_loom import reader as field
from . import records

TARGET = 17
EDGE = 10
SOURCE = (11, 16)


def _words(info):
    return sphere._codes(info).reshape(20, -1, 3).transpose(1, 0, 2).astype(int)


def _gains(mesh, words, lab):
    i, j = mesh.pair.T
    slot = (lab[:, i] == j[:, None]).argmax(axis=-1)
    w = words[np.arange(len(lab))[:, None], i, slot]
    return w // 3 % 3 - w // 27


def predict(a):
    """Condition on the other measured gains through 3. Withhold every meter on 4.

    The opening differences on 1 fix the initial links under the declared
    calibration. Compare unit gain and zero on edge 10, assuming all other
    gains through 3 agree. On 4 predict the close minus the new gain so
    the response is isolated even if some fourth contacts differ.
    """
    info, tape, _ = a
    mesh = field.layout(info)
    if tuple(mesh.pair[EDGE]) != SOURCE:
        raise ValueError("unexpected address")
    gains = _gains(mesh, _words(info)[:3], tape["lab"][:3])
    z = sqrt(field.S) * (tape["lo"][0] - tape["hi"][0]) / 2
    links = field.pulses(ports.H[mesh.port], z)
    electric = np.zeros_like(links)
    for gain in gains[:2]:
        _, force = field.loops_and_gradient(mesh, links)
        electric += gain[:, None, None] * field.Y - field.H * force
        links = links @ field.drift(electric)

    _, force = field.loops_and_gradient(mesh, links)

    def meters(k):
        gain = gains[2].copy()
        gain[EDGE] = k
        step = electric + gain[:, None, None] * field.Y - field.H * force
        traces, force4 = field.loops_and_gradient(mesh, links @ field.drift(step))
        net = step - field.H * force4
        return traces, net[:, :3, :3].trace(axis1=1, axis2=2).imag

    x, y = meters(1)
    u, v = meters(0)
    return x - u, y - v


def _contacts(lab):
    """Topological order obtained solely from reciprocal local appointments."""
    cursors = [0] * len(lab)
    for _ in range(3 * len(lab) // 2):
        for i, slot in enumerate(cursors):
            if slot == 3:
                continue
            j = int(lab[i, slot])
            if cursors[j] < 3 and lab[j, cursors[j]] == i:
                cursors[i] += 1
                cursors[j] += 1
                yield min(i, j), max(i, j)
                break
        else:
            raise ValueError("inconsistent slots")


def _after(order, sites):
    reached = set(sites)
    for pair in order:
        if reached.intersection(pair):
            reached.update(pair)
    return reached


def _order(info, lab):
    third, fourth = (list(_contacts(row)) for row in lab[2:4])
    reached = _after(third[third.index(SOURCE) + 1 :], SOURCE)
    plain = _after(fourth, reached)
    # A changed last report can enter a neighbour's ranking even before
    # either party meets on 4. Allow the full ranking to affect every slot.
    rank = reached.union(*(info["neighbors"][i] for i in reached))
    augmented = _after(fourth, rank)
    # Reverse independently from 17 to show which slots could actually relay.
    ancestors = {TARGET}
    ancestors4 = []
    for pair in reversed(fourth):
        if ancestors.intersection(pair):
            ancestors.update(pair)
            ancestors4.append(list(pair))
    if (TARGET in plain) != bool(ancestors.intersection(reached)):
        raise ValueError("inconsistent dependency walks")
    return dict(
        reached3=sorted(reached),
        reached4=sorted(plain),
        appointment_path=TARGET in plain,
        past4=ancestors4[::-1],
        possible_ranking_inputs=sorted(rank.intersection(ancestors)),
        ranking_path=TARGET in augmented,
    )


def _scores(mesh, data):
    """Report which prior comparisons are inputs to the fourth local sort."""
    info, tape, hands = data
    i, j = mesh.pair.T
    loads = _words(info)[2, :, -1] // 3 % 3
    d = loads[i] - loads[j]
    return d * tape["close"][2] - abs(d) * (1 + hands[2, i] + hands[2, j]) / 2


def _support(mesh, corners, edges):
    """One-link source, one force update. Edges on untouched rings are controls."""
    rings = {}
    for idx, ids, _ in mesh.rings:
        for v, row in zip(idx, ids, strict=True):
            if EDGE in row:
                rings[int(v)] = row.tolist()
    first = sorted(set(corners).intersection(rings))
    support = set().union(*rings.values())
    return dict(
        source_rings={str(v): row for v, row in rings.items()},
        local_corners=first,
        local_edges=sorted(support.intersection(edges)),
        outside_edges=sorted(set(range(len(mesh.pair))) - support),
    )


def analyze(a, b):
    """Analyze matched deliveries and conditional resolution in one noisy record."""
    rates, closes = predict(a)
    info, t, h = a
    other, u, k = b
    records.verify(*a)
    records.verify(*b)
    for name in ("initial_loads", "ballots", "partners", "faces", "neighbors"):
        if info[name] != other[name]:
            raise ValueError("different opening")
    if min(len(h), len(k)) < 4:
        raise ValueError("missing fourth write")
    mesh = field.layout(info)
    edges = np.flatnonzero((mesh.pair == TARGET).any(axis=1)).tolist()
    corners = info["faces"][TARGET]
    support = _support(mesh, corners, edges)
    for name in ("lo", "hi", "close", "lab", "rate"):
        np.testing.assert_array_equal(t[name][:2], u[name][:2])
    np.testing.assert_array_equal(h[:2], k[:2])
    np.testing.assert_array_equal(t["lab"][2], u["lab"][2])
    np.testing.assert_array_equal(t["rate"][2], u["rate"][2])
    for name, opposite in (("lo", "hi"), ("hi", "lo")):
        swapped = t[name][2].copy()
        swapped[EDGE] = t[opposite][2, EDGE]
        np.testing.assert_array_equal(swapped, u[name][2])
    w, z = _words(info), _words(other)
    x = _gains(mesh, w, t["lab"])
    y = _gains(mesh, z, u["lab"])
    if (x[2, EDGE], y[2, EDGE]) != (1, 0):
        raise ValueError("wrong split")
    effect = np.eye(len(mesh.pair))[EDGE]
    np.testing.assert_array_equal(x[2] - y[2], effect)
    np.testing.assert_allclose(
        t["close"][2] - u["close"][2], effect, atol=1e-10, rtol=0
    )
    for name in ("lo", "hi"):
        np.testing.assert_allclose(t[name][3] - u[name][3], effect, atol=1e-10, rtol=0)

    first = _order(info, t["lab"])
    second = _order(info, u["lab"])
    p, q = _scores(mesh, a), _scores(mesh, b)
    changed = np.flatnonzero(p != q)
    # A distinct rank input can change a subsequent contact without
    # changing any slot leading to 17. Compare every slot in its past on 4.
    same_past = first["past4"] == second["past4"]
    if same_past:
        for pair in first["past4"]:
            for i, j in (pair, pair[::-1]):
                slot = t["lab"][3, i].tolist().index(j)
                same_past &= (
                    u["lab"][3, i, slot] == j and w[3, i, slot] == z[3, i, slot]
                )

    for name in ("close", "lo", "hi"):
        np.testing.assert_array_equal(t[name][:3, edges], u[name][:3, edges])
    np.testing.assert_array_equal(t["rate"][:3, corners], u["rate"][:3, corners])
    actual_rates = t["rate"][3] - u["rate"][3]
    raw = t["close"][3] - u["close"][3]
    actual_closes = raw - (x[3] - y[3])
    np.testing.assert_allclose(actual_rates, rates, atol=1e-10, rtol=0)
    np.testing.assert_allclose(actual_closes, closes, atol=1e-10, rtol=0)
    np.testing.assert_allclose(actual_closes[support["outside_edges"]], 0, atol=1e-10)
    outside = sorted(
        set(range(mesh.corners)) - {int(v) for v in support["source_rings"]}
    )
    np.testing.assert_allclose(actual_rates[outside], 0, atol=1e-10)

    def local(rate, close):
        return dict(rate=rate[corners].tolist(), close_minus_gain=close[edges].tolist())

    # Equal prior odds and known conditional means for the continuous meters
    # alone. This is not the accuracy of a receiver learning the means.
    d = sqrt(field.S * (np.sum(rates[corners] ** 2) + np.sum(closes[edges] ** 2)))
    return dict(
        observer=TARGET,
        a=first,
        b=second,
        changed_scores={
            str(e): dict(pair=mesh.pair[e].tolist(), a=float(p[e]), b=float(q[e]))
            for e in changed
        },
        changed_lists=np.flatnonzero((t["lab"][3] != u["lab"][3]).any(1)).tolist(),
        same_past_slots_and_words4=bool(same_past),
        same_local_words_through4=bool(np.array_equal(w[:4, TARGET], z[:4, TARGET])),
        same_local_orders_through4=bool(
            np.array_equal(t["lab"][:4, TARGET], u["lab"][:4, TARGET])
        ),
        same_local_signs_through4=bool(np.array_equal(h[:4, TARGET], k[:4, TARGET])),
        support=support,
        corners=corners,
        edges=edges,
        predicted=local(rates, closes),
        observed=local(actual_rates, actual_closes),
        local_raw_close=raw[edges].tolist(),
        conditional_distance=d,
        conditional_meter_accuracy=(1 + erf(d / sqrt(8))) / 2,
    )
