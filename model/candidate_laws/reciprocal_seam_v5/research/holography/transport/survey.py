"""Withhold target reports before reconstructing a three-component reading for a receiver."""

import itertools

import numpy as np

from . import registration as reg

TEST = reg.PATH[:3]
C, X, Y, Z, B, MINUS, PLUS = map(int, reg.archive.stream.PANEL)


def calibration():
    pairs, distances, _ = reg.archive.stream.inputs()
    if tuple(x - reg.BASE for x in (C, X, Y, Z)) != (1118, 1106, 1119, 1113):
        raise ValueError("Check central panel")
    return pairs, distances


def slots(rows):
    return {h: {i: k for i, (k, t) in enumerate(reg.archive.links(row).items()) if t}
            for h, row in rows.items()}


def near(graph, receiver, home):
    """Meet every possible shortest walk at distance at most two from each end."""
    def ball(x):
        paths = {(x,)}
        for _ in range(2):
            paths.update({p + (k,) for p in paths for k in graph[p[-1]].values()})
        return paths

    ports = {k: i for i, k in graph[receiver].items()}
    right = ball(home)
    return min((len(p) + len(q) - 2, ports[(p + q[-2::-1])[1]])
               for p in ball(receiver) for q in right if p[-1] == q[-1])


def predict(missing, graph, pairs, visible, witness):
    """No target counts, slots, chart or choice of lift from the missing column.

    'witness' is an optional additional calibration on origin 799 at B- or B+.
    Return an interval and outer bounds on the leading slots for each target.
    """
    if set(visible) != set(range(7)) - {missing}:
        raise ValueError("Supply the other six target columns")
    results = []
    for i, home in enumerate(TEST):
        if missing < 4:
            t, slot = near(graph, int(reg.archive.stream.PANEL[missing]) - reg.BASE, home)
            results.append((t, t, {slot}))
        elif missing == 4:
            lo, hi = visible[6][i][0] - 1, visible[5][i][0] + 1
            if lo != hi or pairs[B, MINUS][:2] != (1, 0):
                raise ValueError("B is not bracketed through slot zero")
            results.append((lo, hi, {0}))
        else:
            t, port = visible[4][i]
            if port != 0 or pairs[B, MINUS][:2] != (1, 0):
                raise ValueError("Expected first supplier B-")
            if pairs[MINUS, B][:2] != (1, 2) or pairs[PLUS, B][:2] != (1, 0):
                raise ValueError("Check distant anchor slots")
            if missing == 5:
                lo = hi = t - 1
                choices = {0, 1}  # slot 2 goes to B
            else:
                # B- is the lowest slot at B. A tied arrival through B+ could be hidden.
                lo, hi, choices = t - 1, t + 1, {0, 1, 2}
            if witness is not None:
                stamp, slot = witness
                step = 1 if home == 796 else 2
                if 799 not in graph[796].values() or (step == 2 and home not in graph[796].values()):
                    raise ValueError("Missing calibration walk")
                lo = max(lo, stamp - step)
                if lo != hi:
                    raise ValueError("Calibration did not squeeze the interval")
                choices = {s for s in choices if s >= slot}
                if missing == 6:
                    choices = {0}  # B through slot zero achieves the upper bound
            results.append((lo, hi, choices))
    return results


def lifts(counts, anchors):
    """Enumerate the small integer boxes. The argument for real coordinates is in the text."""
    anchors = np.asarray(anchors)
    options = []
    for t in counts:
        p = np.array(list(itertools.product(range(-t[0], t[0] + 1), repeat=4)))
        delta = p[:, None] - anchors
        signed = delta * np.array([1] * 4 + [-1] * (len(anchors) - 4))[None, :, None]
        valid = ((abs(delta).max(axis=2) == t) & (signed.max(axis=2) == t)).all(axis=1)
        options.append(p[valid])
    return options


def tightly_joined(options):
    for p, q, r in itertools.product(*options):
        if max(abs(q - p)) <= 1 and max(abs(q - r)) <= 1:
            yield np.array([p, q, r])


def complete_chart(rows, missing, wide):
    """Select the lift using six target columns plus the short contact survey."""
    pairs, d = calibration()
    graph = slots(rows)
    def report(h, k):
        record, = np.frombuffer(bytes.fromhex(rows[h][7]), reg.archive.stream.ROW)
        row = reg.archive.assess.record(record)
        return row["versions"][k], row["ports"][k]

    visible = {k: [report(h, k) for h in TEST]
               for k in range(7) if k != missing}
    predicted = predict(missing, graph, pairs, visible, None)
    if missing in (5, 6):
        extra = predict(missing, graph, pairs, visible, report(799, missing))
    else:
        extra = predicted
    # Position uses no 799 reading. In the B+ fold use the other distant clocks.
    cols = [0, 1, 4 if wide else 2, 3]
    anchors = np.array(reg.archive.ldc({1114: rows[1114]})["anchors"])[:, cols]
    if not np.array_equal(abs(anchors[:, None] - anchors).max(axis=2), d):
        raise ValueError("Anchor distances disagree")
    counts = np.zeros((3, 7), int)
    for k, entries in visible.items():
        counts[:, k] = [t for t, _ in entries]
    if missing == 6:
        # The candidate lifts must first pass all six visible clocks.
        options = lifts(counts[:, :6], anchors[:6])
    else:
        counts[:, missing] = [t for t, _, _ in predicted]
        options = lifts(counts, anchors)
    points, = tightly_joined(options)
    return points, anchors, predicted, extra
