"""Identify the surface from one set of late reports. Transfer the graph to a different repair."""

from dataclasses import replace
from random import Random
import json
import numpy as np

from ..hinge import law
from ..hinge.screen import Screen
from ..hinge_corners.kernel import prepared
from .kernel import release
from .byte_reader import P, recover, identify, design
from .late_trial import obscure
from . import surface_fit
from . import contact_code


def stream(s, seed, root, control, lanes, offsets):
    opening = law.opening(s, seed)
    rank = np.arange(s.n_corners)[::-1] if s.level % 2 else None
    if control:
        _, book, digest = prepared(s, opening, 40, root, rank)
    else:
        book, digest = release(s, opening, 40, root, rank)
    rng = Random(seed + 2000)
    scales = np.array([rng.randrange(1, P) for _ in lanes])
    original = book.sum(axis=2).reshape(40, -1)
    reports = ((original[:, lanes.ravel()] % P) * scales.repeat(3) % P).astype(np.uint8)
    histories = np.stack(
        [reports[8 + o : 30 + o, 3 * i : 3 * i + 3].T for i, o in enumerate(offsets)]
    )
    return histories, reports[30 + max(offsets) : 38 + max(offsets)], digest


def measure(data, mate, starts, selected):
    x, f = design(data.astype(np.int64))
    out = {}
    for d in selected:
        j = int(mate[d])
        lag = int(1 + starts[d // 3] - starts[j // 3])
        out[d] = identify(f[d], x[j], lag)
        if out[d] is None:
            raise ValueError("Contact changed")
    return out


def predict(mate, loops, tree, extra, measured):
    a = np.zeros(len(mate), dtype=np.int64)
    h = np.zeros(len(mate) // 3, dtype=np.int64)
    squares = set()
    for d, (value, rate, square) in measured.items():
        i = d // 3
        if h[i] and h[i] != rate:
            raise ValueError("Inconsistent rate")
        h[i] = rate
        squares.add(square)
    if len(squares) != 1 or not h.all():
        raise ValueError("Missing or unequal gains")
    square = squares.pop()
    for d in tree:
        a[d] = measured[d][0]
        a[mate[d]] = measured[mate[d]][0]
    roots = [g for g in range(1, P) if g * g % P == square]
    if len(roots) != 2:
        raise ValueError("No compatible signed gain")
    options = [(g, surface_fit.complete(mate, loops, a, g)) for g in roots]
    options.sort(key=lambda t: t[1][extra] != measured[extra][0])
    (g, best), (_, other) = options
    if (
        other[extra] == measured[extra][0]
        or best[extra] != measured[extra][0]
        or best[mate[extra]] != measured[mate[extra]][0]
    ):
        raise ValueError("Extra measurement failed")
    return best, h.repeat(3), square, g, other


def forecast(rule, data):
    starts = rule.starts
    shared = np.concatenate(
        [v[:, 19 - o : 22 - o] for v, o in zip(data, starts, strict=True)]
    ).T.astype(np.int64)
    return rule.extend(shared, 0, 11 + int(max(starts)))[-8:]


def trial(level, root, seed, control=False):
    s = Screen(level)
    lanes, offsets = obscure(s.n_homes, seed)
    first, hold1, d1 = stream(s, seed, root, control, lanes, offsets)
    initial = recover(first)
    mate = initial.mate
    loops = surface_fit.surface(mate)
    tree, extra = surface_fit.choose(mate)
    selected = tree + [extra]
    selected += mate[selected].tolist()
    unseen = sorted(set(range(len(mate))) - set(selected))
    second, hold2, d2 = stream(s, seed + 4, root, control, lanes, offsets)
    readings = measure(second, mate, initial.starts, selected)
    a, h, square, g, wrong = predict(mate, loops, tree, extra, readings)
    rule = replace(initial, a=a, h=h, square=square, scales=None)
    prediction = forecast(rule, second)
    alternate = forecast(replace(rule, a=wrong), second)
    damaged = a.copy()
    d = unseen[0]
    damaged[[d, mate[d]]] = -damaged[[d, mate[d]]] % P
    if surface_fit.closes(damaged, loops, g):
        raise ValueError("Failed single contact control")
    corrupt = forecast(replace(rule, a=damaged), second)
    # Reveal unused local fits, future readings and original addresses only now.
    observed = measure(second, mate, initial.starts, unseen)
    if any((a[d], h[d], square) != obs for d, obs in observed.items()):
        raise ValueError("Missed held coefficient")
    if not np.array_equal(prediction, hold2) or not np.array_equal(
        forecast(initial, first), hold1
    ):
        raise ValueError("Missed held deliveries")
    if not np.array_equal(initial.starts, offsets) or not np.array_equal(
        lanes.ravel()[mate], (3 * s.across + s.back).ravel()[lanes.ravel()]
    ):
        raise ValueError("Wrong first pairing")
    detected = {frozenset(int(lanes[d // 3, 0] // 3) for d in ring) for ring in loops}
    expected = [set() for _ in range(s.n_corners)]
    for i, homes in enumerate(s.homes):
        for c in homes:
            expected[c].add(i)
    if detected != set(map(frozenset, expected)):
        raise ValueError("Wrong corner incidences")
    return dict(
        level=level,
        root=root,
        reverse=bool(level % 2),
        control=control,
        seeds=[seed, seed + 4],
        sha256=[d1, d2],
        pentagons=sum(len(r) == 5 for r in loops),
        hexagons=sum(len(r) == 6 for r in loops),
        corrected_pairs=contact_code.audit(mate, loops, square, a),
        known_lanes=len(selected),
        inferred_lanes=len(unseen),
        changed_responses=int(np.count_nonzero(h[::3] != initial.h[::3])),
        held_each=prediction.size,
        wrong_root_misses=int(np.count_nonzero(alternate != hold2)),
        changed_side_misses=int(np.count_nonzero(corrupt != hold2)),
    )


def survey(control=False):
    return [trial(l, r, 14130286 + l, control) for l, r in enumerate((0, 12, 7, 5))]


if __name__ == "__main__":
    import sys

    print(json.dumps(survey("--control" in sys.argv), indent=2))
