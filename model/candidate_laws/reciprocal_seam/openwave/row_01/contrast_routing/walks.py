"""Within-history changes on the same balanced chart, plus a changed-current control."""

import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
import json

from model.candidate_laws.reciprocal_seam.openwave.row_01.contrast_routing import compare as c

# Same gate list on either herald. The first route calibrates the gap.
PATHS = {"direct": (10, 11), "around": (10, 36, 39, 37, 9, 6, 7, 4, 8, 11),
         "singles": (11, 9, 6, 7, 4)}
CONTROL = ((10, 11), (9, 6))
TURN = ((11, 8),)
REGIONS = (c.CUTS[0], (6,), (10,))
PRE = ((10,), (11,))
POST = ((10, 11), (8,))


def palindrome(path):
    assert len(path) >= 2 and len(set(path)) == len(path)
    steps = tuple(pairwise(path))
    return steps + steps[-2::-1]


WORDS = {name: palindrome(path) for name, path in PATHS.items()}
WORDS.update(crossing=CONTROL, probe=TURN)


def prefix(initial, steps):
    """Record the two labels and the change observed by the first owner on every gate."""
    word, events = initial, []
    for a, b in steps:
        nxt = c.exchange(word, ((a, b),))
        change = nxt.field().read(a, b)-word.field().read(a, b)
        events.append([a, b, nxt.labels[a], nxt.labels[b], int(change)])
        word = nxt
    return word, events


def shifts(first, last, regions):
    start, end = first.field(), last.field()
    return [int(end.enclosed(r)-start.enclosed(r)) for r in regions]


def check_path(w, final, path):
    """The entire field word changes only on this path, by one signed amount."""
    start, end = w.field(), final.field()
    labels = list(w.labels)
    a, b = path[0], path[-1]
    labels[a], labels[b] = labels[b], labels[a]
    assert tuple(labels) == final.labels
    gain = end.enclosed([a])-start.enclosed([a])
    delta = dict.fromkeys(c.EDGES, 0)
    for i, j in pairwise(path):
        delta[min(i, j), max(i, j)] = gain if i < j else -gain
    assert all(end.read(*edge)-start.read(*edge) == d for edge, d in delta.items())
    return int(gain)


def inventory(labels, region):
    counts = Counter(labels[i] for i in region)
    return [counts[c.U]+counts[c.L]+2*counts[c.D], counts[c.L]+counts[c.D],
            sum(counts[j] for j in (1, 2, 3))]


def compare(first, last, regions):
    diff = [c.subtract(inventory(last.labels, r), inventory(first.labels, r)) for r in regions]
    delta = shifts(first, last, regions)
    assert delta == [-3*dn+dc for dw, dn, dc in diff]
    return {"delta_W_N_C": diff, "change_thirds": delta}


def opening(order):
    labels = [c.V] * c.N
    labels[10] = c.D
    labels[8] = labels[4] = labels[9] = c.U
    labels[6], labels[7], labels[0] = order
    return c.snapshot(labels, c.ElectricField(c.EDGES, c.OPENING))


def replay():
    data, histories = {}, []
    for order in c.ORDERINGS:
        start = opening(order)
        for j in range(4):
            initial, term = c.birth(order, j)
            active = "L" if initial.labels[11] == c.L else "U"
            receipt = {"strict_alone": compare(start, initial, PRE)}
            for name, edges in WORDS.items():
                out, pulses = prefix(initial, edges)
                back, inverse = prefix(out, edges[::-1])
                assert back == initial
                histories.append([order, term, name, pulses, inverse])
                if name in PATHS:
                    path = PATHS[name]
                    gain = check_path(initial, out, path)
                    receipt[name] = dict(first_owner_change_thirds=gain,
                                         forward_pulses_thirds=[p[-1] for p in pulses])
                elif name == "crossing":
                    receipt[name] = compare(initial, out, REGIONS)
                else:
                    receipt[name] = compare(start, out, POST)
            assert receipt["direct"]["first_owner_change_thirds"] == receipt["around"]["first_owner_change_thirds"]
            assert receipt == data.setdefault(active, receipt)
    packed = json.dumps(histories, separators=(",", ":")).encode()
    return dict(trials=len(histories), paths_sha256=sha256(packed).hexdigest(),
                paths=PATHS, by_active=data)


def changed(branch, t):
    """Real-link control on both orientations. Read increments, with each opening subtracted."""
    d = F(-12)
    u, l = t*d, (1-t)*d
    q = [0, 4, 4, 4, u, l, d]
    labels = list(opening(c.ORDERINGS[0]).labels)
    # The three prepared upper stocks acquire charge in this control.
    # Initial divergences need not equal the changed material readings.
    f = c.ElectricField(c.EDGES, {k: 4*v for k, v in c.OPENING.items()})

    def residual():
        return tuple(f.enclosed([i])-q[x] for i, x in enumerate(labels))

    background = residual()

    def replace(a, b, x, y):
        change = q[x]-q[labels[a]]
        assert change == q[labels[b]]-q[y]
        old = f.read(a, b)
        f._put(a, b, old+change)
        labels[a], labels[b] = x, y
        assert f.read(b, a) == -old-change and residual() == background

    initial, _ = c.birth(c.ORDERINGS[0], branch)
    replace(10, 11, initial.labels[10], initial.labels[11])
    assert tuple(labels) == initial.labels
    at_birth = [f.enclosed(r) for r in PRE]
    strict = c.subtract(at_birth, (d, 0))
    prior = [f.enclosed(r) for r in REGIONS]
    for a, b in CONTROL:
        replace(a, b, labels[b], labels[a])
    changes = c.subtract([f.enclosed(r) for r in REGIONS], prior)
    g = l-u
    signed = g if initial.labels[10] == c.L else -g
    assert changes == (signed+4-u, u-4, -signed)
    return dict(active="L" if initial.labels[11] == c.L else "U", t=str(t),
                u=str(u), l=str(l), gap=str(abs(g)), strict_10_11=list(map(str, strict)),
                crossing_A_B_P=list(map(str, changes)),
                equal_nonzero_halves=(changes[0] == changes[1] != 0))


def study():
    result = replay()
    alt = [changed(j, t) for t in (F(0), F(1, 12), F(1, 4), F(1, 2), F(11, 12), F(1))
           for j in (0, 1)]
    assert [(x["t"], x["active"]) for x in alt if x["equal_nonzero_halves"]] == [("1/12", "U")]
    return dict(manifest_sha256=c.SOURCE["inputs"]["manifest.json"], registered=result,
                fourfold_gain_change_only=alt)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    path = c.HERE / "walks.json"
    result = json.dumps(study(), indent=2)+"\n"
    if args.write:
        path.write_text(result)
    else:
        assert path.read_text() == result
    print("Verified endpoint transport, restored weak loads and changed-current controls.")
