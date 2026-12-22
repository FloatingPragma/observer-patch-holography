"""Four terminal seats on unconditioned Thread, from the two active deliveries."""

from collections import Counter
from itertools import permutations
import json
from pathlib import Path
import sys

import numpy as np

from .. import law, run
from ..clock_past.certify import check, mates
from ..local_signal import one_home, settle

HERE = Path(__file__).parent
VIEW = HERE / "data"
PINS = one_home.PINS
digest = settle.digest
N = 1280
PERM = np.array(list(permutations(range(3))), dtype="i1")


def shapes(lab):
    """Match middle to middle and final to final before reading any loads."""
    mid = lab[:, :, 1]
    last = lab[:, :, 2]
    t, a = np.nonzero(
        (mid > np.arange(N)) & (mid[np.arange(len(mid))[:, None], mid] == np.arange(N))
    )
    b = mid[t, a]
    i, j = last[t, a], last[t, b]
    take = (i != j) & (last[t, i] == a) & (last[t, j] == b)
    return np.column_stack([t, a, i, b, j])[take]


def packing(rows):
    """Select a disjoint family per write in fixed address order, without loads."""
    accepted = np.zeros(len(rows), bool)
    current = -1
    for k, (t, *four) in enumerate(rows.tolist()):
        if current != t:
            current = t
            occupied = set()
        if occupied.isdisjoint(four):
            occupied.update(four)
            accepted[k] = True
    return accepted


def eligible(rows, w):
    """Only uses the local slot before the first of the tested contacts."""
    t, a, i, b, j = rows.T
    old = w[t[:, None], rows[:, 1:], [0, 1, 0, 1]] // 3 % 3
    left, x, right, y = old.T
    return ((left + right) % 2 == 1) & (x == 1) & (y == 1)


def extract(info, tape, hand):
    w = settle.reader.sphere._codes(info).reshape(N, -1, 3).transpose(1, 0, 2)
    lab = tape["lab"]
    check(np.array_equal(law.trigger(w), hand != 0), "hand mask")
    rows = shapes(lab)
    t, a, i, b, j = rows[eligible(rows, w)].T
    low, high = settle.reader.layout(info).pair.T
    idx = np.full((N, N), -1)
    idx[low, high] = idx[high, low] = np.arange(len(low))
    e = np.stack([idx[a, b], idx[a, i], idx[b, j]], axis=1)
    check(np.all(e >= 0), "edge")
    # Encode every label as one permutation of the three actual neighbours.
    rank = np.argsort(lab, axis=-1)
    code = np.full(rank.shape[:2], -1, dtype="i1")
    for k, p in enumerate(PERM):
        code[(rank == p).all(2)] = k
    check(np.all(code >= 0), "permutation")
    return dict(
        words=w.copy(),
        hand=hand.astype("i1"),
        neighbors=np.sort(lab[0], axis=1).astype("<i2"),
        slots=code,
        lo=tape["lo"][t[:, None], e],
        hi=tape["hi"][t[:, None], e],
    )


def export(key, root, dest):
    pin = PINS[key] / "manifest.json"
    case = json.loads(pin.read_bytes())["cases"][key]
    folder = root / key
    check(
        case["files"] == {f: digest(folder / f) for f in run.booking.FILES},
        "raw archive",
    )
    log = json.loads((folder / "home.json").read_bytes())
    with np.load(folder / "pass.npz") as x, np.load(folder / "versions.npz") as y:
        tape, book = dict(x), dict(y)
    law.audit(log, tape, book)
    for h, seal in zip((0, 1279), case["seals"], strict=True):
        info, local, hand, stamp = law.deliver(log, tape, book, h)
        check(
            stamp == seal and stamp["receiver"] == h and "seed" not in info, "receiver"
        )
        got = extract(info, local, hand)
        if h == 0:
            first = got
        else:
            for k in first:
                np.testing.assert_array_equal(first[k], got[k], strict=True)
        del info, local, hand
    file = dest / (key + ".npz")
    np.savez_compressed(file, **first)
    print(key, len(first["lo"]), file.stat().st_size, flush=True)
    return dict(source=digest(pin), file=digest(file), seals=case["seals"])


def prepare(confirm, clock, dest):
    dest.mkdir(exist_ok=False)
    rows = {
        k: export(k, root, dest)
        for k, root in zip(PINS, (HERE.parent / "phase", confirm, clock), strict=True)
    }
    (dest / "manifest.json").write_text(json.dumps(rows, indent=1) + "\n")


def load(key, view=VIEW):
    path = view / (key + ".npz")
    row = json.loads((view / "manifest.json").read_bytes())[key]
    pin = PINS[key] / "manifest.json"
    case = json.loads(pin.read_bytes())["cases"][key]
    check(
        row["source"] == digest(pin) and row["file"] == digest(path), "changed packet"
    )
    check(
        row["seals"] == case["seals"]
        and len({s["active_sha256"] for s in case["seals"]}) == 1,
        "seals",
    )
    with np.load(path) as src:
        data = dict(src)
    rank = PERM[data.pop("slots")]
    lab = np.take_along_axis(
        data.pop("neighbors")[None, :, :], np.argsort(rank, axis=2), axis=2
    )
    w = data["words"]
    check(len(w) == case["writes"] and w.shape[1] == N, "wrong size")
    mates(lab, w, data["hand"])
    check(np.array_equal(law.trigger(w), data["hand"] != 0), "hand")
    return dict(lab=lab, **data)


def measure(w, rows, lo, hi):
    """Read local seat changes and independently predict them from the offers."""
    t, a, i, b, j = rows.T
    check(
        lo.shape == hi.shape == (len(rows), 3)
        and np.isfinite(lo - hi).all()
        and np.all(lo != hi),
        "offers",
    )
    # Inputs from slots preceding this fork. q is signed load relative to one.
    q = w[t, a, 0] // 3 % 3 + w[t, b, 0] // 3 % 3
    q = q.astype(int) - 2
    check(np.all(abs(q) == 1), "non-odd center")
    start = np.where(w[t, a, 0] // 3 % 3 == 1, 2, 0)
    # Positive draw means more load to the lower address on each edge.
    signs = np.where(lo > hi, 1, -1)
    oriented = signs.copy()
    oriented[:, 1] *= np.where(a < i, 1, -1)
    oriented[:, 2] *= np.where(b < j, 1, -1)
    side = np.where(oriented[:, 0] == q, 0, 1)
    predicted = 2 * side + (oriented[np.arange(len(rows)), 1 + side] != q)
    after = w[t[:, None], rows[:, 1:], 2] // 3 % 3
    check(
        np.all((after != 1).sum(1) == 1) and np.array_equal(after.sum(1), 4 + q),
        "stock",
    )
    seat = (after != 1).argmax(1)
    check(np.array_equal(predicted, seat), "wrong seat")
    for h, s in [(a, 0), (b, 1)]:
        word = w[t, h, 2]
        check(np.array_equal(word // 27 != word // 3 % 3, seat == 2 * s + 1), "change")
    return q, start, seat, signs


def counts(seat):
    return np.bincount(seat, minlength=4).tolist()


def summarize(data):
    w = data["words"]
    shapes_all = shapes(data["lab"])
    packed = packing(shapes_all)
    valid = eligible(shapes_all, w)
    rows = shapes_all[valid]
    keep = packed[valid]
    t, a, i, b, j = rows.T
    q, start, seat, signs = measure(w, rows, data["lo"], data["hi"])
    # Check which central pairs and exact charts recur. Ties by chart order.
    charts = Counter(map(tuple, rows[:, 1:].tolist()))
    pairs = Counter(map(tuple, rows[:, [1, 3]].tolist()))
    chart = min(charts, key=lambda c: (-charts[c], c))
    repeated = (rows[:, 1:] == chart).all(1)
    best = min(pairs, key=lambda p: (-pairs[p], p))
    shared = rows[:, 1:] + N * t[:, None]
    homes, degree = np.unique(shared, return_counts=True)
    clash = np.isin(shared, homes[degree > 1]).any(1)
    records = np.column_stack(
        [
            t + 1,
            rows[:, 1:],
            q,
            start,
            seat,
            keep,
            signs,
            data["hand"][t[:, None], rows[:, 1:]],
        ]
    )

    def hist(mask):
        return dict(
            seats=counts(seat[mask]),
            vacancy=counts(seat[mask & (q < 0)]),
            double=counts(seat[mask & (q > 0)]),
            from_inner=counts(seat[mask & (start == 0)]),
            from_outer=counts(seat[mask & (start == 2)]),
        )

    return dict(
        active=len(w),
        shapes=len(valid),
        packed_shapes=int(packed.sum()),
        eligible=len(rows),
        all=hist(np.ones(len(rows), bool)),
        disjoint_n=int(keep.sum()),
        disjoint=hist(keep),
        clashes=np.flatnonzero(clash).tolist(),
        most_frequent_pair=dict(address=list(best), times=pairs[best]),
        repeated=dict(
            chart=list(chart),
            times=charts[chart],
            outcomes=hist(repeated),
            labels=(t[repeated] + 1).tolist(),
            disjoint=int((repeated & keep).sum()),
        ),
        home_0=np.flatnonzero((rows[:, 1:] == 0).any(1)).tolist(),
        columns="t A I B J q entry seat packed AB AI BJ hand_A hand_I hand_B hand_J",
        events=records.tolist(),
    )


def report(view=VIEW):
    return {key: summarize(load(key, view)) for key in PINS}


if __name__ == "__main__":
    if len(sys.argv) > 1:
        prepare(*map(Path, sys.argv[1:]))
    else:
        print(json.dumps(report(), indent=1))
