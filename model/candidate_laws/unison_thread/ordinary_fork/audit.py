"""Compare changed gains and offer orientation, never estimate the field."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from . import choose


def digest(a):
    return sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def gains(w, lab, pairs):
    # Independent extraction at both endpoints.
    def get(i, j):
        slots = lab[:, i] == j[:, None]
        if not np.all(slots.sum(axis=2) == 1):
            raise ValueError("unmatched peer")
        return w[:, i][slots].reshape(len(lab), len(i))

    i, j = pairs.T
    x, y = get(i, j), get(j, i)
    if not np.array_equal(
        x, 27 * (y // 9 % 3) + 9 * (y // 27) + 3 * (y % 3) + y // 3 % 3
    ):
        raise ValueError("unmatched words")
    return x // 3 % 3 - x // 27


def route(item, pairs, delta):
    # delta is alternative minus ordinary lower-home gain.
    expected = np.zeros(len(pairs), int)
    ids = {tuple(e): k for k, e in enumerate(pairs)}
    for s, key in ((-1, "route"), (1, "other")):
        path = item[key]
        for i, j in zip(path, path[1:]):
            expected[ids[min(i, j), max(i, j)]] = -item["q"] * s * (1 if i < j else -1)
    np.testing.assert_array_equal(expected, delta)
    div = np.zeros(max(map(max, pairs)) + 1, int)
    np.add.at(div, pairs[:, 0], delta)
    np.add.at(div, pairs[:, 1], -delta)
    if div.any() or np.count_nonzero(delta) != len(item["ring"]):
        raise ValueError("not a circulation")
    return [[*pairs[k].tolist(), int(delta[k])] for k in np.flatnonzero(delta)]


def check(root, alt, mode):
    later = mode == "next"
    choice = choose.decide(root, later)
    path = choose.HERE / ("choice_next.json" if later else "choice.json")
    if json.loads(path.read_bytes()) != choice:
        raise ValueError("changed selection")
    item = choice["selected"]
    who = item["detector"]
    i = item["write"] - 1
    a, x, _, sa = choose.load(root, False, who)
    b, y, _, sb = choose.load(alt, "next" if later else True, who)
    for k in ("initial_loads", "faces", "neighbors", "ballots"):
        if a[k] != b[k]:
            raise ValueError(k)
    pair = choose.layout(a).pair
    w, loads, _ = choose.snapshot(a, x["lab"])
    v, m, _ = choose.snapshot(b, y["lab"])
    np.testing.assert_array_equal(w[:i], v[:i])
    np.testing.assert_array_equal(x["lab"][: i + 1], y["lab"][: i + 1])
    np.testing.assert_array_equal(loads[i, :, 0], m[i, :, 0])
    np.testing.assert_array_equal(w[i, :, -1] // 3 % 3, v[i, :, -1] // 3 % 3)
    gx, gy = gains(w, x["lab"], pair), gains(v, y["lab"], pair)
    np.testing.assert_array_equal(gx[:i], gy[:i])
    difference = route(item, pair, gy[i] - gx[i])
    first = next(
        (
            t + 1
            for t in range(i + 1, min(len(w), len(v)))
            if not np.array_equal(gx[t], gy[t])
        ),
        None,
    )
    # Sole operation on the opening values is comparison for equality
    # under the exact exchange specified in the choice. No averaging.
    lo = x["lo"][: i + 1].copy()
    hi = x["hi"][: i + 1].copy()
    for t, h, j in item["swaps"]:
        k = pair.tolist().index([h, j])
        if t != i + 1 or lo[i, k] == hi[i, k]:
            raise ValueError("wrong exchange")
        lo[i, k], hi[i, k] = hi[i, k], lo[i, k]
    np.testing.assert_array_equal(lo, y["lo"][: i + 1])
    np.testing.assert_array_equal(hi, y["hi"][: i + 1])
    # Include the detector's words. They need masking separately.
    receipts = []
    for h in sorted(item["ring"] + [who]):
        receipts.append(
            [h, x["lab"][i, h].tolist(), w[i, h].tolist(), v[i, h].tolist()]
        )
    same = all(np.array_equal(x[key][0], y[key][0]) for key in ("lo", "hi"))
    if same != later:
        raise ValueError("unexpected shared preparation")
    return dict(
        choice_sha256=choose.settle.digest(path),
        seals=[sa, sb],
        first_offer_hashes=[digest(np.stack([t["lo"][0], t["hi"][0]])) for t in (x, y)],
        same_initial_calibration=same,
        open_load_sha256=digest(loads[i, :, 0]),
        close_load_sha256=digest(w[i, :, -1] // 3 % 3),
        order_sha256=digest(x["lab"][: i + 1]),
        equal_following_gains_sha256=digest(
            gx[i + 1 : first - 1 if first else min(len(w), len(v))]
        ),
        next_gain_difference=first,
        changed=difference,
        receipts=receipts,
    )


def report(base):
    return {
        k: check(base, base.with_name(base.name + "-" + k), k) for k in ("alt", "next")
    }


if __name__ == "__main__":
    print(json.dumps(report(Path(sys.argv[1])), indent=1))
