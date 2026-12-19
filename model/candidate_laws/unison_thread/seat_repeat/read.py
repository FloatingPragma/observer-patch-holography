"""One eligible four-seat observation, decoded independently at either centre."""

from collections import Counter
import json

import numpy as np

from . import receipts
from ..seat_stock import observed as base

PANEL = receipts.ROW
FILE = "0c4fc1540aee854f78db1f3495203ded0b2b12da5a1bcb5c953f1b81dae50023"


def predict(chart, words, next_middle):
    """Only the centre's last two words and next local middle partner."""
    h, i, p, j = chart
    x, y = map(int, words)
    if x // 27 + x // 9 % 3 not in (1, 3):
        raise ValueError("even comparison")
    if x // 3 % 3 != 1:
        return h if y // 3 % 3 != 1 else i
    return j if next_middle == p else p


def certified(w, lab, row):
    """Shared eligibility before consulting the three fork winners."""
    t, h, i, p, j = row
    if lab[0, h, 1] != p:
        return False
    # All four inputs are fixed before the indicated comparisons.
    q = int(w[t, h, 0] // 3 % 3 + w[t, p, 0] // 3 % 3) - 2
    if abs(q) != 1 or w[t, i, 1] // 3 % 3 != 1 or w[t, j, 1] // 3 % 3 != 1:
        return False
    outside = lab[t, h, 0]
    if outside in (h, i, p, j) or w[t, outside, 2] // 3 % 3 != 1:
        return False
    # The opposite sign must still exist to force another active write.
    # The outside inputs below do not include any of the branch decisions.
    other = np.ones(w.shape[1], bool)
    other[[h, i, p, j]] = False
    return bool((w[t, other, 2] // 3 % 3 == 1 - q).any())


def subcharts(row):
    t, h, i, p, j = map(int, row)
    return (t, h, i, p, j), (t, p, j, h, i)


def decode(data):
    w, lab = data["words"], data["lab"]
    shapes = base.shapes(lab)
    accepted = []
    for row in shapes:
        for entry in subcharts(row):
            if certified(w, lab, entry):
                accepted.append(entry)
    out = []
    for t, h, i, p, j in accepted:
        x = int(w[t, h, 1])
        q = x // 27 + x // 9 % 3 - 2
        origin = h if x // 27 != 1 else p
        side = [h, i, p, j]
        guess = predict(side, w[t, h, 1:], lab[t + 1, h, 1])
        frozen = predict(side, w[t, h, 1:], p)
        after = w[t, side, 2] // 3 % 3
        if (after != 1).sum() != 1 or after[side.index(guess)] != 1 + q:
            raise ValueError("wrong local reading")
        out.append((t + 1, h, i, p, j, q, origin, guess, frozen))
    return out


def local_candidates(data, h):
    lab = data["lab"][:, h]
    middle = data["words"][:, h, 1]
    return int(
        np.count_nonzero(
            (lab == lab[0]).all(1) & ((middle // 27 + middle // 9 % 3) % 2 == 1)
        )
    )


def paired(data=None, rows=None):
    if data is None:
        data = base.load(receipts.KEY)
    if rows is None:
        rows = decode(data)
    path = receipts.HERE / "receipts.json"
    if base.digest(path) != FILE:
        raise ValueError("changed readings")
    packet = json.loads(path.read_bytes())
    stamp = base.PINS[receipts.KEY] / "manifest.json"
    case = json.loads(stamp.read_bytes())["cases"][receipts.KEY]
    if (
        packet["key"] != receipts.KEY
        or packet["source"] != base.digest(stamp)
        or packet["contacts"] != receipts.CONTACTS
        or [p["receiver"] for p in packet["seals"]] != PANEL[::2]
        or any(
            p["active_sha256"] != case["seals"][0]["active_sha256"]
            or p["last_repair"] != case["writes"]
            or p["last_receipt"] + 1 != p["seal"]
            for p in packet["seals"]
        )
    ):
        raise ValueError("delivery")
    left = [row for row in rows if list(row[1:5]) == PANEL]
    right = [row for row in rows if list(row[1:5]) == PANEL[2:] + PANEL[:2]]
    for group in (left, right):
        if [row[0] for row in group] != packet["labels"]:
            raise ValueError("missing appointment")
    chart = receipts.fixed_rows(data)
    signs, _, answers, _ = base.measure(
        data["words"], chart, np.asarray(packet["lo"]), np.asarray(packet["hi"])
    )
    margins = []
    for a, b, q, target, close in zip(
        left, right, signs, answers, packet["close"], strict=True
    ):
        if a[5:8] != b[5:8] or q != a[5] or PANEL[target] != a[7]:
            raise ValueError("different readings")
        for entry in (a, b):
            label, h, i, p, j, dev, _, actual, _ = entry
            if actual not in (p, j):
                continue
            gap = (dev if p < h else -dev) * close[0] - 0.5
            rank = 1
            if actual == p:
                if gap == 0:
                    raise ValueError("unresolved score")
                margins.append(abs(gap))
                rank = 0 if gap > 0 else 2
            if data["lab"][label, h, rank] != p:
                raise ValueError("wrong score")
    return dict(
        **packet,
        seat=[row[7] for row in left],
        q=[row[5] for row in left],
        entry=[row[6] for row in left],
        minimum_gap=min(margins),
        frozen_errors=[sum(v[7] != v[8] for v in group) for group in (left, right)],
        local_candidates=[local_candidates(data, h) for h in PANEL[::2]],
    )


def report():
    result = {}
    for key in base.PINS:
        data = base.load(key)
        rows = decode(data)
        count = Counter(row[1] for row in rows)
        shapes = Counter(row[1:5] for row in rows)
        fixed = min(shapes, key=lambda x: (-shapes[x], x))
        votes = Counter((row[0], min(row[1], row[3])) for row in rows)
        result[key] = dict(
            reports=len(rows),
            qualifying_rows=len(votes),
            both=sum(n == 2 for n in votes.values()),
            frozen_errors=sum(row[7] != row[8] for row in rows),
            most_at_one_home=max(count.values()),
            chart=fixed,
            occurrences=shapes[fixed],
        )
        if key == receipts.KEY:
            panel = paired(data, rows)
            result[key]["panel"] = {
                k: v
                for k, v in panel.items()
                if k not in ("close", "lo", "hi", "seals", "key", "source", "contacts")
            }
    return result


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
