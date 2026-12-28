"""Two local receivers decode the paid source identification and its return."""

import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
HELDPATH = HERE.parents[1] / "held"
sys.path.insert(0, str(HELDPATH / "full_cycle"))
from cycle import trajectory  # noqa: E402

sys.path.insert(0, str(HELDPATH))
from predict import DONORS, measured_hands, read  # noqa: E402

TURN = 162


def menu(seed=5007):
    if seed == 6000:
        folder = HERE.parents[1] / "alternating"
        panels = json.loads(
            gzip.decompress((folder / "forecasts.json.gz").read_bytes())
        )
        cal = json.loads(gzip.decompress((folder / "calibration.json.gz").read_bytes()))
        ix = next(
            i
            for i, r in enumerate(cal["openings"])
            if r["seed"] == seed and not r["reverse"]
        )
        return [
            [tuple(bytes.fromhex(w) for w in c[h]) for c in panels[ix]] for h in (0, 1)
        ]

    data = read("calibration.json.gz")
    cold = next(
        r["books"] for r in data["openings"] if r["seed"] == seed and not r["reverse"]
    )
    near, priority = data["near"], data["priority"][0]
    opening = measured_hands(cold, near, priority)
    return [
        [trajectory(near, priority, opening, d, hub)[:25] for d in DONORS]
        for hub in (0, 1)
    ]


def candidates(local, marks, hub, background, dictionary):
    pre = local[: marks[0]]
    if hub == 1 and background:
        assert background > 0 and len(pre) >= background
        pre = pre[:-background]
    words = [pre, *[local[a:b] for a, b in zip(marks[:24], marks[1:25], strict=True)]]
    key = tuple(bytes(w & 7 for w in seq) for seq in words)
    return [i for i, history in enumerate(dictionary[hub]) if history == key]


def receive(local, marks, base, signal):
    assert len(marks) in (3, 13) and signal > 0
    counts = [
        sum((w & 7) >= 3 for w in local[a:b])
        for a, b in zip(marks[:-1], marks[1:], strict=True)
    ]
    code = 0
    for i in range(0, len(counts), 2):
        assert sorted(counts[i : i + 2]) == [base, base + signal]
        code = 2 * code + int(counts[i + 1] > counts[i])
    return code, counts


def infer(dictionary, own, peer_code):
    if peer_code >= len(DONORS):
        return 63
    seen = dictionary[1][peer_code]
    group = [i for i, w in enumerate(dictionary[1]) if w == seen]
    if min(group) != peer_code:
        return 63
    remaining = sorted(set(own) & set(group))
    return remaining[0] if len(remaining) == 1 else 63


def measure(calibrations, hub, sender):
    word = bytes.fromhex(calibrations[str(sender)][hub])
    return len(word), sum((w & 7) >= 3 for w in word)
