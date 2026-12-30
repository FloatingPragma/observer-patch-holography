"""Recover every science word and date the three C receipts by shared pilot markers."""

from collections import defaultdict
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
original = run_path(str(HERE.parent / "read.py"))
N, C, X, L, A, B = (original[k] for k in ("N", "C", "G", "W", "A", "B"))


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def decode(row, roster, expected, mode):
    custody = defaultdict(set)
    for i, motor, recipient in row["retired"]:
        assert recipient not in custody[i, motor]
        custody[i, motor].add(recipient)
    xclock = 0
    shared = []
    terminal = []
    cmarks = []
    word_paths = []
    for i, raw in enumerate([row["origin"], *row["frames"]]):
        local, _ = original["read_books"](raw, roster)
        motors = set()
        for u in (N, L):
            retired = custody[i, u]
            direct = [v for k, v, t in local.get(u, []) if k == "out"]
            if (i == 0 and direct) or retired:
                motors.add(u)
                assert sorted(direct) == sorted(roster[str(u)][0])
                if i:
                    assert retired == set(direct) - ({X} if mode == "spill" else set())
        clipped = {}
        for u, entries in local.items():
            keep = bytearray()
            for word, (op, peer, tag) in zip(
                bytes.fromhex(raw[str(u)]), entries, strict=True
            ):
                assert tag == 0
                payer = u if op == "out" else peer
                if payer not in motors:
                    keep.append(word)
                if u == C and op == "in":
                    if peer == N and peer in motors:
                        cmarks.append(("marker", i))
                    else:
                        cmarks.append((peer, i))
                if u == X and op == "in":
                    if peer == L and peer in motors:
                        xclock += 1
                    if peer == N:
                        (shared if peer in motors else terminal).append((i, xclock))
            if keep:
                clipped[str(u)] = keep.hex()
        if clipped:
            word_paths.append(clipped)
    assert [i for k, i in cmarks if k == "marker"] == [i for i, _ in shared]
    assert xclock == 13
    if mode == "spill":
        assert word_paths != expected
        return
    assert word_paths == expected
    rank = -1
    science = []
    for k, i in cmarks:
        if k == "marker":
            rank += 1
        else:
            science.append((k, i, rank))
    assert [k for k, _, _ in science] == [N, B, A][: len(science)]
    labels = [t for _, t in shared]
    assert len(terminal) == int(len(science) == 3)
    stop = terminal[0][1] if terminal else None
    if mode == "no_bridge":
        assert not shared and all(k == -1 for _, _, k in science)
        return
    assert len(shared) == (5 if mode == "short" else 8)
    dates = []
    for home, index, preceding in science:
        after = labels[preceding + 1] if preceding + 1 < len(labels) else stop
        dates.append((labels[preceding], after))
    if len(science) == 1:
        assert row["terminal"] == 0 and not terminal
        return
    assert row["terminal"] == 1 and terminal[0][0] > science[-1][1]
    assert dates[0][1] - dates[0][0] == 2
    if mode == "short":
        assert dates[-1][1] - dates[-1][0] == 4
        return
    # First two post-detection paired N turns calibrate X's independent L receiver.
    step = labels[3] - labels[2]
    assert step == 1
    assert all(
        date == labels[2] + (i - 2) * step for i, date in enumerate(labels) if i >= 2
    )
    first, second = (i for _, i, _ in science[:2])
    lap_rounds = sum(first < i <= second for i, _ in shared)
    assert lap_rounds == 3
    # Both incoming science payers are on the same side of N in C's own queue.
    order = roster[str(C)][1]
    assert (order.index(B) < order.index(N)) == (order.index(A) < order.index(N))
    held_rank = science[1][2] + lap_rounds
    held_lower = labels[2] + (held_rank - 2) * step
    assert science[2][2] == held_rank and dates[2] == (held_lower, held_lower + step)
    return dates


def main():
    parent = load(HERE.parent / "books.json.gz")
    for held in (False, True):
        data = load(HERE / ("held.json.gz" if held else "books.json.gz"))
        assert len(data) == (4 if held else 14)
        for label, row in data.items():
            pr, gap, source, mode = label.split("/")
            priority = int(pr)
            panel = next(
                p
                for p in parent["panels"]
                if p["priority"] == priority and p["gap"] == bool(int(gap))
            )
            roster = panel["roster"] | row["extra_roster"]
            original_words = panel["cases"][source]["frames"]
            expected = original_words
            if held:
                other = next(
                    p
                    for p in parent["panels"]
                    if p["priority"] != priority and not p["gap"]
                )
                roster[str(X)] = other["roster"][str(X)]
                expected = row["science"]
                assert len(expected) == len(original_words) == 17
                for new, old in zip(expected, original_words, strict=True):
                    assert (
                        original["read_books"](new, roster)[1]
                        == original["read_books"](old, panel["roster"])[1]
                    )
            dates = decode(row, roster, expected, mode)
            if dates:
                xp = 1 - priority if held else priority
                assert dates[0] == [(2, 4), (1, 3)][xp]
                latest = 8 + priority - xp
                assert dates[1:] == [(latest - 3, latest - 2), (latest, latest + 1)]
                if source == "plus":
                    print("C priority", priority, "X priority", xp, "X labels", dates)
    print(
        "Four held source/priority combinations passed. Spill changes the science books."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
