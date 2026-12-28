"""Rebuild originals from both ends of each payment, without a simulator."""

from collections import defaultdict
from graphlib import TopologicalSorter
import gzip
from itertools import product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3] / "energy" / "guide_balance" / "reactions"))
from relay import tape_graph, past, strip  # noqa: E402

X, Y, W = 32670726, 32670751, 32670746
MID = 32670744, 32670748
INPUTS = 32670723, 32670725, 32670721


def load(file):
    return json.loads(gzip.decompress(file.read_bytes()))


def replay(row, chart, a):
    """A received union can write a new local original before missing pages are copied."""
    books = row["books"]
    deps, sent, got, clock = tape_graph(books, chart)
    words = {
        (int(u), k): w
        for u, r in books.items()
        for k, w in enumerate(bytes.fromhex(r), 1)
    }
    owner = {int(u): v for u, v in row["marks"].items()}
    mask = defaultdict(int, owner)
    pages = defaultdict(dict)
    incoming = {end: sent[key][0] for key, (end, _) in got.items()}
    logs = defaultdict(list)
    carried = {}
    readings = []
    pair = 3 if a == 0 else 5
    for e in TopologicalSorter(deps).static_order():
        u, _ = e
        op, mark = words[e] % 8, words[e] // 8
        if op < 3:
            assert mark == mask[u]
            carried[e] = pages[u].copy()
        else:
            new = mask[u] | mark
            if mask[u] != new and new.bit_count() == 2:
                assert new not in pages[u]
                pages[u][new] = [u, clock[e]]
            mask[u] = new
            for key, value in carried[incoming[e]].items():
                pages[u].setdefault(key, value)
            if u == W:
                readings.append(
                    dict(credit=clock[e], page=pages[W].get(pair), mask=mask[W])
                )
        logs[u].append((words[e], mask[u], pages[u].copy()))
    assert row["readings"] == readings
    assert row["chain"] == [pages[u].get(pair) for u in (MID[a], Y, W)]
    return logs, deps, got, clock


def main():
    base = load(HERE.parents[1] / "isolated_receiver" / "books.json.gz")
    earlier = load(HERE.parent / "books.json.gz")
    actual = load(HERE / "books.json.gz")
    control = load(HERE / "control.json.gz")
    assert len(actual["cases"]) == 30 and len(control["cases"]) == 6
    preserve = {}
    answers = {}
    legible = {}
    modes = ("relay", "local", "replace", "vacant", "late", "imitate")
    for mode, a, i in product(modes, range(2), range(3)):
        imitate = mode == "imitate"
        data = control if imitate else actual
        row = data["cases"][f"{mode}/{a}/{i}"]
        books = row["books"]
        marks = {int(k): v for k, v in row["marks"].items()}
        expected = {MID[0]: 2, MID[1]: 4}
        if mode != "local":
            expected[W if mode == "replace" else Y] = 8
        if imitate:
            expected.update({INPUTS[0]: 1, INPUTS[1]: 1})
            early, late = row["grants"]
            assert early == [
                base["opening"],
                base["shutter"][0],
                32670733 if i == 0 else MID[0],
                32670739 if i == 1 else MID[1],
            ]
            assert late == [INPUTS[a]]
        else:
            expected[X] = 1
            if mode == "vacant":
                old = earlier["cases"][f"1/{a}/{i}"]
                ref = old["cut"].copy()
                for u, w in old["flight"].items():
                    ref[u] = ref.get(u, "") + w
            else:
                timing = "delayed" if mode == "late" else "prompt"
                ref = base["cases"][f"{i}/{a}/silent/{timing}"]["books"]
            assert {k: strip(w) for k, w in books.items()} == ref
            assert all(w < 3 for w in bytes.fromhex(books[str(INPUTS[i])])[:3])
        assert marks == expected
        logs, par, got, clock = replay(row, data["roster"], a)
        open_e = got[base["opening"], W, 1][0]
        close_e = got[base["shutter"][-2], W, 1][0]
        assert clock[open_e] == 1 and open_e in past(par, close_e)
        assert clock[close_e] == (2 if mode in ("vacant", "late") else 3)
        assert books[str(W)] == preserve.setdefault((mode, a), books[str(W)])
        if mode == "vacant":
            assert (Y, W, 1) not in got and row["chain"] == [None] * 3
            assert len(row["readings"]) == 2 and all(
                e["page"] is None for e in row["readings"]
            )
            continue
        science = got[Y, W, 1][0]
        trigger = 3 if mode == "late" else 2
        assert clock[science] == trigger
        assert open_e in past(par, science)
        assert (
            (close_e in past(par, science))
            if trigger == 3
            else (science in past(par, close_e))
        )
        assert all(e["page"] is None for e in row["readings"][: trigger - 1])
        stamp = [MID[a], 1 + int(i == a)]
        y = [Y, 1] if mode in ("local", "replace") else stamp
        w = [W, 2] if mode == "local" else y
        assert row["chain"] == [stamp, y, w]
        assert row["readings"][trigger - 1]["page"] == w
        if imitate or mode == "relay":
            # Match the positive marked issue to the page-writing credit.
            # The initial burst, if it traversed this link, was silent.
            link = (INPUTS[a], MID[a], 1 + int(not imitate and i == a))
            arriving, bits = got[link]
            assert bits == 1 and clock[arriving] == stamp[1]
            assert arriving in past(par, science)
            issue = par[arriving][-1]
            assert issue[0] == INPUTS[a] and clock[issue] == int(not imitate)
            if not imitate:
                assert got[X, INPUTS[a], 1][0] in past(par, issue)
        if imitate:
            original = answers[a, i]
            for u in [Y, base["opening"], *base["shutter"]]:
                assert original[u] == logs[u], (u, mode, a, i)
            assert not any(u == X for u, _ in past(par, science))
            assert not any(u == X for u, _, _ in got)
            if a == 0:
                assert science in past(par, (X, 1)) and len(logs[X]) == 1
            else:
                assert not logs[X]
        elif mode == "relay":
            answers[a, i] = logs
            assert got[INPUTS[i], X, 1][0] in past(par, science)
            # Exhaust the receipt history underlying W's second credit.
            history = past(par, science)
            expected_past = {
                (base["opening"], W, 1),
                (INPUTS[i], X, 1),
                (X, INPUTS[a], 1),
                (INPUTS[a], MID[a], 1),
                (MID[a], Y, 1),
            }
            if i == a:
                expected_past.add((INPUTS[a], MID[a], 2))
            assert {
                link for link, (e, _) in got.items() if e in history
            } == expected_past
            legible[a, i] = row["readings"][1]["page"]
    assert [tuple(legible[a, i][1] for a in (0, 1)) for i in range(3)] == [
        (2, 1),
        (1, 2),
        (1, 1),
    ]
    assert all(
        legible[0, i] != legible[1, j] for i, j in product(range(3), repeat=2) if i != j
    )
    assert {
        (i, j)
        for i, j in product(range(3), repeat=2)
        if i != j and legible[0, i][1] == legible[1, j][1]
    } == {(0, 1), (1, 0), (1, 2), (2, 0)}
    print(
        "36 bilateral replays. All six substitute flights agree at Y, W and both shutter lines."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
