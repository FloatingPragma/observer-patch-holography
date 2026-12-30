"""Decode a report locally at 35 and match its exact cause and costs through both links."""

from bisect import bisect_left
from collections import defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parent / "read.py"))
TRANSFER = run_path(str(HERE.parents[1] / "transfer.py"))
CLOCK = TRANSFER["PARTICLE"]["FINE"]
R, RELAY, END = 33, 52, 35


def audit(row, original, chart, mode):
    books = CLOCK["OLD"]["decode"](row["receipts"])
    pairs = CLOCK["CLOCK"]["tickets"](books, chart)
    erased = defaultdict(set)
    new_funds = set()
    original_at_33 = bytes.fromhex(original["books"][str(R)])
    qualifies = original_at_33.startswith(bytes((3, 4, 2, 0)))
    expected_source = qualifies and mode != "quiet33"
    expected_relay = expected_source and mode != "quiet52"

    def read_home(u):
        return books.get(u, b"")

    def trigger(u, target, expected, cost):
        purchase = row["turns"].get(str(u))
        assert bool(purchase) == expected
        if not purchase:
            return None
        cut, size = purchase
        assert size == cost and [cut, size] in row["grants"][str(u)]
        new_funds.add((u, cut, size))
        if u == R:
            assert cut == 4 and bytes(read_home(u)[:cut]) == bytes((3, 4, 2, 0))
        target_positions = []
        for i in range(cut, cut + size, 3):
            assert set(read_home(u)[i:i + 3]) == {0, 1, 2}
            for j in range(i, i + 3):
                v, k = pairs[u, j]
                assert j not in erased[u] and k not in erased[v]
                erased[u].add(j)
                erased[v].add(k)
                if v == target:
                    target_positions.append(k)
        assert target_positions == list(range(target_positions[0], target_positions[0] + size // 3))
        return target_positions

    at52 = trigger(R, RELAY, expected_source, 6)
    at35 = trigger(RELAY, END, expected_relay, 9)
    if expected_source:
        assert bytes(read_home(52)[at52[0]:at52[-1] + 1]) == bytes((3, 3))
    if expected_relay:
        # Both receipts at 52 really are paired to 33's two marked payments.
        assert row["turns"]["52"][0] == at52[-1] + 1
        assert bytes(read_home(35)[at35[0]:at35[-1] + 1]) == bytes((4, 4, 4))
    assert set(row["turns"]) == {str(u) for u, _, _ in new_funds}

    tag = 3 + chart[35][1].index(52)
    local = read_home(35)
    detected = bytes((tag,)) * 3 in local
    assert detected == expected_relay
    # Even a completely unaided reader at 35 can apply this test. Cross-home
    # books are used for the subsequent causal and noninterference audit.
    projected = {}
    for u, tape in books.items():
        previous = bytes(w for i, w in enumerate(tape) if i not in erased[u])
        if previous:
            projected[str(u)] = previous.hex()
    assert projected == original["books"]
    old_funds = defaultdict(list)
    for key, entries in row["grants"].items():
        u = int(key)
        for i, size in entries:
            if (u, i, size) not in new_funds:
                old_funds[key].append([i - bisect_left(sorted(erased[u]), i), size])
    assert dict(old_funds) == original["grants"]
    return detected, expected_source, local, at35, books, pairs


def measure():
    load = SOURCE["load"]
    early, later, matched = (load(HERE.parent / name) for name in
                             ("books.json.gz", "later.json.gz", "same_funding.json.gz"))
    chart = {int(k): v for d in (early, later, matched) for k, v in d["chart"].items()}
    assert chart[33] == [[52, 16, 54], [16, 52, 54]]
    assert chart[52] == [[79, 35, 33], [33, 35, 79]]
    collected = load(HERE / "books.json.gz")
    results = {}
    shorter_false = []
    expected = {(n, "early", x, "both") for n in ("gravity", "356", "358") for x in (0,1,3,4,6,7)}
    expected |= {(n, "late", x, "both") for n in ("gravity", "356", "358") for x in (0,3,4)}
    expected |= {(n, "late", 4, gate) for n in ("gravity", "356", "358") for gate in ("quiet33","quiet52")}
    assert set(collected) == {f"{n}/{when}/{x}/{gate}" for n, when, x, gate in expected}
    for key, trial in sorted(collected.items()):
        name, when, size, gate = key.split("/")
        originals = early["runs"][name] if when == "early" else (
            later["runs"][name] | matched["runs"][name])
        original = originals[size]
        yes, source, local, at35, books, pairs = audit(trial, original, chart, gate)
        should = when == "late" and (size == "4" or (name == "gravity" and size == "3"))
        assert yes == (should and gate == "both")
        assert source == (should and gate != "quiet33")
        if yes:
            credits = [(35, i) for i, w in enumerate(local) if w >= 3]
            assert at35 == ([4, 5, 6] if name == "gravity" else [1, 2, 3])
            expected_bounds = (0, 2) if name == "gravity" else (None, 1)
            assert TRANSFER["bracket"](books, pairs, (33, 3), credits) == expected_bounds
        if gate == "both" and not yes and bytes((4, 4)) in local:
            shorter_false.append(key)
        if name != "gravity" and size in ("3", "4"):
            assert local == bytes((4,)) * (4 if yes else 1)
        results[key] = yes
    assert set(shorter_false) == {f"{n}/early/{v}/both" for n in ("356","358") for v in (6,7)}
    for name in ("356", "358"):
        early_four = early["runs"][name]["4"]["books"]
        late_four = later["runs"][name]["4"]["books"]
        assert early_four["52"] == late_four["52"] == "0001020300"
        assert early_four["35"] == late_four["35"] == "04"
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    result = measure()
    print("All reported science books and all original grant dates reconstruct.")
    print("35's report is present on", [case for case in result if result[case]])
    print("Total trials:", len(result))
