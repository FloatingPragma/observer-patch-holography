"""Read the archived local books, with launch and opening labels withheld from the classifier."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "read.py"))
ROOTS = PARENT["ORIGINAL"]["roots"]


def load(where, level):
    return json.loads(gzip.decompress((where / f"level{level}.json.gz").read_bytes()))


def follow(chart, hands, stock, register_books):
    sent, heard, word = Counter(), Counter(), {}
    for key, tape in register_books.items():
        u = int(key)
        assert 0 <= u < len(chart)
        word[u] = []
        for letter in bytes.fromhex(tape):
            assert 0 <= letter < 6
            if letter < 3:
                assert letter == hands[u] and stock[u] > 1
                v = chart[u][0][letter]
                hands[u] = (letter + 1) % 3
                stock[u] -= 1
                sent[u, v] += 1
                word[u].append(v)
            else:
                v = chart[u][1][letter - 3]
                stock[u] += 1
                heard[v, u] += 1
            assert v is not None
    assert sent == heard
    return sent, word


def catchers_only(chart, arm):
    """Decode each response from the six catcher books with no source or guide labels."""
    exits = []
    for stage in arm["returns"]:
        endpoints = []
        for u in range(6, 12):
            for x in bytes.fromhex(stage.get(str(u), "")):
                if x >= 3:
                    assert chart[u][1][x - 3] == u - 6
                    endpoints.append(u - 6)
        assert len(endpoints) <= 1
        exits.append(endpoints[0] if endpoints else None)
    return exits


def verify_trial(before, chart, h, case, swap=False, blank=False):
    mode = "replacement" if swap else "retained"
    arm = case if blank else case[mode]
    stock = [int(i < 18) for i in range(len(chart))]
    hands = [0] * len(chart)
    for i, x in enumerate(h):
        hands[i] = (chart[i][0].index((i - 1) % 6) + x) % 3
        hands[i + 6] = (chart[i + 6][0].index(i) - int(swap and i == 0)) % 3
        hands[i + 12] = chart[i + 12][0].index(i + 6)
        stock[i + 12] += 84
    if not blank:
        stock[0] += 1
    follow(chart, hands, stock, before)
    assert stock[:12] == [1] * 6 + [29 + int(not blank)] + [29] * 5
    original = hands.copy()
    sent, _ = follow(chart, hands, stock, arm["cleanup"])
    assert {u for u, _ in sent} == set(range(12))
    assert all(sent[u, v] == 14 for u in range(12) for v in chart[u][0])
    assert hands == original and stock[:12] == [1] * 6 + [1 + int(not blank)] + [1] * 5
    if swap or blank:
        assert arm["refused"] == [8] * 12
    if swap:
        outgoing = chart[6][0][hands[6]]
        assert outgoing >= 12
        assert follow(chart, hands, stock, arm["export"])[0] == {(6, outgoing): 1}
        assert stock[:12] == [1] * 12 and arm["parked"] == [{}] * 5
        stock[6] += 1
    start = (stock[:12], hands[:12])
    for book in arm["returns"]:
        loaded = [i for i, v in enumerate(stock[:12]) if v > 1]
        if not loaded:
            assert not book
            continue
        (u,) = loaded
        assert 6 <= u < 12 and stock[u] == 2
        sent, remaining = follow(chart, hands, stock, book)
        assert sum(sent.values()) > 0
        steps = 0
        while True:
            u = remaining[u].pop(0)
            steps += 1
            if u >= 6:
                break
        assert steps == sum(sent.values()) and not any(remaining.values())
    # Each motor still holds its share of the cleared pilot work and pays
    # its 29th same-door mark without buying another grant.
    assert follow(chart, hands, stock, arm["close"])[0] == {
        (12 + i, 6 + i): 1 for i in range(6)
    }
    return start


def read(level):
    data = load(HERE, level)
    chart = data["chart"]
    arch = load(HERE.parent, level)
    assert data["names"][: len(arch["names"])] == arch["names"]
    for u, sides in enumerate(arch["chart"]):
        for i in range(2):
            assert all(
                x is None or x == y for x, y in zip(sides[i], chart[u][i], strict=True)
            )

    def history(index):
        return {
            str(i): arch["pages"][v]
            for i, v in enumerate(arch["books"][index])
            if arch["pages"][v]
        }

    roots = ROOTS()
    assert len(roots) == 320
    assert len(data["names"]) == len(chart) == len(set(data["names"]))
    captures = [PARENT["decode"](v, arch)[1] for v in arch["books"]]
    required = {
        (j, k)
        for j, r in enumerate(arch["cases"])
        for k in ("early", "late")
        if captures[r[k][0]] == [(0, 14)]
    }
    enrolled = {(r["opening"], r["launch"]) for r in data["cases"]}
    assert enrolled == required and len(required) == len(data["cases"]) == 89
    counter = [Counter() for _ in range(6)]
    early_receivers = [5, 4, 3, 2, 1]
    last_rival = []
    comparisons = {}
    for case in data["cases"]:
        retained, replace = case["retained"], case["replacement"]
        outputs = catchers_only(chart, retained)
        assert retained["close"] == replace["close"]
        assert retained["returns"] == replace["returns"] and outputs == catchers_only(
            chart, replace
        )
        opening, launch = case["opening"], case["launch"]
        comparisons[opening, launch] = outputs
        prefix = history(arch["cases"][opening][launch][0])
        start = verify_trial(prefix, chart, roots[opening], case)
        assert start == verify_trial(prefix, chart, roots[opening], case, swap=True)
        for k, bin in enumerate(counter):
            if outputs[:k] == early_receivers[:k]:
                bin[launch] += 1
        if outputs[:4] == early_receivers[:4] and launch == "late":
            last_rival.append((opening, outputs[-1]))
    assert [b["early"] for b in counter] == [1] * 6
    assert [b["late"] for b in counter] == [88, 33, 12, 4, 1, 0]
    assert last_rival == [(286, 0)]
    (first,) = [r for r in data["cases"] if r["launch"] == "early"]
    rivals = [r for r in data["cases"] if r["launch"] == "late"]

    def local_word(r, u):
        return b"".join(
            bytes.fromhex(book.get(str(u), "")) for book in r["retained"]["returns"]
        )

    for u, issue in ((6, True), (7, False)):
        local = local_word(first, u)
        assert len(local) == 1 and (local[0] < 3) == issue
        assert all(local_word(r, u) != local for r in rivals)
    (control,) = [r for r in rivals if r["opening"] == 286]
    assert control["retained"]["returns"][:4] == first["retained"]["returns"][:4]
    verify_trial(history(arch["blank"]), chart, roots[0], data["blank"], blank=True)
    assert data["blank"]["returns"] == [{}] * 5
    for k in range(6):
        columns = {"early": Counter(), "late": Counter()}
        for j, row in enumerate(arch["cases"]):
            for launch, column in columns.items():
                (first,) = captures[row[launch][0]]
                # Keep the original cell and add one measured bit at the sole overlap.
                flag = None
                if first == (0, 14):
                    flag = comparisons[j, launch][:k] == early_receivers[:k]
                column[first, flag] += 1
        early, late = columns.values()
        assert early.total() == late.total() == 320
        overlap = early.keys() & late.keys()
        weights = [(early[cell], late[cell]) for cell in overlap]
        assert weights == ([(1, counter[k]["late"])] if k < 5 else [])
    print(
        f"Level {level}. Matching late preparations after each return: {[b['late'] for b in counter]}."
    )
    print(
        "All 89 replacements give the same later compact words as their original. No echo in either blank."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for level in (1, 202):
        read(level)
