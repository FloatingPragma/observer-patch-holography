"""Audit the native paid tickets, carry predictions and generated permutations."""

import argparse
from collections import deque
import gzip
from itertools import product
import json
from math import factorial, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T, S = 1574, 1573
STATES = tuple(product(range(3), repeat=2))
GATES = {"A": (T, S), "B": (S, T)}


def step(key, xy):
    x, y = xy
    if key == "A":
        return (x + 1) % 3, (y + int(x == 0)) % 3
    return (x + int(y == 0)) % 3, (y + 1) % 3


def permutation_check(transitions):
    moves = [tuple(STATES.index(transitions[key][z]) for z in STATES) for key in GATES]
    for g in moves:
        at, visited = 0, set()
        while at not in visited:
            visited.add(at)
            at = g[at]
        assert at == 0 and len(visited) == 9
    identity = tuple(range(9))
    seen, pending = {identity}, deque([identity])
    while pending:
        p = pending.popleft()
        for g in moves:
            q = tuple(g[i] for i in p)
            if q not in seen:
                seen.add(q)
                pending.append(q)
    assert len(seen) == factorial(9) // 2


def check(catch):
    old = run_path(str(catch / "read.py"))
    q, _ = old["OLD"]["chart"]()
    _, originals = old["load"]("triples")
    weights = [w for _, w in old["meters"](q)]
    archive = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    doors = {int(k): v for k, v in archive["neighbours"].items()}
    assert doors == {T: [1571, 1573, 1569], S: [834, 1574, 1596]}
    assert set(archive["cases"]) == set(map(str, originals))
    transitions = {"A": {}, "B": {}}
    signature = {}
    opening_debits, opening_credits, opening_doors = {}, {}, {}
    count = 0
    for name, case in archive["cases"].items():
        donor = int(name)
        history = originals[donor]
        path, dates, *_ = old["LOCAL"]["flight"](history, q)
        n = case["through"]
        assert (n, path[n - 1 : n + 1], dates[n - 1]) == (
            history["through"],
            [1571, T],
            (2322, 2320),
        )
        digit = 3 * old["TRIPLES"][n].index(donor)
        assert all(w[donor] == digit for w in weights)
        trials = case["trials"]
        base_words = {
            (w, m) for w in ("AB", "BA") for m in ("capture", "grant", "held")
        }
        if donor == 1838:
            base_words.update(
                (w, "grant") for w in ("A", "B", "AAA", "BBB", "A" * 9, "B" * 9)
            )
        assert set(trials) == {
            f"{i}{j}/{w}/{m}"
            for i, j in product(range(1, 4), repeat=2)
            for w, m in base_words
        }
        comparisons = {}
        for name, trial in trials.items():
            setting, word, mode = name.split("/")
            i, j = map(int, setting)
            entries = [
                *trial["prep"],
                *(t for stage in trial["stages"] for t in stage),
                *trial["readout"],
            ]
            assert trial == archive["cases"]["1838"]["trials"][name]
            debit, credit = {}, {}
            for ticket in entries:
                if len(ticket) == 1:
                    continue
                u, v, out, inc, d, c = ticket
                assert (out // 8, inc // 8) == (31, 31)
                assert v == doors[u][out % 8] and 3 <= inc % 8 < 6
                if u in debit:
                    assert d == debit[u] + 1
                else:
                    assert opening_debits.setdefault(u, d - 1) == d - 1
                    assert opening_doors.setdefault(u, out % 8) == out % 8
                if v in credit:
                    assert c == credit[v] + 1
                else:
                    assert opening_credits.setdefault(v, c - 1) == c - 1
                debit[u], credit[v] = d, c

            assert [t[0] for t in trial["prep"]] == [T] * i + [S] * j
            assert [t[0] for t in trial["readout"]] == [T, S]
            # Each physical port numbered 1 reaches the other laboratory.
            # Report in coordinates where 0 means the next issue reaches it.
            start = tuple(
                t[2] % 8 % 3 for t in (trial["prep"][i - 1], trial["prep"][-1])
            )
            xy = start
            first_a = True
            for gate, stage in zip(word, trial["stages"], strict=True):
                u, v = GATES[gate]
                assert [e[0] for e in stage] == [u, v]
                if gate == "A" and first_a and mode == "held":
                    assert stage == [[u], [v]]
                else:
                    assert len(stage[0]) == 6 and (len(stage[1]) == 6) == (
                        stage[0][1] == v
                    )
                    coord = xy if u == T else xy[::-1]
                    assert stage[0][2] % 8 == (coord[0] + 1) % 3
                    if len(stage[1]) == 6:
                        assert stage[1][2] % 8 == (coord[1] + 1) % 3
                    xy = step(gate, xy)
                if gate == "A":
                    first_a = False
            result = tuple((t[2] % 8 - 1) % 3 for t in trial["readout"])
            assert xy == result
            if len(word) == 1:
                transitions[word][start] = result
            if len(word) == 9:
                assert start == result
            if word == "AAA":
                assert result == (start[0], (start[1] + 1) % 3)
            if word == "BBB":
                assert result == ((start[0] + 1) % 3, start[1])
            if word in ("AB", "BA"):
                comparisons[start, word, mode] = result
                expected = signature.setdefault((start, word, mode), result)
                assert expected == result
                assert (
                    trials[f"{setting}/{word}/capture"]
                    == trials[f"{setting}/{word}/grant"]
                )
            count += 1
        for mode in ("held", "capture", "grant"):
            different = {
                xy
                for xy in STATES
                if comparisons[xy, "AB", mode] != comparisons[xy, "BA", mode]
            }
            assert different == (set() if mode == "held" else {(0, 0), (2, 0), (0, 2)})
    assert set(opening_debits) == set(opening_doors) == {T, S}
    assert set(opening_credits) == set(doors[T] + doors[S])
    permutation_check(transitions)
    assert count == 540
    assert archive["cases"]["1838"]["trials"]["31/AB/capture"]["readout"] == [
        [1574, 1569, 250, 252, 2327, 2344],
        [1573, 834, 248, 253, 2296, 2292],
    ]
    assert archive["cases"]["1838"]["trials"]["31/BA/capture"]["readout"] == [
        [1574, 1571, 248, 251, 2328, 2321],
        [1573, 1596, 250, 251, 2295, 2248],
    ]
    print(
        f"{count} trials, 9 donors, 3/9 order-sensitive settings, A_9 on nine readouts."
    )
    print(
        f"Conditional neighboring-port lower bound {sqrt(3 * (1 - 1 / sqrt(5)) / 2):.6f}."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--catch", type=Path, default=HERE.parent)
    assert __debug__
    check(parser.parse_args().catch)
