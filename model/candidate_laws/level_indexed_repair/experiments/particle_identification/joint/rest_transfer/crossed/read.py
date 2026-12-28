"""Independently recover clocks, directed work, and the calibrated ternary inventory."""

from collections import Counter
from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
old = runpy.run_path(str(HERE.parent / "probe/read.py"))
book, q, decode = old["book"], old["q"], old["decode"]


def word(frames, site):
    return "".join(f.get(str(site), "") for f in frames)


def compare_counts(a, b, modulus=0):
    delta = {v: a[v] - b[v] for v in a.keys() | b.keys()}
    if modulus:
        delta = {v: n % modulus for v, n in delta.items()}
    return {v: n for v, n in delta.items() if n}


def score(file, original):
    data = book(HERE / file)
    parent = book(HERE.parent / "probe/books.json.gz")
    assert data["guides"] == parent["guides"] and len(data["cases"]) == 96
    local = Counter()
    by_sign = Counter()
    signatures = {}
    for i, g in enumerate(data["guides"]):
        s, u, t = g[:3]
        assert {q[s], q[t]} == {1, 2} and not q.get(u)
        for priority, label in product(range(2), ("S", "T")):
            roster = data["rosters"][priority]
            source = s if label == "S" else t
            live = []
            for rest, sham in product(range(2), repeat=2):
                case = data["cases"][f"{i}/{priority}/{label}/{rest}/{sham}"]
                frames, x, d, r = (
                    case[k] for k in ("prefix", "x", "receiver", "pilot")
                )
                assert len({s, u, t, x, d, r}) == 6 and not q.get(x)
                assert list(case["grants"]).count(x) == 3 and len(case["grants"]) == 6
                assert not word(frames, d) and not word(frames, r)
                if not original:
                    visible = roster[str(d)][0]
                    assert s not in visible and t not in visible
                    assert [v for v in visible if word(frames, v)] == [x]
                slots = roster[str(x)][0]
                xu = slots.index(u)
                assert word(frames, x) == bytes([(xu - 1) % 3, xu]).hex()
                assert slots[(xu + 1) % 3] == d
                if not sham and label == "S":
                    assert (
                        frames == parent["cases"][f"{i}/{priority}/{rest}/B"]["prefix"]
                    )
                traffic, clock = Counter(), Counter()
                for frame in frames:
                    assert clock[u] < 2
                    decode(frame, roster, traffic, clock)
                assert clock[u] == (1 if sham else 2)
                assert clock[x] == 0 and traffic[x, u] == 1
                holdings = Counter(case["grants"])
                if not sham:
                    assert traffic[source, u] == 1
                    assert holdings == {x: 3, source: 3}
                    holdings[source] += rest
                else:
                    assert not any(q.get(v) for v in holdings)
                    assert sum(traffic.values()) == 2
                signed = Counter({v: n * q.get(v, 0) for v, n in holdings.items()})
                for (v, w), n in traffic.items():
                    holdings[v] -= n
                    holdings[w] += n
                    signed[v] -= n * q.get(w, 0)
                    signed[w] += n * q.get(w, 0)
                if sham:
                    assert signed[u] % 3 == 0
                else:
                    live.append((holdings, signed))
                # Native task challenges on fresh copies. Both ends give the
                # three door prices, including the next paid task after zero cost.
                first = (
                    source
                    if rest
                    else roster[str(u)][0][(roster[str(u)][0].index(source) + 1) % 3]
                )
                doors = roster[str(u)][0]
                observed_price = []
                for j, (cost, v, uc, vc, out, inc) in enumerate(case["before"]):
                    assert v == doors[(doors.index(first) + j) % 3] == doors[out]
                    assert roster[str(v)][1][inc - 3] == u
                    assert uc == clock[u] and vc == clock[v] + 1 + j // 3
                    assert cost == max(0, j - rest)
                    observed_price.append((v, cost))
                assert len(observed_price) >= 4 and holdings[u] + 1 == 2 + rest
                expected = (
                    ([2, 2, 1] if label == "S" else [2, 1, 1])
                    if rest
                    else ([2, 1, 1] if label == "S" else [1, 1, 1])
                )
                for split, predicted in enumerate(expected, 1):
                    branch, clocks = traffic.copy(), clock.copy()
                    observed = []
                    rounds = case["queries"][str(split)]
                    assert [step[0] for step in rounds] == [u] * split + [x, r] + [
                        u
                    ] * (3 - split) + [x]
                    for v, status, events in rounds:
                        delta = Counter()
                        logs = decode(events, roster, delta, clocks)
                        if status == 8:
                            assert not events and v == x
                        else:
                            assert status == 0 and sum(delta.values()) == 1
                            assert next(iter(delta))[0] == v
                        observed.extend(logs[d])
                        branch.update(delta)
                    assert [k for k, v, c in observed] == ["in", "in"]
                    assert {v for k, v, c in observed} == {r, x}
                    rank = next(c for k, v, c in observed if v == x)
                    assert rank == predicted and clocks[x] == 1
                    assert (
                        branch[u, x] - traffic[u, x]
                        == branch[x, d] - traffic[x, d]
                        == 1
                    )
                    assert branch[r, d] - traffic[r, d] == 1
                    signatures[i, priority, label, rest, sham, split] = word(
                        [a[2] for a in rounds], d
                    )
                    if not sham and split == 2 and rest:
                        by_sign[q[source], rank] += 1
            h, signed = [
                compare_counts(live[1][j], live[0][j], 3 if j else 0) for j in range(2)
            ]
            localized = h == {u: 1} and signed == {u: q[source]}
            local[label, localized] += 1
    for (i, p, label, rest, sham, split), raw in signatures.items():
        assert raw == signatures[i, p, label, rest, 1 - sham, split]
    assert by_sign == {(a, rank): 6 for a, rank in product((1, 2), repeat=2)}
    assert local["S", True] == 12
    assert local["T", not original] == 12
    print(
        file,
        "localized signed/work pairs",
        sorted(local.items()),
        "rank by sign",
        sorted(by_sign.items()),
    )
    return signatures


if __name__ == "__main__":
    assert score("original-guide.json.gz", True) == score("books.json.gz", False)
    print("576 challenged runs; all live and direct-sham receiver words agree.")
