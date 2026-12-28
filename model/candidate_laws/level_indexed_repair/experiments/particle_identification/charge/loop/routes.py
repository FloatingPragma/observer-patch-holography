"""Resolve payment histories, and enumerate all matches of moving excesses within them."""

from collections import Counter, defaultdict
from itertools import product
from math import prod
from pathlib import Path
import argparse
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "return"))
from returns import GRID, packet, calibrate, read_meter, verify  # noqa: E402

L, R = GRID[1:]
X, Y = 32670726, 32670751
ARMS = ((X, 32670723, 32670744, Y), (X, 32670725, 32670748, Y))
STOPS = (32670746, 32670739)
TASKS = (32670741, 32670742)
SCHEDULES = ("joint", "LR", "RL")


def options(u, words, roster, grants):
    """Match paid excesses in local book order. A resident is never a source token."""
    doors, incoming = roster[str(u)]
    available = [(None, u)] if u in grants else []
    choices = [(available, {})]
    for k in (word % 8 for word in words):
        if k >= 3:
            for waiting, _ in choices:
                waiting.append((incoming[k - 3], u))
        else:
            ticket = (u, doors[k])
            choices = [
                (waiting[:j] + waiting[j + 1 :], {**matching, token: ticket})
                for waiting, matching in choices
                for j, token in enumerate(waiting)
            ]
    assert choices
    assert all(len(waiting) == int(u in STOPS) for waiting, _ in choices)
    return [matching for _, matching in choices]


def matchings(stages, roster, left, right, edges):
    # No directed working contact is used twice in these two-flight records.
    assert edges and set(edges.values()) == {1}
    books = defaultdict(bytearray)
    for stage in stages:
        for k, raw in stage["books"].items():
            books[int(k)].extend(bytes.fromhex(raw))
    grants = [u for stage in stages for u in stage["grants"]]
    assert sorted(grants) == sorted([left, right])
    # No later source was exercised on an earlier stage. Its first
    # available token can therefore be entered before reading its words.
    for i, stage in enumerate(stages):
        assert all(
            str(u) not in prev["books"] for u in stage["grants"] for prev in stages[:i]
        )
    choices = {u: options(u, b, roster, grants) for u, b in books.items()}
    outcomes = []
    for combination in product(*choices.values()):
        successor = {k: v for mapping in combination for k, v in mapping.items()}
        paths = []
        unused = set(edges)
        for launch in (left, right):
            token = (None, launch)
            path = [launch]
            while token in successor:
                token = successor[token]
                assert token[0] == path[-1]
                unused.remove(token)
                path.append(token[1])
            paths.append(tuple(path))
        assert not unused and {p[-1] for p in paths} == set(STOPS)
        assert all(
            p.count(X) == 1 and p[p.index(X) : p.index(X) + 4] in ARMS for p in paths
        )
        outcomes.append(tuple(paths))
    assert len(outcomes) == len(set(outcomes))
    return outcomes, {u: len(opts) for u, opts in choices.items() if len(opts) > 1}


def allocations(stages, parked):
    """Count all allocations if the resident may also pay, retaining its own identity."""
    stock = Counter(parked)
    factors = []
    for stage in stages:
        stock.update(stage["grants"])
        for key, raw in stage["books"].items():
            u = int(key)
            for w in bytes.fromhex(raw):
                if w % 8 < 3:
                    factors.append(stock[u])
                    stock[u] -= 1
                else:
                    stock[u] += 1
    return prod(factors)


def flow(path):
    """Net oriented edge uses, with the smaller name taken first."""
    counts = Counter()
    for u, v in zip(path, path[1:]):
        assert u != v
        counts[min(u, v), max(u, v)] += 1 if u < v else -1
    return counts


def difference(a, b):
    out = a.copy()
    out.subtract(b)
    return out


def compare(paths, q, offsets, roster, values):
    # Fix which source reaches each terminal and compare its two arm assignments.
    delta = difference(flow(ARMS[0]), flow(ARMS[1]))
    assert len(delta) == 6 and all(abs(x) == 1 for x in delta.values())
    for stop in STOPS:
        two = [pair for pair in paths if pair[0][-1] == stop]
        assert len(two) == 2
        one, other = sorted(two, key=lambda pair: pair[0][pair[0].index(X) + 1])
        assert difference(flow(one[0]), flow(other[0])) == delta
        assert difference(flow(other[1]), flow(one[1])) == delta
        assert [len(p) for p in one] == [len(p) for p in other]
        # Compute every coefficient of the relative phase independently.
        for edge in set(delta) | {e for p in (*one, *other) for e in flow(p)}:
            diff = sum(
                v * (flow(a)[edge] - flow(b)[edge])
                for v, a, b in zip(values, one, other)
            )
            assert diff == (values[0] - values[1]) * delta[edge]
    # Actual assay increments on these doors are a difference of site weights.
    for arm in ARMS:
        increments = []
        for u, v in zip(arm, arm[1:]):
            k = roster[str(u)][0].index(v)
            table = offsets.get(u, [0, 0, 0])
            measured = (table[(k + 1) % 3] - table[k]) % 3
            assert measured == (q.get(u, 0) - q.get(v, 0)) % 3
            increments.append(measured)
        assert sum(increments) % 3 == (q[X] - q.get(Y, 0)) % 3 == 2


def validate():
    d = packet(HERE / "books.json.gz")
    ref = packet(HERE.parent / "books.json.gz")
    for field in ("support", "sites", "outlets", "paths"):
        assert d[field] == ref[field]
    q, offsets = calibrate(d)
    assert (q, offsets) == calibrate(ref)
    assert set(d["shots"]) == {f"{r}/{m}" for r, m in product(range(2), range(3))}
    totals = Counter()
    files = {}
    grid = []
    for setting, cases in d["shots"].items():
        r, marks = map(int, setting.split("/"))
        roster = d["rosters"][r]
        for k, (doors, inputs) in roster.items():
            assert inputs == sorted(
                [v for v in doors if v // 2 % 257 != 139], reverse=bool(r)
            )
            if k in ref["rosters"][r]:
                assert [doors, inputs] == ref["rosters"][r][k]
        blank = read_meter(cases["blank"]["probe"], offsets)
        assert len(cases) == 37

        def inspect(name, batches, lit):
            case = cases[name]
            assert [s["grants"] for s in case["stages"]] == batches
            assert case["task"]["grants"] == list(STOPS)
            stock, last = Counter(d["parked"]), {}
            counts = Counter()
            for stage in case["stages"]:
                sent, loss = verify(stage, roster, stock, last)
                assert not loss
                for (u, v, _), n in sent.items():
                    counts[u, v] += n
            assert tuple(stock[u] for u in STOPS) == lit
            sent, loss = verify(case["task"], roster, stock, last)
            assert not loss and sum(sent.values()) == sum(lit)
            labels = []
            for u, v, on in zip(STOPS, TASKS, lit):
                assert all(str(v) not in s["books"] for s in case["stages"])
                words = bytes.fromhex(case["task"]["books"].get(str(v), ""))
                assert len(words) == on
                if on:
                    k, tag = words[0] % 8, words[0] // 8
                    assert (
                        k >= 3
                        and roster[str(v)][1][k - 3] == u
                        and sent[u, v, tag] == 1
                    )
                    labels.append(tag)
            assert all(stock[u] == 1 for u in offsets)
            verify(case["probe"], roster, stock, last)
            return counts, labels, (read_meter(case["probe"], offsets) - blank) % 3

        for name, grants, lit in (
            ("blank", [], (0, 0)),
            ("first", [STOPS[0]], (1, 0)),
            ("last", [STOPS[1]], (0, 1)),
            ("deposit", list(STOPS), (1, 1)),
        ):
            assert inspect(name, [grants] if grants else [], lit)[2] == 0
        singles = {}
        for u in (*L, *R):
            _, _, v = inspect(str(u), [[u]], (1, 0))
            assert v == q.get(u, 0)
            singles[u] = v
        for left, right in product(L, R):
            reference = None
            weights = (singles[left], singles[right])
            for i, schedule in enumerate(SCHEDULES):
                batches = ([[left, right]], [[left], [right]], [[right], [left]])[i]
                key = f"{left}/{right}/{schedule}"
                edges, tags, value = inspect(key, batches, (1, 1))
                assert value == sum(weights) % 3
                if i == 0:
                    reference = edges
                assert edges == reference and sum(edges.values()) == 29
                stages = cases[key]["stages"]
                assert allocations(stages, d["parked"]) == (
                    9 * 2**27 if i == 0 else 2**29
                )
                paths, ambiguous = matchings(stages, roster, left, right, edges)
                if i == 0:
                    assert ambiguous == {X: 2, Y: 2} and len(paths) == 4
                    assert all(p.index(X) == 10 for pair in paths for p in pair)
                    compare(paths, q, offsets, roster, weights)
                    totals["equal" if weights[0] == weights[1] else "distinct"] += 1
                    if setting == "0/0":
                        grid.append(
                            dict(
                                inputs=[left, right],
                                singles=weights,
                                assay=value,
                                difference=(weights[0] - weights[1]) % 3,
                            )
                        )
                else:
                    assert ambiguous == {} and len(paths) == 1
                    assert paths[0][0][-1] == STOPS[i - 1]
                assert tags == (
                    [0, 0]
                    if marks == 0
                    else [
                        [3, 1, 2][i] if i or marks == 1 else 7,
                        3 if marks == 1 else 7,
                    ]
                )
                totals[schedule] += 1
                # Withhold every earlier and later assay book. Include all science and
                # task words from the common intake, both arms and their witnesses.
                common = {u for arm in ARMS for u in arm} | set(STOPS) | set(TASKS)
                projection = {
                    str(u): "".join(
                        s["books"].get(str(u), "")
                        for s in (*stages, cases[key]["task"])
                    )
                    for u in sorted(common)
                }
                k = f"{setting}/{schedule}"
                assert files.setdefault(k, projection) == projection
    assert totals == {"equal": 18, "distinct": 36, "joint": 54, "LR": 54, "RL": 54}
    assert {(case["assay"], case["difference"]) for case in grid} == set(
        product(range(3), repeat=2)
    )
    return dict(pairCounts=dict(totals), sourceGrid=grid, sharedBooks=files)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    opt = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    result = validate()
    report = HERE / "readings.json"
    raw = json.dumps(result, indent=2) + "\n"
    if opt.record and not report.exists():
        report.write_text(raw)
    assert report.read_text() == raw
    print("Joint and serial pairs", result["pairCounts"])
