"""Audit the candidate before A is funded and follow the two subsequent payments."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
OLD = runpy.run_path(str(HERE.parent / "read.py"))
load, histories = OLD["BASE"]["load"], OLD["histories"]


def joined(frames):
    words = defaultdict(str)
    for frame in frames:
        for u, w in frame.items():
            words[u] += w
    return words


def prices(group, panel):
    sites = group["sites"]
    assert set(panel) == set(map(str, sites[6:12]))
    result = []
    for u in sites[6:12]:
        rows = panel[str(u)]
        assert len(rows) == 3
        first = rows[0][0]
        for j, (cost, door, v, receipt) in enumerate(rows):
            assert cost == first + j and door == (rows[0][1] + j) % 3
            assert group["roster"][str(u)][0][door] == v
            assert 3 <= receipt < 6 and group["roster"][str(v)][1][receipt-3] == u
        result.append(tuple((cost, v) for cost, _, v, _ in rows))
    return result


def trace(group, row, reference):
    """Mark the origin of each unique surplus. Keep mixed exits unresolved."""
    live = defaultdict(list)
    live[4] = [4, 4]
    names = group["sites"]
    # Transport the published Level 202 opening by the local rim direction.
    cursor = []
    for i, start in enumerate((0, 0, 1, 1, 0, 0)):
        base = reference["sites"]
        rim = group["roster"][str(names[i])][0].index(names[i+6])
        old = reference["roster"][str(base[i])][0].index(base[i+6])
        cursor.append((start + rim - old) % 3)
    sequence = []
    for stage, cuts in enumerate(([group["prefix"]], row["before"], row["after"])):
        if stage == 2 and cuts:
            assert not live[3]
            live[3] = [3, 3]
        for frame in cuts:
            assert set(frame) <= set(map(str, names[:12]))
            assert all(max(bytes.fromhex(w)) < 6 for w in frame.values())
            local = histories(group, frame)
            sends = {i: [v for issue, v in book if issue] for i, book in local.items()}
            senders = {i for i in sends if sends[i]}
            lane, = {names[i] % 2 for i in senders}
            assert senders == {i for i in live if i < 6 and live[i] and names[i] % 2 == lane}
            incoming = defaultdict(list)
            for i, targets in sends.items():
                if targets:
                    assert len(targets) == len(live[i]) <= 3
                    owner = live[i][0] if len(set(live[i])) == 1 else None
                    for v in targets:
                        assert group["roster"][str(names[i])][0][cursor[i]] == names[v]
                        cursor[i] = (cursor[i] + 1) % 3
                        incoming[v].append(owner)
                    live[i].clear()
            for v, origins in incoming.items():
                assert not live[v]
                live[v] = origins
            if 2 in local:
                sequence.extend(local[2])
    assert not any(live[i] for i in range(6))
    assert all(len(queue) <= 1 for queue in live.values())
    return {i-6: q[0] for i, q in live.items() if q}, tuple(sequence)


def compare_direct(data):
    """Compare the two v0.1 acquisitions at each paid cut, before decoding."""
    parallel = load(HERE.parent / "late_reference/books.json.gz")
    for ours, other in zip(data["202"], parallel["groups"], strict=True):
        assert ours["sites"][:12] == parallel["ring"] + parallel["rim"]
        # A drain has no issuing book. One roster retains its physical
        # address while the other records the sink as an empty slot.
        mapped = {
            u: [[None if v == 33358365 else v for v in out], inc]
            for u, (out, inc) in other["roster"].items()
        }
        assert ours["roster"] == mapped
        for key in ("early", "late"):
            row = ours["runs"][key]
            cuts = [ours["prefix"], *row["before"], *row["after"]]
            events = other["cases"]["direct/" + key]["events"]
            paid = [e for e in events if "words" in e]
            assert cuts == [e["words"] for e in paid]
            for prices_here, cut in ((ours["captured"], paid[0]), (row["final"], paid[-1])):
                for u, tasks in prices_here.items():
                    assert tasks == [[r[0], r[1], r[4], r[5]] for r in cut["panel"][u]]


def verify():
    data = load(HERE / "books.json.gz")
    prior = load(HERE.parent / "continuation.json.gz")
    isolated = load(HERE.parent / "books.json.gz")
    expected = {
        "early": {4: 4, 3: 3, 2: 3, 1: 4},
        "late": {4: 4, 3: 3, 2: 4, 1: 3},
        "off": {4: 4, 2: 4},
        "meeting": {4: 4, 3: 3, 2: None, 1: None},
    }
    assert set(data) == {"1", "202"}
    compare_direct(data)
    totals = Counter()
    for level, groups in data.items():
        assert len(groups) == 2
        orders = set()
        for g in groups:
            assert g["sites"] == prior[level]["sites"]
            prefix = histories(g, g["prefix"])
            assert prefix == {4: ((True, 5), (True, 10)), 5: ((False, 4),), 10: ((False, 4),)}
            original = isolated["groups"][0]["cases"]["B"][0]["cuts"][0]["entries"]
            assert prefix == histories(prior["202"], original)
            cold = prices(g, g["cold"])
            assert all([c for c, _ in row] == [2, 3, 4] for row in cold)

            def saved(panel):
                gains = {}
                for i, (before, now) in enumerate(zip(cold, prices(g, panel), strict=True)):
                    diff = set()
                    for (a, v), (b, u) in zip(before, now, strict=True):
                        assert u == v
                        diff.add(a - b)
                    assert diff in ({0}, {1})
                    if diff == {1}:
                        sign = 1 if i < 3 else -1
                        gains[i] = F(OLD["BASE"]["TASKS"][i].count(sign), 3)
                return gains

            high, low = OLD["NOMINAL"]
            assert saved(g["captured"]) == {4: low}
            assert set(g["runs"]) == set(expected)
            for key, row in g["runs"].items():
                assert len(row["before"]) == {"early": 0, "late": 4, "off": 4, "meeting": 1}[key]
                owners, choices = trace(g, row, prior["202"])
                assert owners == expected[key]
                final = saved(row["final"])
                assert final == ({4: low, 2: high} if key == "off" else
                                 {4: low, 2: high, 1: low, 3: high})
                if key == "meeting":
                    assert choices[2:] == ((True, 8), (True, 1))
                    orders.add(choices[:2])
                if key in ("early", "late"):
                    reference = "34" if key == "early" else "43"
                    words = joined([g["prefix"], *row["before"], *row["after"]])
                    published = joined(prior[level]["records"][reference]["science"])
                    assert histories(g, words) == histories(prior[level], published)
                    partner, = [i for i, payer in owners.items() if i < 3 and payer == 4]
                    totals[final[4], final[partner]] += 1
        assert orders == {((False, 1), (False, 3)), ((False, 3), (False, 1))}
    assert totals == {(low, low): 4, (low, high): 4}
    # With one pre-choice mass, at least one squared momentum discrepancy
    # is half the split of the two squared reference momenta or larger.
    assert (high - low) * (high + low) / 2 == F(5, 18)
    assert (high - low) / low == F(1, 2)
    assert (high**2 - low**2) / (2 * low) == F(5, 12)
    return totals


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("B's two possible deposit pairs after the same candidate capture", verify())
