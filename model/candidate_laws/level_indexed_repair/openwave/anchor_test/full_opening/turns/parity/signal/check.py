"""Native delivered clock marks on the same 38 single releases and probes."""

from dataclasses import replace
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "check.py"))
ROOT = P["HERE"]
LAB = run_path(str(ROOT / "acquire.py"))
READERS = (11, 35, 3)
WAITS = {99: 28, 100: 12, 101: 0}


def sample(parent, g, reverse, archived):
    bank = LAB["reserve"](parent, [g, 18])
    cuts = list(map(int, (parent.credit + parent.debit)[:38]))
    marks, journal = {}, {}
    LAB["advance_reserved"](bank, [g], limit=0)
    # Read the local maxima after each receipt and before the next paid issue.
    # Idle calls leave no record. Never price them or use their number as a clock.
    while not bank.settled:
        before = bank.credit.copy()
        bank.advance(limit=1, reverse=reverse)
        changed = (bank.credit > before).nonzero()[0]
        assert len(changed) <= 1
        if not len(changed):
            continue
        u = int(changed[0])
        if u not in (0, 3, 6):
            continue
        j = int(bank.credit[u])
        marks[u, j] = tuple(map(int, bank.known[u]))
        if (u, j) == (0, 102) or ((u, j) == (3, 98) and bank.a.bea == 3):
            event = list(bank.journal(u))[-1]
            assert event["kind"] == "credit" and event["clock"]["credit"] == j
            journal[u] = event["latestForeignCredit"]
            assert journal[u] == marks[u, j][int(u == 0)]
    for i in (0, 1):
        if i:
            LAB["advance_reserved"](bank, [18], reverse=reverse)
        assert (
            bank.settled
            and int(bank.stock[bank.a.sink]) == int(parent.stock[parent.a.sink]) + i + 1
        )
        words = {}
        for u, n in enumerate(cuts):
            w = bank.words(u)[n:].tobytes()
            if w:
                words[str(u)] = w.hex()
                cuts[u] += len(w)
        assert [int(bank.progress[0]) % 2, words] == archived[i]
    if bank.a.bea == 3 and g in (4, 9, 28):
        journal["control"] = list(bank.journal(3))
    return marks, journal


def survey(archives, flip, reverse):
    a = LAB["prepare"](0, placement=1, seed=5007, stock=4, reverse_priority=flip)
    assert a.bea == 11
    # The archived matcher labels collection 38, after the 38 working stations.
    doors = [[38 if v == a.sink else v for v in row] for row in a.near.tolist()]
    banks = {
        peer: LAB["Settlement"](replace(a, bea=peer)).advance(reverse=reverse)
        for peer in READERS
    }
    initial = banks[11]
    assert tuple(map(int, initial.credit[[0, 3, 6, 12, 35]])) == (101, 97, 93, 91, 54)
    for b in banks.values():
        assert b.settled
        assert all((b.words(u) == initial.words(u)).all() for u in range(38))
    single = {p[0]: records for p, records in archives if len(p) == 1}
    assert set(single) == set(range(38))
    results = []
    controls = []
    for g, records in single.items():
        samples = {peer: sample(b, g, reverse, records) for peer, b in banks.items()}
        path = P["TURNS"]["read_grant"](records[0][1], g, doors, a.priority.tolist())
        turns = list(zip(path, path[1:], path[2:]))
        head = next((x for x, y in zip(path, path[1:]) if y == 6), None)
        if (3, 6, 9) not in turns:
            assert head != 21
            continue
        assert turns.count((3, 6, 9)) == 1
        bridge = turns.index((3, 6, 9)) + 1
        assert path[bridge - 3 : bridge + 2] == [3, 0, 3, 6, 9]
        assert path[1:bridge].count(0) == 1
        credit = 93 + path[1 : bridge + 1].count(6)
        first = next(x for x, y in zip(path, path[1:]) if y == 12)
        w = samples[35][1][0]
        assert samples[35][0][6, credit] == (102, w)
        assert first == (15 if w > 54 else 3)
        row = dict(grant=g, first_at_12=first, W_at_Ada102=w, bridge_credit6=credit)
        if g in (4, 9, 28):
            controls.append(samples[3][1]["control"])
            assert samples[3][1][3] == 101
            arrivals = [i for i, u in enumerate(path) if u == 3]
            assert arrivals[1] - arrivals[0] == {4: 6, 9: 12, 28: 2}[g]
        if head == 21:
            assert path[1:bridge].count(3) == 3 and credit == 95
            assert all(
                [r[1].get(str(u)) for r in records]
                == [r[1].get(str(u)) for r in single[21]]
                for u in set(P["TAIL"])
            )
            # Choose the mark already stored on 3's own clock before deciding at 100.
            mark = samples[3][1][3]
            for marks, _ in samples.values():
                assert marks[6, 94][0] == marks[3, 98][0] == mark
            normal = samples[11][0]
            assert normal[6, 95] == (102, 99)
            first3 = path.index(3)
            assert path[first3 - 2 : first3 + 1] == [21, 6, 3]
            seen28 = [u for u, v in zip(path[:first3], path[1 : first3 + 1]) if v == 35]
            assert seen28 == ([28] if mark == 101 else [])
            lengths = P["readings"](path, [1] * (len(path) - 1))
            assert (
                lengths
                == {
                    99: ((14, 2), (12, 4), 3),
                    100: ((10, 2), (24, 4), 3),
                    101: ((2, 2), (28, 4), 3),
                }[mark]
            )

            def test(waits):
                return P["readings"](path, [1] + [1 + waits.get(t, 0) for t in turns])

            old = test({(3, 12, 3): 12, (3, 6, 9): 28 if w <= 54 else 0})
            assert old[:2] == (
                ((10, 2), (52, 4)) if mark == 100 else ((14, 2), (40, 4))
            )
            new = test({(3, 12, 3): 12, (10, 1, 10): 4, (0, 3, 6): WAITS[mark]})
            assert new == ((14, 2), (40, 4), 3 + WAITS[mark])
            row.update(
                Ada_at_3_98=mark,
                default_at_6_94=list(normal[6, 94]),
                W_payers=seen28,
                first_gaps=[lengths[0][0], lengths[1][0]],
            )
        results.append(row)
    assert [r["grant"] for r in results] == [4, 6, 9, 21, 22, 28, 31, 35, 36]
    assert [r["grant"] for r in results if "first_gaps" in r] == [
        21,
        22,
        28,
        31,
        35,
        36,
    ]
    assert controls[0] == controls[1] == controls[2]
    return results


def audit():
    P["audit"]()
    archives = json.loads(decompress((ROOT / "books.json.gz").read_bytes()))
    runs = [
        survey(arch, flip, rev)
        for flip, arch in enumerate(archives)
        for rev in (False, True)
    ]
    assert len(runs) == 4 and all(result == runs[0] for result in runs)
    return json.dumps(runs[0], indent=2) + "\n"


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record only creates an absent receipt.")
    result = audit()
    path = HERE / "SIGNAL.json"
    if sys.argv[1:]:
        with path.open("x") as f:
            f.write(result)
    assert path.read_text() == result
    print("All 38 grants match on 3 instruments, both priorities and both traversals.")
    print("9 turns, 6 shared clock words, both controls reproduced.")
