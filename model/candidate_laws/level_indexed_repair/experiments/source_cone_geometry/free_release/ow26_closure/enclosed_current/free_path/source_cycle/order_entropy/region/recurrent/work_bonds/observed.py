"""Pair the final issues and opposing receipts independently of the work forecast."""

from collections import Counter
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
BONDS = ((1, 2), (1, 4), (1, 6), (2, 9))
BUYERS = (1, 2, 4, 6, 9)


def reading(books, homes, roster, buyers, bonds, sink):
    outgoing, incoming = {}, {}
    counts = Counter()
    last = {}
    for u, tape in zip(homes, books, strict=True):
        doors, priority, _ = roster[str(u)]
        debit = credit = 0
        last_side = None
        for version, op in enumerate(bytes.fromhex(tape), 1):
            assert 0 <= op < 6
            if op < 3:
                assert last_side is None or op == (last_side + 1) % 3
                last_side = op
                debit += 1
                counts[u, op] += 1
                last[u] = (u, op, counts[u, op])
                outgoing[last[u]] = (version, debit)
            else:
                v = priority[op - 3]
                assert v >= 0
                credit += 1
                if str(v) in roster:
                    side = roster[str(v)][0].index(u)
                    counts["recv", v, side] += 1
                    incoming[v, side, counts["recv", v, side]] = (version, credit)
        # Every enrolled home started with one resident and ends with one.
        assert debit - credit == int(u in buyers)

    for u in buyers:
        assert u in last
        # Every incident issue and acceptance has a matching local opposite.
        for side, v in enumerate(roster[str(u)][0]):
            if v != sink:
                assert v in homes
                other = roster[str(v)][0].index(u)
                assert counts[u, side] == counts["recv", u, side]
                assert counts[v, other] == counts["recv", v, other]
    ends = {}
    for u, ticket in last.items():
        v = roster[str(u)][0][ticket[1]]
        if v in last:
            assert roster[str(v)][0][last[v][1]] != u
        if u in buyers:
            if v != sink:
                assert ticket in incoming
            ends[u] = (v, ticket, outgoing[ticket], incoming.get(ticket))
    for u, v in bonds:
        assert v in roster[str(u)][0] and u in roster[str(v)][0]
    mask = sum(
        1 << j for j, (u, v) in enumerate(bonds) if ends[u][0] == v or ends[v][0] == u
    )
    return mask, ends


def counts(path=None, example=None):
    p = Path(path) if path is not None else HERE / "books.json.gz"
    data = json.loads(gzip.decompress(p.read_bytes()))
    homes, roster, sink = data["homes"], data["roster"], data["sink"]
    assert data["seed"] == 20261230 and tuple(data["buyers"]) == BUYERS
    assert len(data["trials"]) == 2048
    assert set(homes) == set(BUYERS) | {
        v for u in BUYERS for v in roster[str(u)][0] if v != sink
    }
    assert sorted(homes) == homes and len(homes) == len(set(homes))
    assert len({r[2] for r in roster.values()}) == len(roster)
    assert set(roster["1"][0]) == {2, 4, 6}
    # Check that the ticket sides agree with the already verified full grounded graph.
    frozen = json.loads(
        gzip.decompress(
            (HERE.parents[4] / "work_range/limit/witness.json.gz").read_bytes()
        )
    )["levels"]["202"]
    names = frozen["names"] + [frozen["sink"]]
    indices = {u: i for i, u in enumerate(names)}
    assert sink == frozen["sink"]
    for u in homes:
        r = roster[str(u)]
        assert r[0] == [names[j] for j in frozen["near"][indices[u]]]
        assert r[1] == [-1 if v == sink else v for v in sorted(r[0])]
    patterns = [0] * 16
    for i, books in enumerate(data["trials"]):
        mask, ends = reading(books, homes, roster, BUYERS, BONDS, sink)
        assert mask & 7
        patterns[mask] += 1
        if i == example:
            for u, (v, t, send, recv) in ends.items():
                print(
                    f"Trial {i}: last {u}→{v}, side {t[1]}, ordinal {t[2]}, sender (version,debit) {send}, receiver (version,credit) {recv}"
                )
    subsets = [
        sum(n for mask, n in enumerate(patterns) if mask & sub == sub)
        for sub in range(16)
    ]
    assert subsets[0] == sum(patterns) == 2048 and patterns[0] == patterns[8] == 0
    return patterns, subsets


if __name__ == "__main__":
    if not __debug__ or (
        sys.argv[1:] and not (len(sys.argv) == 2 and sys.argv[1].isdigit())
    ):
        raise SystemExit("Enable assertions; optional trial index.")
    example = int(sys.argv[1]) if sys.argv[1:] else None
    if example is not None and not 0 <= example < 2048:
        raise SystemExit("Trial index must be between 0 and 2047.")
    cells, subsets = counts(example=example)
    print("Four-bit pattern counts:", cells)
    print("Subset inclusion counts:", subsets)
