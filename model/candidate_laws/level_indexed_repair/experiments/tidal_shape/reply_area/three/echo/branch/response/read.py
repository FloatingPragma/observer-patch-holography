"""Predict the purchases from the probe prefixes, then audit every payment."""

from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
P = run_path(str(HERE / "protocol.py"))
ROUTE = BASE["ROUTE"]
DIGEST = "bf87fd99c432dee32ade9dfec581f6f8ff9e61b37ebef0b0244f999b9e287cea"


def replay(row, payer, priority, depth, dose):
    """The verifier sees the layout and all books. The predictor does not."""
    ids = row["sites"]
    assert (
        ids
        == [0, 3, 5, 7, 12, 14, 16, 33, 18, 9, 20, 2, 8, payer] + [35, 56, 83][:depth]
    )
    parents = (0, 0, 0, 2, 2, 3, 6, 3, 8, 9, 9, 1, 12, 8, 14, 15)
    doors = [[(ids + [row["sink"]]).index(v) for v in d] for d in row["doors"]]
    slots = [
        {ids.index(v): 3 + i for i, v in enumerate(s) if v >= 0}
        for s in row["incoming"]
    ]
    for i, d in enumerate(doors):
        neighbours = [
            j
            for j in range(len(ids))
            if (j > 0 and parents[j - 1] == i) or (i > 0 and parents[i - 1] == j)
        ]
        assert sorted(k for k in d if k < len(ids)) == neighbours
        assert list(slots[i]) == sorted(
            neighbours, key=ids.__getitem__, reverse=priority
        )
        assert all((ids[i] - ids[j]) % 2 for j in neighbours)
    assert doors[3][2] == 8 and doors[8][1] == 14

    def apply(cut, buyer, units, books):
        hands, lane = cut
        amounts = [units * int(j == buyer) for j in range(len(ids))]
        tapes = [bytes.fromhex(w) for w in books]
        return BASE["R"]["settle"](row, (doors, slots), amounts, hands, lane, tapes, 1)[
            :2
        ]

    clear = apply((row["first"], 0), 13, 300, row["words"])
    apply(clear, 3, 4, row["four"])
    for buyer, key, n in ((8, "direct", 128), (3, "indirect", 256)):
        cut = clear
        assert len(row[key]) == n
        for batch in row[key]:
            cut = apply(cut, buyer, 1, batch)
    for buyer, books in zip(ROUTE, row["work"], strict=True):
        assert apply(clear, buyer, dose, books)[0] == clear[0]


def probe(local, door, reply, indirect):
    series, cost = P["readings"](local, door, reply)
    if indirect:
        series, cost = P["at_y"](series, cost)
    t, n, units, fits = P["infer"](series, cost, indirect)
    held = P["withheld"](series, n, fits)
    if n > P["LIMIT"]:
        earlier = {q for q, *_ in P["candidates"](series[: n - 1], indirect)}
        assert t in earlier and len(earlier) > 1
        if t == F(8, 21):
            assert earlier == {F(3, 8), F(8, 21)}
    return t, n, units, held


def verify(row):
    # The input here is the local receipt slot, the issue door and the serial
    # grant books at just one observer. No labels or branch size enter the fit.
    y = probe(
        [bytes.fromhex(w[3]) for w in row["indirect"]],
        2,
        3 + row["incoming"][3].index(18),
        True,
    )
    dose, predicted = P["predict"](y[0])
    # A return to 18 is visible without knowing who, if anyone, is beyond the door.
    d = probe(
        [bytes.fromhex(w[8]) for w in row["direct"]],
        1,
        None,
        False,
    )
    assert d[0] == y[0]
    measured = []
    for case in row["work"]:
        tapes = [bytes.fromhex(v) for v in case]
        assert all(b.count(0) == b.count(1) == b.count(2) for b in tapes)
        measured.append([tapes[j].count(0) for j in ROUTE])
    assert predicted == measured
    assert all(
        predicted[i][j] == predicted[j][i] for i, j in product(range(4), repeat=2)
    )
    widths = tuple(
        predicted[i][i] + predicted[i + 1][i + 1] - 2 * predicted[i][i + 1]
        for i in range(3)
    )
    return y, d, dose, widths


def main():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    rows = json.loads(raw)
    original = json.loads(decompress((HERE.parent / "books.json.gz").read_bytes()))
    assert len(rows) == 16
    summaries = {}
    held_y = held_direct = 0
    for k, (payer, priority) in enumerate(product((19, 21), (False, True))):
        family = rows[4 * k : 4 * k + 4]
        small = []
        for depth, row in enumerate(family):
            answers = verify(row)
            assert summaries.setdefault(depth, answers) == answers
            y, d, dose, _ = answers
            held_y += y[-1]
            held_direct += d[-1]
            replay(row, payer, priority, depth, dose)
            assert row["journals"] == original[2 * k]["journals"]
            if depth < 2:
                assert row["words"] == original[2 * k + depth]["words"]
            small.append([row["four"][i] for i in ROUTE])
        assert small[0] != small[1] == small[2] == small[3]
    assert len({w for _, _, _, w in summaries.values()}) == 4
    for y, d, dose, widths in summaries.values():
        print(y[0], "Y", y[1:], "18", d[1:], "work", widths, "/", dose)
    assert (held_y, held_direct) == (464, 608)
    print(
        "16 copies. All 256 turn counts predicted. Withheld at Y and 18:",
        held_y,
        held_direct,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
