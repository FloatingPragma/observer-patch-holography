"""What C can add to a complete W reading. Check the prospective extensions."""

from fractions import Fraction
from functools import cache
from gzip import decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BOOK = run_path(str(HERE / "books.py"))
RATES = run_path(str(HERE / "rates.py"))
W = BOOK["W"]


def histories(panel, key, tape, front):
    """Prune on the supplied W book only. A matching prefix fixes both offsets."""
    state = bytes(len(panel.names))
    for part in panel.opening(key):
        state, reports = BOOK["carry"](part, state, panel.c, panel.w)
        assert not reports
    length = [0] + [len(panel.word(key, 0, j)) for j in range(1, 34)]
    if length[33] != len(tape):
        return set()

    @cache
    def allowed(i, previous):
        if i == 33:
            return [()]
        paths = []
        n = sum(x >= 3 for x in tape[:length[i]])
        for j in range(i+1, 34):
            if panel.word(key, i, j) != tape[length[i]:length[j]]:
                continue
            events = BOOK["join"](panel.batch(key, i, j), panel.ports)
            after, local = BOOK["carry"](events, previous, panel.c, panel.w)
            if front.startswith(local, n):
                paths.extend((j, *rest) for rest in allowed(j, after))
        return paths

    assert len(front) == sum(x >= 3 for x in tape)
    result = set(allowed(0, state))
    allowed.cache_clear()
    return result


def compare(pair):
    a, b = pair
    assert a[6] == 2 and a[25] == 4 and a[28] == 7
    if b[5] == 22:
        assert b == [0, 0, 0, 14, 19, 22, 22, 28, 30, 30]
        assert RATES["bounds"](pair) == (4, 5)
        t = [Fraction(9*j, 2)-3 for j in range(1, len(b)+1)]
        assert all(t[j-1] < i for i, j in RATES["reports"](a))
        assert all(k < t[l-1] for l, k in RATES["reports"](b))
        return 10, 2
    assert b == [0, 0, 2, 14, 19, 28, 28, 29, 30]
    assert RATES["bounds"](pair) == (Fraction(21, 4), 1)
    return 8, 5


def check():
    panel = BOOK["Panel"]()
    for test in ("survey", "earlier", "within"):
        RATES[test](BOOK, panel)
    RATES["sweep"](BOOK, panel)
    selected = BOOK["load"](HERE / "transfer.json.gz")["0"]["occupied"]
    read = BOOK["READER"]["measured"]
    tape = read(selected["closes"][-1], W, panel.roster)
    front = bytes(selected["marks"][0])
    fixed = {7, 10, 13, 15, 16, 17, 18, 31, 32, 33}
    free = (1, 2, 3, 4, 5, 6, 8, 9, 11, 14)
    expected = {tuple(sorted(fixed | {j for i, j in enumerate(free) if mask >> i & 1}))
                for mask in range(1024)}
    matches = {k: paths for k in panel.runs if (paths := histories(panel, k, tape, front))}
    assert matches == {k: expected for k in ("0", "1", "donor 1 plus ")}
    raw = decompress((HERE / "next.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "eb350f3dab919262b3595471fdfea74e959e13fd9a2fd14fd2aff838aa388875"
    runs = BOOK["load"](HERE / "next.json.gz")
    assert runs.keys() == matches.keys()
    same, outcomes = set(), set()
    for key, records in runs.items():
        assert [len(r) for r in panel.predict(key, (18,))] == [13, 3]
        assert [len(r) for r in panel.predict(key, (31,))] == [29, 8]
        assert panel.bills[key] == 5 and len(records) == 1024
        assert {tuple(row["stops"]) for row in records} == expected
        for row in records:
            assert read(row["close"], W, panel.roster) == tape
            pair = row["first"]
            assert bytes(pair[0]) == front
            value, action = compare(pair)
            assert pair[1][5] == (28 if key == "1" else 22)
            end = read(row["end"], W, panel.roster)
            assert end.startswith(tape)
            tail = end[len(tape):]
            assert tail[21] == action
            same.add(tail[:21])
            outcomes.add((value, action))
            for before, after in zip(pair, row["final"], strict=True):
                assert after[:len(before)] == before
            assert len(row["final"][0]) == sum(x >= 3 for x in end)
            assert row["final"][0][31:34] == [value]*3
    assert len(same) == 1 and outcomes == {(10, 2), (8, 5)}
    return sum(map(len, runs.values()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
