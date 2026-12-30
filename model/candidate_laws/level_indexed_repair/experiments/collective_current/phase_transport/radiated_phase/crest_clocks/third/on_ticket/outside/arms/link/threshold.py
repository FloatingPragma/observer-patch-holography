"""Read the passive threshold at 1945 and compare it to the separate powered pilots."""

from itertools import product
import json
import lzma
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "read.py"))
MAP = LAB["MAP"]
F, P, R, B = (LAB[k] for k in ("F", "P", "R", "B"))


def decode(page, swapped):
    """One local word. Translate receipt slots without changing their order."""
    return bytes(8-v if swapped and v >= 3 else v for v in bytes.fromhex(page))


def read(page, swapped):
    word = decode(page, swapped)
    # 3 is a receipt from 1922, 4 from 1932, 1 an issue to 1950.
    assert sorted(word) == [1, 2, 3, 4] and word[-1] == 2
    if word.index(1) == 2:
        return 3
    assert word.index(1) == 1
    return 2 if word[0] == 4 else 4


def paths(log, first, second, resident):
    assert len(set(first + second)) == len(first) + len(second)
    assert (first[0], second[0], first[-1], second[-1]) == (63152, 63206, 1922, 1932)
    assert log[63201] == [
        ("out", 63206, 0), ("in", P, 0), ("in", 63206, 0),
        ("out", P, 0), ("out", 63152, 0), ("in", P, 0), ("out", 63206, 0),
    ]
    for line in (first, second):
        for v, u, w in zip([63201]+line[:-1], line, line[1:]+[1945], strict=True):
            expected = [("in", v, 0), ("out", w, 0)]
            if u == 63206:
                expected = [("in", 63201, 0), ("out", 63201, 0)] + expected
            if u == 1922 and resident:
                expected += [("in", 1945, 0), ("out", 1927, 0)]
            assert log[u] == expected
    assert log[1950] == [("in", 1945, 0)]


def check():
    linked = LAB["load"](HERE / "books.json.gz")["runs"]
    trains = LAB["load"](HERE.parents[1] / "books.json.gz")
    for resident in (False, True):
        file = HERE / ("resident.json.xz" if resident else "passive.json.xz")
        data = json.loads(lzma.decompress(file.read_bytes()))
        lengths = (389, 391, 393) if resident else (387, 389, 395)
        inputs = set(product(lengths, LAB["ROUTES"], (0, 1)))
        assert set(data["runs"]) == {f"{m}/{route}/{swap}" for m, route, swap in inputs}
        for m, route, swap in sorted(inputs):
            raw = data["runs"][f"{m}/{route}/{swap}"]
            page = raw["1945"]
            if resident:
                observed = read(page, swap)
            else:
                assert decode(page, swap) in (bytes((3, 4, 1)), bytes((4, 3, 1)))
            normal = dict(raw)
            normal["1945"] = decode(page, swap).hex()
            log, _ = MAP["signed"](normal, False)
            first, second = data["paths"][str(m)]
            assert len(first) == (m+6 if resident else 395) and len(second) == m
            paths(log, first, second, resident)
            n = LAB["source"](raw, LAB["ROUTES"][route], trains)
            gap = n + m - len(first)
            assert (log[1945][0][1] == 1932) == (gap < 0 or (gap == 0 and swap))
            if resident:
                assert (log[1945][1][0] == "in") == (gap == 0)
            for target in ("1603", "189"):
                other = linked[f"{target}/{route}/plain"]
                assert all(raw[str(u)] == other[str(u)] for u in (F, R, B))
                assert other[str(P)].startswith(raw[str(P)])
                pilot = MAP["signed"](other, False)[0][1945]
                a, b = LAB["dates"](pilot, 1932)
                assert 2*(b-a) == n
                if resident:
                    assert observed == b-a
        if not resident:
            for route, bits in zip(LAB["ROUTES"], ((1, 1), (0, 1), (0, 0)), strict=True):
                assert tuple(bytes.fromhex(data["runs"][f"{m}/{route}/0"]["1945"])[0] == 4
                             for m in (389, 387)) == bits
                assert data["runs"][f"395/{route}/0"]["1945"] == "030401"
    print("18 empty and 18 resident trials. One resident resolves the three pilot counts.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
