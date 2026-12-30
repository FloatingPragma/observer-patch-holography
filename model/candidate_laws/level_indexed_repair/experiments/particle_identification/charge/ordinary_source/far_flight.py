"""Apply both measured Level 5 ternary sectors to four recorded high-dose flights."""

import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LOCAL = run_path(str(HERE / "read.py"))
ORDINARY = HERE.parents[1] / "photon/static_response/mass_support/ordinary"
LAB = run_path(str(ORDINARY / "read.py"))


def collector_pass(path, peers, start, triple, collector):
    a, u, b = triple
    assert path[start : start + 3] == [a, u, b]
    assert len({a, u, b}) == 3 and all(v in peers for v in triple)
    assert set(peers[u]) == {a, collector, b} and collector not in peers
    print(
        "Working positions",
        start,
        start + 1,
        start + 2,
        ":",
        triple,
        "with physical collector",
        collector,
    )


def main():
    archive = json.loads(gzip.decompress((ORDINARY / "flights.json.gz").read_bytes()))
    q = LOCAL["METER"]["weights"]()
    peers = LAB["levels"]()
    distance = LAB["distance"](peers)
    readings = {
        0: (0, (1, 0)),
        4097: (1, (0, 2)),
        8192: (2, (0, 0)),
        58: (16, (1, 0)),
        154: (32, (2, 0)),
        512: (64, (2, 0)),
        10368: (96, (0, 0)),
        39936: (192, (0, 0)),
    }
    vector = LOCAL["vector"]
    for u, expected in readings.items():
        assert (distance[u], vector(q, u)) == expected
    base = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    direct = LOCAL["flight"](base["arms"]["original"], q)[0]
    cases = {1: (2, 8192), 42: (8, 30), 16734: (10, 4124), 298355: (3, 8193)}
    assert set(cases) == set(map(int, archive["witnesses"]))
    for shot, (first, dark) in cases.items():
        words = archive["witnesses"][str(shot)]
        path = LAB["trace"](words, peers)
        if shot == 1:
            assert path == direct[:-1]
            collector_pass(path, peers, 351, (2309, 2332, 2323), 2335)
        assert all(vector(q, u) != (0, 0) for u in path[:first])
        assert path[first] == dark and vector(q, dark) == (0, 0)
        if shot != 16734:
            continue
        assert len(path) - 1 == 6196
        assert [b % 8 for b in bytes.fromhex(words["39936"])] == [4, 1, 5, 2]
        collector_pass(path, peers, 2229, (15189, 15190, 15187), 15185)
        assert [i for i, u in enumerate(path) if u == 39936] == [3814, 3816]
        assert path[3813:3818] == [37377, 39936, 39943, 39936, 37377]
        # For each paid physical door, book the actual change of its payer's
        # ready-door potential. At a working site the sole surplus contributes
        # its stock vector, all other holdings have returned to their baseline.
        turns = [0, 0]
        for i, (u, v) in enumerate(zip(path, path[1:]), 1):
            a, b = vector(q, u), vector(q, v)
            turns = [(old + x - y) % 3 for old, x, y in zip(turns, a, b, strict=True)]
            assert tuple((n + x) % 3 for n, x in zip(turns, b, strict=True)) == (1, 0)
            if v == 39936:
                assert turns == [1, 0] and b == (0, 0)
                print(
                    "Shot",
                    shot,
                    "working payment",
                    i,
                    u,
                    "to",
                    v,
                    "surplus",
                    b,
                    "changed doors",
                    turns,
                )
    assert (16734 - 1) % 3 == 2 and 16734 % 3 == LAB["K"] % 3 == 0
    print("Distance and stock vector:", readings)


if __name__ == "__main__":
    assert __debug__
    main()
