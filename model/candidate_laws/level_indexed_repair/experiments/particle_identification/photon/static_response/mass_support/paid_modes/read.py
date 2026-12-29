"""Read one receiver's exterior issues, match every intake, and check the held rotation."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SHAPES = ((2, 1, -1, -2, -1, 1), (2, -1, -1, 2, -1, -1), (2, -2, 2, -2, 2, -2))


def read(data, reverse):
    sites = data["sites"]
    workers, sinks = sites[:6], sites[6:]
    assert workers[0] == 32670721 and len(set(sites)) == 12
    clock = Counter()
    stock = Counter({u: 1 for u in sites})
    hand = dict(zip(sites, data["initial"], strict=True))
    keys = [
        "blank",
        *(
            f"{shift}/{mode}/{sign}"
            for shift in (0, 1)
            for mode in (1, 2, 3)
            for sign in (1, -1)
        ),
    ]
    runs = data["runs"][str(int(reverse))]
    assert set(keys) == set(runs)
    result = {}
    for key in keys[::-1] if reverse else keys:
        row = runs[key]
        grants = row["grants"]
        if key == "blank":
            assert grants == [0] * 6 and row["books"] == {}
        else:
            shift, mode, sign = map(int, key.split("/"))
            s = SHAPES[mode - 1]
            assert grants == [40 * max(0, sign * s[(i - shift) % 6]) for i in range(6)]
        stock.update(dict(zip(workers, grants, strict=True)))
        sent, received = Counter(), Counter()
        start = clock[workers[0]]
        for name, words in row["books"].items():
            near, inputs = data["chart"][name]
            u = int(name)
            for code in bytes.fromhex(words):
                if code < 3:
                    assert u in workers and code == hand[u] and stock[u] >= 2
                    hand[u] = (code + 1) % 3
                    stock[u] -= 1
                    sent[u, near[code]] += 1
                else:
                    assert 3 <= code < 6
                    stock[u] += 1
                    received[inputs[code - 3], u] += 1
                    clock[u] += 1
        assert sent == received and row["clock"] == [start, clock[workers[0]]]
        exterior = []
        for i, (u, v) in enumerate(zip(workers, sinks, strict=True)):
            contacts = data["chart"][str(u)][0]
            assert set(contacts) == {v, workers[i - 1], workers[(i + 1) % 6]}
            assert hand[u] == data["initial"][i] and stock[u] == 1
            assert {sent[u, w] for w in contacts} == {sent[u, v]}
            exterior.append(sent[u, v])
        assert sum(exterior) == sum(grants)
        assert 3 * exterior[0] == row["clock"][1] - row["clock"][0] + grants[0]
        result[key] = exterior
    return result


def main():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    outputs = read(data, False)
    assert read(data, True) == outputs
    assert outputs["blank"] == [0] * 6
    contrasts = []
    for shift in (0, 1):
        for mode, (x, s) in enumerate(zip((2, 4, 5), SHAPES, strict=True), 1):
            shape = [s[(i - shift) % 6] for i in range(6)]
            assert [
                3 * v - shape[i - 1] - shape[(i + 1) % 6] for i, v in enumerate(shape)
            ] == [x * v for v in shape]
            plus, minus = [outputs[f"{shift}/{mode}/{a}"] for a in (1, -1)]
            delta = [a - b for a, b in zip(plus, minus, strict=True)]
            assert sum(plus) == sum(minus) and [x * v for v in delta] == [
                40 * v for v in shape
            ]
            contrasts.append(delta[0])
            gain = Fraction(delta[0], 40 * shape[0])
            assert x * gain == 1
            print(
                f"rotation {shift}, eigenvalue {x}: {plus[0]} - {minus[0]} = {delta[0]}, gain {gain}"
            )
    assert contrasts == [40, 20, 16, 20, -10, -16]
    # Sensitivity example: allow one count of error on each raw exposure.
    dmax = Fraction(5 * (contrasts[2] + 2), 2 * (contrasts[0] - 2)) - 1
    assert dmax == Fraction(7, 38)
    # A single common pole with arbitrary positive residue then obeys
    # 3t/(2(5+t)) <= dmax.  Test its endpoint against every measured pair.
    limit = 10 * dmax / (3 - 2 * dmax)
    assert limit == Fraction(7, 10)
    residue = Fraction(38, 80) * (2 + limit)
    for x, amplitude, observed in zip(
        (2, 4, 5) * 2, (80, 80, 80, 40, -40, -80), contrasts, strict=True
    ):
        assert abs(amplitude * residue / (x + limit) - observed) <= 2


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
