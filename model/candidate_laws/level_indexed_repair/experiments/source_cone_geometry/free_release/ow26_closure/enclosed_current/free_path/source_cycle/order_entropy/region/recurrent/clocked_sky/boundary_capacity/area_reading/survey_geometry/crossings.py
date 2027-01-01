"""Compare a single bit per marked purchase with total two-way boundary traffic."""

from collections import Counter
from fractions import Fraction as Q
import gzip
import json
from math import log, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "transfer.py"))
G, B = T["G"], T["B"]
INSIDE = (0, 7)
OUTSIDE = (33, 65)


def measure(panel, rows, observer, door):
    # routes() matches the two books independently of this cut.
    marks = [(path, last) for path, mark, last in rows if mark == (observer, door)]
    n = len(marks)
    assert 6 * n == len(rows)
    spokes, pairs, donors, odds = Counter(), Counter(), Counter(), 0
    for path, last in marks:
        # Use only the two shared links for the bit. No funder label enters it.
        across = [
            (a, b) for a, b in zip(path, path[1:]) if (a in INSIDE) != (b in INSIDE)
        ]
        odd = len(across) % 2
        odds += odd
        for a, b in across:
            assert 0 in (a, b) and max(a, b) in OUTSIDE
            spokes[max(a, b)] += 1
        # Read direction and payer separately to check the endpoint identity.
        assert path[-1] == observer
        assert sum(1 if a == 0 else -1 for a, b in across) == odd
        assert odd == (path[0] in INSIDE)
        donors[path[0]] += 1
        pairs[last[:2]] += 1

    # Independent volume and area from closing tree paths on these same marks.
    gram = G["signed_spokes"](panel, rows, target=observer)
    volume, area = Counter(), Counter()
    for payer, count in donors.items():
        (a, d, e), (_, b, f), (_, _, c) = gram[door, payer]
        v2 = (a * b * c - a * f * f - b * e * e - c * d * d + 2 * d * e * f) / 36
        a2 = (a * (b + c - 2 * f) - (e - d) ** 2) / 16
        volume[v2] += Q(count, n)
        area[a2] += Q(count, n)
    return dict(
        n=n,
        odd=Q(odds, n),
        volume=volume,
        area=area,
        links=tuple(Q(spokes[h], n) for h in OUTSIDE),
        pair={k: Q(v, n) for k, v in pairs.items()},
    )


def difference(new, old):
    return {
        k: new.get(k, 0) - old.get(k, 0)
        for k in set(old) | set(new)
        if new.get(k, 0) != old.get(k, 0)
    }


def check(a, b, observer, door):
    assert (a["odd"], b["odd"]) == (Q(1, 3), Q(3, 8))
    t = b["odd"] - a["odd"]
    assert a["volume"] == b["volume"]
    assert difference(b["area"], a["area"]) == {Q(1, 12): t, Q(1, 24): -t}
    # Compare the balanced counts in the two closing books with the shift
    # in their outcome probabilities, even where several outcomes share a price.
    assert set(a["pair"]) == set(b["pair"])
    assert sorted(p * 36 for p in a["pair"].values()) == [2, 2, 2, 3, 3, 7, 7, 10]
    by_count = Counter()
    for k, p in a["pair"].items():
        by_count[int(36 * p)] += b["pair"][k] - p
    assert {c: q for c, q in by_count.items() if q} == {7: -2 * t / 3, 10: 2 * t / 3}
    delta = tuple(y - x for x, y in zip(a["links"], b["links"], strict=True))
    assert delta == ((0, -t / 3) if observer == 33 else (-t, 0))
    print(
        observer,
        door,
        a["n"],
        b["n"],
        "odd share change",
        t,
        "two-way changes",
        *(str(z) for z in delta),
        "area",
        float(t) * (sqrt(1 / 12) - sqrt(1 / 24)),
        "mean log count",
        float(2 * t / 3) * log(10 / 7),
    )


def main():
    rec = B["REC"]
    panel = B["SPEC"]["R"]["load"](rec.parents[2] / "books.json.gz")["2026/1"]
    warm = len(B["SPEC"]["F"]["LAB"]["WARM"])
    sky = rec / "clocked_sky"

    def read(path):
        return list(G["routes"](panel, json.loads(gzip.decompress(path.read_bytes()))))

    regular = read(sky / "continuous/books.json.gz")
    fixed = read(sky / "boundary_capacity/fixed-books.json.gz")
    earlier = regular[warm : warm + 864], fixed[warm : warm + 3456]
    transferred = T["cohorts"](fixed[warm:-1], fixed[warm - 1][2])
    for observer, doors, runs in ((33, (0, 1), earlier), (65, (1, 2), transferred)):
        for door in doors:
            a, b = [measure(panel, run, observer, door) for run in runs]
            check(a, b, observer, door)

    # The same parity need not specify area if the volume restriction is dropped.
    for door in (0, 1):
        base = measure(panel, earlier[0], 33, door)
        for label, n in (("plus", 1728), ("minus", 2160)):
            rows = read(HERE.parent / (label + "-books.json.gz"))[warm : warm + n]
            other = measure(panel, rows, 33, door)
            assert base["odd"] == other["odd"] and base["volume"] != other["volume"]
            change = difference(other["area"], base["area"])
            # Areas are 1/6, sqrt(3)/6, sqrt(21)/42 and sqrt(6)/12.
            # Their distinct square-free parts imply rational independence.
            assert change and set(change) <= set(B["A2"])
            print(
                33, door, label, "same parity and mark rate, different volume and area"
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
