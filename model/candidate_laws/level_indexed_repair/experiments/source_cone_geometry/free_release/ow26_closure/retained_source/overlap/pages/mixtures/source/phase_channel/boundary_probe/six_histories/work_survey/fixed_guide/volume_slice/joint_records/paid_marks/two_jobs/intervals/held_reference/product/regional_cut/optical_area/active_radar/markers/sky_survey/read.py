"""Recover the work volumes and angles at the actual three-reply receive cut."""

from fractions import Fraction as F
from itertools import combinations
from math import acos, degrees, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OPT = run_path(str(HERE.parents[2] / "read.py"))
G = OPT["R"]["G"]
load = OPT["load"]


def angles_and_volume(square, sites):
    def squared(a, b):
        return F(0) if a == b else square[min(a, b), max(a, b)]

    at, *tips = sites
    gram = [
        [(squared(at, a) + squared(at, b) - squared(a, b)) / 2 for b in tips]
        for a in tips
    ]
    volume2 = G["SURVEY"]["det"](gram) / 36
    assert volume2 > 0
    angles = {
        (i, j): degrees(acos(float(gram[i][j]) / sqrt(gram[i][i] * gram[j][j])))
        for i, j in combinations(range(3), 2)
    }
    return volume2, angles


def survey(book, vertices, chart, dose):
    m = vertices[2]
    tips = chart[str(m)]["incoming"]
    sites = sorted(set(vertices) | set(tips))

    def counts(b):
        return G["SURVEY"]["compare_books"](b, book["local"], chart, sites)

    baseline = counts(book["zero"])
    columns = {h: counts(book["columns"][str(h)]) for h in sites}

    def delta(a, b):
        return columns[a][b] - baseline[b]

    ds = {
        (a, b): F(delta(a, a) + delta(b, b) - delta(a, b) - delta(b, a), 3 * dose)
        for a, b in combinations(sites, 2)
    }
    assert min(ds.values()) > 0
    volume, _ = angles_and_volume(ds, vertices)
    _, angles = angles_and_volume(ds, [m, *tips])
    a, b, c = (ds[min(u, v), max(u, v)] for u, v in combinations(tips, 2))
    triangle = (2 * (a * b + a * c + b * c) - a * a - b * b - c * c) / 16
    assert triangle > 0
    return volume, angles, triangle, ds


def analyze(dose):
    base = load(HERE.parents[2] / "held.json.gz")
    sky = load(HERE.parent / "sky.json.gz")
    archive = load(HERE / f"range-{dose}.json.gz")
    vs = base["vertices"]
    m = vs[2]
    assert (
        archive["dose"] == dose and archive["samples"].keys() == sky["samples"].keys()
    )
    results = {}
    purchases = []
    for name, rows in archive["samples"].items():
        for gate, cut in rows.items():
            full = sky["samples"][name][gate + "/15"]
            assert all(full[h].startswith(words) for h, words in cut["prefix"].items())
            page = bytes.fromhex(cut["prefix"][str(m)])
            got = [
                next(i for i, b in enumerate(page) if b % 8 >= 3 and b // 8 & bit)
                for bit in (2, 4, 8)
            ]
            assert all(b % 8 >= 3 for b in page[max(got) :])
            assert int(cut["local"][str(m)][1]) == base["samples"][name]["clock"][
                str(m)
            ] + sum(b % 8 >= 3 for b in page)
            v2, angles, triangle, ds = survey(cut, vs, base["roster"], dose)
            purchases.append((v2, triangle, ds))
            area_present = len({page[i] % 8 for i in got}) == 3
            word = name[:2] if name.endswith("EE") else "00"
            assert area_present == (
                (gate == "40" and word == "00") or (gate == "43" and word == "10")
            )
            left, right = (page[i] % 8 - 3 for i in got[1:])
            sep = 0.0 if left == right else angles[tuple(sorted((left, right)))]
            results[name, int(gate)] = (v2, sep)
    for gate in (2, 40, 43):
        rows = [(n, *results[n, gate]) for n in archive["samples"] if n.endswith("EE")]
        print(
            dose,
            gate,
            [
                (n[:2], str(v2), round(sqrt(v2), 6), round(sep, 2))
                for n, v2, sep in rows
            ],
        )
        reference = results["00/11 EE", gate]
        assert all(
            v == reference
            for (n, k), v in results.items()
            if k == gate and n.endswith("LL")
        )
        if gate == 2:
            assert all(row[2] == 0 for row in rows)
        if gate == 40:
            assert all((sep == 0) == (n[:2] == "11") for n, v2, sep in rows)
    print(
        "distinct joint work tables",
        len({tuple(sorted(ds.items())) for _, _, ds in purchases}),
        "across",
        len(purchases),
        "exposures; squared port-face area",
        set(a for _, a, _ in purchases),
    )
    assert len({tuple(sorted(ds.items())) for _, _, ds in purchases}) == 1
    expected = {
        96: (F(12569977, 1719926784), F(237983, 1327104)),
        48: (F(65137, 8957952), F(19321, 110592)),
    }
    assert {(vol, a) for vol, a, _ in purchases} == {expected[dose]}
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for d in (96, 48):
        analyze(d)
