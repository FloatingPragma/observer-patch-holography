"""Mass-independent energy-ratio bounds after removing the local mean work vector."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).with_name("recoil.py")))
Box, SCALE = R["Box"], R["SCALE"]
SKY = R["SKY"]


def compare(row, n):
    _, g = R["radial"](row, n)
    d = [u[i] - 2 * sum(u) / 3 + sum(map(sum, g)) / 9 for i, u in enumerate(g)]
    assert d[0] > d[1] > 0 and d[2] > 0
    ceiling = []
    linear = []
    for i in range(3):
        a, b, c = d[i:] + d[:i]
        h = a * b - (a + b - c) ** 2 / 4
        assert h > 0 and b + c > a and a + c > b and a + b > c
        if not i:
            area = h
        assert h == area
        linear.append((b + c - a) / a)
        ceiling.append(Box(2 * a) / (Box(b + c - a) + Box(2) * (Box(b * c)).sqrt()))
        # At rational kinetic energies check both outgoing mass formulas.
        for x in (F(1, 20), F(1, 2), F(1)):
            m = 1 - (b + c - a) * x / a - h * x * x / (a * a)
            for u, v in ((b, c), (c, b)):
                energy = 1 + x * (a + u - v) / (2 * a)
                assert energy**2 - u * x * (2 + x) / a == m
    low = ceiling[0] / ceiling[1]
    high = linear[1] / linear[0]
    assert low.lo > SCALE and low.hi < high * SCALE
    if n == 5760:
        assert [u * 155520 for u in d] == [55381, 51127, 55372]
        assert low.lo > F("1.1715390") * SCALE and low.hi < F("1.1715391") * SCALE
        assert F("1.2634914") < high < F("1.2634915")
        for u, s in zip(ceiling, (703106, 600156, 702873), strict=True):
            assert u.lo * 10**6 > s * SCALE and u.hi * 10**6 < (s + 1) * SCALE
    print(n, "kinetic ratio endpoints", low.lo / SCALE, float(high))
    return d


def local(held):
    # Use only 18's receipt words on three purchases with no local donor.
    priority = held["roster"]["18"][1]
    sites = (7, 35, 9)
    assert sorted(priority) == sorted(sites)
    for row in held["cases"].values():

        def count(i, j):
            word = bytes.fromhex(row["sales"]["5760"][str(i)]["books"]["18"])
            assert all(x < 6 for x in word)
            return word.count(3 + priority.index(j))

        transverse = []
        for i in range(3):
            u, v = sites[i - 2], sites[i - 1]
            transverse.append(
                3 * (count(u, u) + count(v, v) - count(u, v) - count(v, u))
            )
        assert transverse == [17514, 18933, 17517]
    # d scaled by 9 * 3 * dose. The four-count bound moves each by <=20.
    d = [
        Box(2 * sum(transverse) - 3 * t - 20, 2 * sum(transverse) - 3 * t + 20)
        for t in transverse
    ]
    ell, edge, derivative = [], [], []
    for i in range(3):
        a, b, c = d[i:] + d[:i]
        h = Box(4) * a * b - (a + b - c) * (a + b - c)
        assert h.lo > 0 and (b + c - a).lo > 0
        ell.append((b + c - a) / a)
        edge.append(Box(2) * a / (b + c - a + Box(2) * (b * c).sqrt()))
        derivative.append(Box(2) * (b + c - a) / h.sqrt())
    assert derivative[0].hi < derivative[1].lo
    lo, hi = edge[0] / edge[1], ell[1] / ell[0]
    print("18 only", lo.lo / SCALE, hi.hi / SCALE)
    assert lo.lo > F("1.16934") * SCALE and hi.hi < F("1.26739") * SCALE


def main():
    source = R["load"](
        SKY / "sky.json.gz",
        "7b9e1b464253f2085d42aacd2389706da7c87eedc094affb6ed51f9e8dfe4f4b",
    )
    held = R["load"](
        SKY / "held.json.gz",
        "052631d3b4fb92c64e48aa5ba76a547d02e4a43da68e967ca8c490d72acc5576",
    )
    assert held["cases"].keys() == source["cases"].keys() and len(held["cases"]) == 3
    local(held)
    for n in (40, 720, 2880, 5760):
        readings = {}
        for label, base in source["cases"].items():
            row = held["cases"][label] if n == 5760 else base
            assert all(row[k] == base[k] for k in ("prefix", "blank"))
            assert all(
                row["sales"][str(n)][i]["grant"][::2] == [int(i), n] for i in R["SITES"]
            )
            readings[label] = compare(row, n)
        assert readings["3,3,0,0,0"] == readings["4,0,1,0,1"]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
