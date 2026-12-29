"""Independently reconstruct the W simplex and enclose the matched-mixture determinant."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations
from math import isclose, isqrt, log2
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SIX = run_path(str(HERE.parent / "read.py"))
CHANNEL = SIX["CHANNEL"]
TRACE = SIX["PROBE"]["TRACE"]
load = SIX["load"]


@dataclass(frozen=True)
class Interval:
    lo: F
    hi: F

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return Interval(self.lo - other.hi, self.hi - other.lo)

    def __mul__(self, other):
        ends = [a * b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(ends), max(ends))

    def __truediv__(self, other):
        assert other.lo * other.hi > 0
        return self * Interval(1 / other.hi, 1 / other.lo)

    def sign(self):
        assert self.lo > 0 or self.hi < 0
        return 1 if self.lo > 0 else -1

    def mid(self):
        return float((self.lo + self.hi) / 2)


def exact(x):
    return Interval(F(x), F(x))


def sqrt_enclosure(q):
    scale = 10**17
    bottom = isqrt(q.numerator * scale**2 // q.denominator)
    return Interval(F(bottom, scale), F(bottom + 1, scale))


def det(matrix):
    if not matrix:
        return F(1)
    return sum(
        (-1) ** i * v * det([row[:i] + row[i + 1 :] for row in matrix[1:]])
        for i, v in enumerate(matrix[0])
    )


def compare_books(books, meters, roster, landmarks):
    sent = {}
    received = {}
    counts = {}
    assert set(books) == set(meters)
    for name, raw in books.items():
        h = int(name)
        hand = meters[name][0]
        doors = [bytearray() for _ in range(6)]
        for word in bytes.fromhex(raw):
            payload, port = divmod(word, 8)
            doors[port].append(payload)
            if port < 3:
                assert port == hand
                hand = (hand + 1) % 3
        counts[h] = sum(map(len, doors[:3]))
        for i, v in enumerate(roster[name]["doors"]):
            if v is not None:
                sent[h, v] = doors[i]
        for i, v in enumerate(roster[name]["incoming"]):
            if v is not None:
                received[v, h] = doors[i + 3]
    for h in landmarks:
        for v in roster[str(h)]["doors"]:
            if v is not None:
                assert sent[h, v] == received[h, v] and sent[v, h] == received[v, h]
    return counts


def geometry(landmarks, roster, book, n):
    records = book["columns"][str(n)]
    assert set(map(int, records)) == set(landmarks) and n in (24, 96)
    cols = {
        int(h): compare_books(words, book["local"], roster, landmarks)
        for h, words in records.items()
    }

    def squared(x, y):
        i, j = landmarks[x], landmarks[y]
        return F(cols[i][i] + cols[j][j] - cols[i][j] - cols[j][i], 3 * n)

    def gram_det(corners):
        o, *rest = corners
        return det(
            [
                [(squared(i, o) + squared(j, o) - squared(i, j)) / 2 for j in rest]
                for i in rest
            ]
        )

    for size in range(2, 6):
        for group in combinations(range(5), size):
            assert gram_det(group) > 0
    edge = tuple(squared(i, j) for i, j in combinations(range(4), 2))
    areas = [sqrt_enclosure(gram_det(face) / 4) for face in combinations(range(4), 3)]
    area = sum(areas, exact(0))
    v2 = gram_det(range(4)) / 36
    return edge, area, sqrt_enclosure(v2), v2


def cross(u, v):
    return u[0] * v[1] - u[1] * v[0]


def difference(a, b):
    return (a[1] - b[1], a[2] - b[2])


def tables(collar, n, geom):
    for code, row in geom.items():
        edges, a, v, v2 = row
        print(
            collar,
            n,
            code,
            "3N times squared edges",
            tuple(int(i * (3 * n)) for i in edges),
            f"A={a.mid():.8f}, V={v.mid():.8f}, A/V^(2/3)={a.mid() / float(v2) ** (1 / 3):.8f}",
        )
    first, second = geom["11"], geom["12"]
    dA, dV = difference(first, second)
    assert dA.sign() == dV.sign() == (1 if collar == "3" else -1)

    # Comparing cubes avoids a rounded cube root in the normalized shape test.
    def cube_norm(row):
        a = row[1]
        return a * a * a / exact(row[3])

    sign = (cube_norm(first) - cube_norm(second)).sign()
    assert sign == (1 if (collar, n) == ("5", 96) else -1)
    # Normalize the mixture instead, at p=2/3. Positive denominator drops out.
    av = (first[1] * exact(2) + second[1]) / exact(3)
    vol = (first[2] * exact(2) + second[2]) / exact(3)
    assert (exact(3) * vol * dA - exact(2) * av * dV).sign() == sign
    g1 = difference(geom["11 early"], first)
    g2 = difference(geom["12 early"], second)
    if n == 24:
        # An unchanged exact edge vector gives identical radicals, not a small numerical residual.
        assert geom["12 early"][0] == second[0]
        if collar == "3":
            assert geom["11 early"][0] == first[0]
        else:
            assert cross((dA, dV), g1).sign() == 1
        print(
            "Dose 24 cannot compensate a changed date mixture at fixed mean area and volume with this guide."
        )
        return
    jac = cross(g1, g2)
    det_bounds = (
        (F(-3680, 10**11), F(-3678, 10**11))
        if collar == "3"
        else (F(6888, 10**11), F(6891, 10**11))
    )
    assert det_bounds[0] < jac.lo <= jac.hi < det_bounds[1]
    rhs = difference(second, first)
    x = cross(rhs, g2) / jac
    y = cross(g1, rhs) / jac
    # Joint EARLY-guide weights e11=1/3+x*t, e12=1/6+y*t.
    # Four positive weights at both ends guarantee positivity throughout.
    for t in (F(-1, 100), F(1, 100)):
        p = F(2, 3) + t
        e11 = exact(F(1, 3)) + x * exact(t)
        e12 = exact(F(1, 6)) + y * exact(t)
        assert 0 < e11.lo <= e11.hi < p and 0 < e12.lo <= e12.hi < 1 - p
    print(
        f"Det interval [{float(jac.lo):+.12g},{float(jac.hi):+.12g}], "
        f"guide-weight slopes {x.mid():+.8f}, {y.mid():+.8f}."
    )

    old = (200, 200, 100, 100)

    def round_count(base, rate):
        span = exact(base) + exact(6) * rate
        assert round(span.lo) == round(span.hi)
        return round(span.lo)

    early11, early12 = round_count(200, x), round_count(100, y)
    new = (early11, 406 - early11, early12, 194 - early12)
    assert new == ({"3": (212, 194, 106, 88), "5": (243, 163, 154, 40)}[collar])

    def change(index):
        weights = [F(b - a, 600) for a, b in zip(old, new, strict=True)]
        rows = [geom[key][index] for key in ("11 early", "11", "12 early", "12")]
        return sum((exact(w) * v for w, v in zip(weights, rows, strict=True)), exact(0))

    def entropy(counts):
        return -sum(n / 600 * log2(n / 600) for n in counts)

    d_area, d_volume = change(1), change(2)
    assert (d_area.sign(), d_volume.sign()) == ((1, 1) if collar == "5" else (-1, 1))
    print(
        f"600 weighted records {old} → {new}: ΔA={d_area.mid():+.10g}, "
        f"ΔV={d_volume.mid():+.10g}, ΔH(date)={entropy((406, 194)) - entropy((400, 200)):+.9f}, "
        f"ΔH(date, guide)={entropy(new) - entropy(old):+.9f} bits."
    )


def main():
    data = load(HERE / "books.json.gz")
    six = load(HERE.parent / "books.json.gz")
    standards = load(HERE.parents[2] / "dates.json.gz")
    multiplicities = [SIX["DEGREES"][key] for key in SIX["PAIR"] for _ in range(2)]
    weights = [F(n, sum(multiplicities)) for n in multiplicities]
    assert weights == [F(1, 3), F(1, 3), F(1, 6), F(1, 6)]
    tagged_total = sum(
        q * (log2(n) - log2(q)) for n, q in zip(multiplicities, weights, strict=True)
    )
    assert isclose(tagged_total, log2(12), abs_tol=1e-12)
    for collar, r in data.items():
        w, *others, z = r["landmarks"]
        roster = r["roster"]
        cases = r["cases"]
        assert (w, z) == (six[collar]["w"], six[collar]["z"]) and others == roster[
            str(w)
        ]["doors"]
        pilots = cases["00/00"]
        deco = CHANNEL["date_decoder"](standards[collar]["tests"]["00/00"], z)
        if collar == "3":
            held = six[collar]["windows"]["ordinary 73-96"]["reports"]
            counts = Counter(
                CHANNEL["decode"](CHANNEL["receipts"](word), deco) for word in held
            )
            assert (counts[1, 1], counts[1, 2]) == (4, 2)
        assert set(cases) == {"00/00"} | {"/".join(h) for h in SIX["SECTOR"]}
        before = cases["00/11"]["before"]
        for h in SIX["SECTOR"]:
            pair = "/".join(h)
            sums = SIX["sums"](h)
            case = cases[pair]
            assert case["before"] == before
            for report, actual in [("ordinary", sums), ("crossed", (1, 3 - sums[1]))]:
                shot = case[report]
                pilot = pilots[f"pilot1{actual[1]}"]
                assert shot["funded"] == pilot["funded"]
                assert shot["credits"] == pilot["credits"]
                assert (
                    CHANNEL["decode"](CHANNEL["receipts"](shot["to_z"]), deco) == actual
                )
                assert shot["book"] == pilot["book"]
                if report == "ordinary":
                    assert shot["guide"] == pilot["guide"]
        for pilot in pilots.values():
            ray = TRACE(25, pilot["guide"]["words"], roster)
            assert ray[0] == 25 and len(ray) > 1
            for h, record in pilot["book"]["local"].items():
                if int(h) in (w, z):
                    assert record[1] == pilot["credits"][0 if int(h) == w else 1]
                count = sum(
                    t % 8 >= 3
                    for t in bytes.fromhex(pilot["guide"]["words"].get(h, ""))
                )
                assert pilot["guide"]["book"]["local"][h][1] == record[1] + count
        for n in (24, 96):
            rows = {"before": before}
            for c, p in (("11", pilots["pilot11"]), ("12", pilots["pilot12"])):
                rows[c] = p["book"]
                rows[c + " early"] = p["guide"]["book"]
            geom = {k: geometry(r["landmarks"], roster, v, n) for k, v in rows.items()}
            tables(collar, n, geom)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
