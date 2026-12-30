"""Read entropy on both sides of a common interface and independently count its traffic."""
from collections import Counter
from fractions import Fraction as Q
import gzip
import json
from math import log
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "forecast.py"))
C = run_path(str(HERE.parents[1] / "continuous/read.py"))
SITES, EDGES = F["SITES"], F["EDGES"]
DIRECTION = (-3, 9, 1, -7)


def from_traffic(row):
    n = sum(row["outside"])
    a, b, c, d = (Q(x, n) for x in row["crossings"])
    q33 = 1 - (a - b)
    q65 = d - c
    q0 = 9 * (b - 3 * q33 / 7)
    return (q0, 1 - q0 - q33 - q65, q33, q65)


def probabilities(counts):
    return tuple(Q(n, sum(counts)) for n in counts)


def fluxes(counts):
    a, b, c, d = counts
    return a-b, c-d, b


def read_bank(panel, book, plan):
    grants = C["read_grants"](panel, book)
    opening = len(F["F"]["LAB"]["WARM"])
    assert [g[1] for g in grants[opening:]] == plan["payers"]
    assert grants[opening][0] == F["F"]["LAB"]["START"]
    assert len(set(g[0] for g in grants[opening:])) == 54
    funding = Counter((g[0], g[1]) for g in grants[opening:])
    assert len(funding) == 54 * len(SITES)
    assert all(n == plan["weights"][SITES.index(u)] for (_, u), n in funding.items())
    return read_exposures(panel, book, grants, opening, len(grants))


def read_exposures(panel, book, grants, opening, end_exposure):
    tapes = list(map(bytes.fromhex, book["books"]))
    begin = book["cuts"][opening-1]
    marks = {str(d): F["empty_table"]() for d in (0, 1)}
    marked_payers = {str(d): Counter() for d in (0, 1)}
    for (_, u, (h, door), last), end in zip(
            grants[opening:end_exposure], book["cuts"][opening:end_exposure], strict=True):
        issued, received = Counter(), Counter()
        for v, tape, lo, hi in zip(SITES, tapes, begin, end, strict=True):
            for byte in tape[lo:hi]:
                if byte < 3:
                    issued[v, panel["doors"][str(v)][byte]] += 1
                else:
                    received[panel["incoming"][str(v)][byte-3], v] += 1
        assert all(issued[e] == received[e] for e in EDGES)
        begin = end
        if h != 33:
            continue
        # Signed crossings come entirely from the endpoint receipts. The funding
        # book offers a disjoint source check and plays no part in the inversion.
        row = marks[str(door)]
        assert last[33] == door
        row["inside"][3*last[0]+last[7]] += 1
        row["outside"][last[65]] += 1
        for i, e in enumerate(EDGES):
            row["crossings"][i] += received[e]
        marked_payers[str(door)][u] += 1
    return marks, marked_payers


def check_survey(survey):
    zeroes = []
    for u in SITES:
        zero, one = (survey[d][str(u)] for d in ("0", "1"))
        assert zero["inside"] == one["inside"] and zero["outside"] == one["outside"]
        assert from_traffic(zero) == tuple(int(v == u) for v in SITES)
        assert one["crossings"][1] == 0
        zeroes.append([Q(n, sum(zero["inside"])) for n in zero["crossings"]])
    # Dropping the reverse count from the decoder leaves two sources
    # indistinguishable. On door 1 every directional mean for those two agrees.
    assert fluxes(zeroes[0])[:2] == fluxes(zeroes[1])[:2]
    assert fluxes(zeroes[0])[2] != fluxes(zeroes[1])[2]
    assert [Q(n, 9) for n in survey["1"]["0"]["crossings"]] == [
        Q(n, 3) for n in survey["1"]["7"]["crossings"]]
    for side in ("0", "1"):
        def totals(key, weights):
            return [sum(w*n for w, n in zip(weights, column, strict=True)) for column in
                    zip(*(survey[side][str(u)][key] for u in SITES), strict=True)]
        baseline = totals("inside", (1, 1, 1, 1))
        variation = totals("inside", DIRECTION)
        assert sum(variation) == sum(totals("outside", DIRECTION)) == 0
        assert sum(fluxes(totals("crossings", DIRECTION))[:2]) == 0
        assert sum(fluxes(totals("crossings", (1, 1, 1, 1)))[:2]) == 12
        assert totals("outside", (1, 1, 1, 1)) == [12]*3
        coefficients = {n: -sum(k for c, k in zip(baseline, variation, strict=True) if c == n)
                        for n in set(baseline) if n}
        assert coefficients == {7: 26, 10: -14, 3: -6, 2: -6}
        assert 7**26 > 10**14 * 3**6 * 2**6


def check_matched_faces(panel, survey):
    """Read two older calendars with the same signed current on each face."""
    active = HERE.parent / "active-books.json.gz"
    equal = HERE.parents[1] / "continuous" / "books.json.gz"
    opening = len(C["F"]["WARM"])
    rows = []
    for path, length in ((equal, 54*4**2), (active, 54*10**2)):
        book = json.loads(gzip.decompress(path.read_bytes()))
        grants = C["read_grants"](panel, book)
        marks, _ = read_exposures(panel, book, grants, opening, opening+length)
        rows.append(marks["0"])
    summary = [tuple(Q(n, sum(row["inside"])) for n in fluxes(row["crossings"]))
               for row in rows]
    assert summary[0][:2] == summary[1][:2] == (Q(5, 12), Q(-1, 12))
    assert summary[0][2] - summary[1][2] == Q(1, 72)
    assert probabilities(rows[0]["outside"]) == probabilities(rows[1]["outside"])
    assert probabilities(rows[0]["inside"]) != probabilities(rows[1]["inside"])
    # The first variation along fixed signed currents transfers marked weight
    # from 7 to 0. Only two cells at count 7 and one at count 10 are affected.
    r0, r7 = (survey["0"][str(u)] for u in (0, 7))
    assert probabilities(r0["outside"]) == probabilities(r7["outside"])
    delta_p = tuple(a - b for a, b in zip(probabilities(r0["inside"]),
                                          probabilities(r7["inside"]), strict=True))
    assert delta_p == (Q(1, 3), Q(1, 3), Q(-2, 3), 0, 0, 0, 0, 0, 0)
    assert from_traffic(rows[0])[0] - from_traffic(rows[1])[0] == Q(1, 8)


def main():
    data = json.loads((HERE / "forecast.json").read_text())
    survey = data["sourceSurvey"]
    check_survey(survey)
    panel = C["F"]["R"]["load"](C["REC"].parents[2] / "books.json.gz")["2026/1"]
    check_matched_faces(panel, survey)
    for name, plan in data["runs"].items():
        book = json.loads(gzip.decompress((HERE / f"{name}-books.json.gz").read_bytes()))
        marks, payers = read_bank(panel, book, plan)
        assert marks == plan["marks"]
        q = from_traffic(marks["0"])
        for side, row in marks.items():
            n = sum(row["inside"])
            assert q == probabilities([payers[side][u] for u in SITES])
            assert Q(n, len(plan["payers"])) == Q(1, 6)
            assert Q(sum(fluxes(row["crossings"])[:2]), n) == Q(1, 3)
            for key in ("inside", "outside"):
                per_source = [probabilities(survey[side][str(u)][key]) for u in SITES]
                prediction = tuple(sum(p*a for p, a in zip(q, col, strict=True))
                                   for col in zip(*per_source, strict=True))
                assert prediction == probabilities(row[key])
            entropy = lambda ns: -sum(float(p)*log(p) for p in probabilities(ns) if p)
            print(name, side, n, q, f"H_inside={entropy(row['inside']):.9f}",
                  f"H_outside={entropy(row['outside']):.9f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    main()
