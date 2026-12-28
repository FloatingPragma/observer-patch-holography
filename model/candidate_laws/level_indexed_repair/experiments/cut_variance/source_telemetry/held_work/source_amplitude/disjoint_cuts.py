"""Check variance composition on three separately counted closed boundaries."""

import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[2]
sys.path.insert(0, str(CUT.parent))
from cut_variance.verify import counts  # noqa: E402
from cut_variance.source_telemetry.held_work.verify import book, incidence, load  # noqa: E402

A = {4, 15, 28, 17, 6}
B = {0, 7, 18, 35, 56, 37, 20, 39, 22, 11, 2, 24, 43, 66, 45, 26, 47, 30}
MENUS = {
    "all": range(16),
    "even": [m for m in range(16) if m.bit_count() % 2 == 0],
    "matched": [0, 5, 10, 15],
    "opposite": [3, 6, 9, 12],
}


def boundary(region, sites):
    seen = {min(region)}
    pending = list(seen)
    while pending:
        h = pending.pop()
        for v in sites[h]["near"]:
            if v in region and v not in seen:
                seen.add(v)
                pending.append(v)
    assert seen == region
    # Only working doors can be paired with the other endpoint.
    return [((h, j), (v, sites[v]["near"].index(h))) for h in sorted(region)
            for j, v in enumerate(sites[h]["near"]) if v not in region]


def compare(rows, masks):
    sample = [rows[m]["net"] for m in masks]
    n = len(sample)
    x, y, z = zip(*sample, strict=True)
    mx, my, mz = [Fraction(sum(col), n) for col in (x, y, z)]
    vx, vy, vz = [sum((value - avg) ** 2 for value in col) / n
                  for col, avg in ((x, mx), (y, my), (z, mz))]
    cov = sum((a - mx) * (b - my) for a, b in zip(x, y, strict=True)) / n
    assert vz == vx + vy + 2 * cov and vx == vy == Fraction(1, 2)
    pairs = Counter(zip(x, y, strict=True))
    independent = all(n * pairs[a, b] == x.count(a) * y.count(b)
                      for a in set(x) for b in set(y))
    return dict(independent=independent, covariance=str(cov), regionalVariances=[str(vx), str(vy)],
                unionVariance=str(vz), bothOne=str(Fraction(pairs[1, 1], n)),
                marginalProduct=str(Fraction(x.count(1) * y.count(1), n**2)))


def parity_entropy(rows):
    nets = [row["net"] for row in rows]
    pairs = Counter((x, y) for x, y, z in nets)
    marginals = [Counter(col) for col in zip(*nets, strict=True)]
    slopes = {}
    for (x, y), count in pairs.items():
        base = Fraction(count, len(rows))
        assert base == Fraction(marginals[0][x] * marginals[1][y], len(rows) ** 2)
        slopes[x, y] = base * (-1) ** (x + y)
    # Constant marginals and constant cross moment, verified as slopes
    # on the whole affine path of preparations.
    for axis in (0, 1):
        for value in marginals[axis]:
            assert sum(dp for pair, dp in slopes.items() if pair[axis] == value) == 0
    assert sum(x * y * dp for (x, y), dp in slopes.items()) == 0
    assert sum((-1) ** z * z**2 for x, y, z in nets) == 0
    plus = sum(dp for dp in slopes.values() if dp > 0)
    minus = sum(dp for dp in slopes.values() if dp < 0)
    assert (plus, minus) == (Fraction(1, 2), Fraction(-1, 2))
    ratios = {}
    for t in (Fraction(-1, 2), Fraction(1, 2)):
        for pair, count in pairs.items():
            base = Fraction(count, len(rows))
            assert (base + t * slopes[pair]) / base == 1 + t * (-1) ** sum(pair)
        ratios[str(t)] = str((1 + t) / (1 - t))
    return dict(logRatioCoefficient=str(-plus), evenToOddLikelihoodRatio=ratios)


def replay():
    out = {}
    for seed in (1499, 1500, 1501):
        directory = CUT / "nested_sources" if seed == 1501 else CUT
        original = load(directory / f"books-202-{seed}.json.gz")
        sites = {int(h): row for h, row in original["sites"].items()}
        assert A.isdisjoint(B)
        cuts = [boundary(region, sites) for region in (A, B, A | B)]
        assert list(map(len, cuts)) == [7, 20, 25]
        assert [(h, v) for h in A for v in sites[h]["near"] if v in B] == [(15, 30)]
        bridge = [(h, sites[h]["near"].index(v)) for h, v in ((15, 30), (30, 15))]
        rows = []
        for mask in range(16):
            raw = original["modes"]["location"]["runs"][str(mask)]
            grants = [pair[bool(mask & (1 << i))] for i, pair in enumerate(original["sourcePairs"])]
            paid = counts(raw, sites, grants, original["sink"])
            gross = [[sum(paid.get(k, 0) for k in side) for side in zip(*cut, strict=True)]
                     for cut in cuts]
            interface = [paid.get(k, 0) for k in bridge]
            for side in (0, 1):
                assert gross[0][side] + gross[1][side] == gross[2][side] + sum(interface)
            net = [outgoing - incoming for outgoing, incoming in gross]
            assert net == [sum(h in region for h in grants) for region in (A, B, A | B)]
            assert net[2] == net[0] + net[1]
            rows.append(dict(mask=mask, outwardInward=gross, net=net, internalDirections=interface))
        statistics = {name: compare(rows, masks) for name, masks in MENUS.items()}
        assert [s["independent"] for s in statistics.values()] == [True, False, False, False]
        assert [s["covariance"] for s in statistics.values()] == ["0", "0", "1/2", "-1/2"]
        assert [s["unionVariance"] for s in statistics.values()] == ["1", "1", "2", "0"]
        assert statistics["even"]["bothOne"] == "1/2" and statistics["even"]["marginalProduct"] == "1/4"
        out[str(seed)] = dict(rows=rows, exposures=statistics, entropySlope=parity_entropy(rows))
        if seed == 1500:
            raw = original["modes"]["location"]["runs"]["0"]
            records, _, _, sent, received, _, _ = incidence(sites, book(raw["words"]))
            ticket = min(t for t in sent if t[:2] == bridge[0])
            out[str(seed)]["firstInternal15to30OnMask0"] = dict(
                ticket=list(ticket), issued=list(records[sent[ticket]][:3]),
                received=list(records[received[ticket]][:3]))
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("enable assertions")
    out = replay()
    path = HERE / "disjoint.json"
    if args.record:
        path.write_text(json.dumps(out, separators=(",", ":")) + "\n")
    assert json.loads(path.read_text()) == out
    print("Verified 48 clearings, 144 boundaries and four exposure controls on each opening.")
