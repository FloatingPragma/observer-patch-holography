"""Read both ends of each ticket, the independent work panels and late probes."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PAIR = runpy.run_path(str(HERE.parent / "read.py"))
BASE, PRICES, decode = PAIR["BASE"], PAIR["BASE"]["PRICES"], PAIR["decode"]
NOMINAL = (F(1), F(2, 3))


def audit(program, roster, sites, grants):
    ring, rim = sites[:6], sites[6:]
    edges, credits, combined = Counter(), Counter(), defaultdict(str)
    outcomes, stages = [], []
    prior = None
    for row, expected in zip(program, grants, strict=True):
        if prior is not None:
            assert row["cold"] == prior
        assert row["grants"] == [ring[i] for i in expected]
        before = PRICES(row["cold"], roster, edges, credits)
        state = dict(before)
        for i in expected:
            u = ring[i]
            n, k = state[u]
            state[u] = n + 1, k
        assert PRICES(row["admission"], roster, edges, credits) == state
        science = defaultdict(str)
        for cut in row["cuts"]:
            flow, dates = decode(cut["entries"], roster)
            # Every issuing station follows its own paid ready doors at this cut.
            for name, word in cut["entries"].items():
                u = int(name)
                for b in bytes.fromhex(word):
                    n, k = state[u]
                    if b < 3:
                        assert b == k and n >= 2
                        state[u] = n - 1, (k + 1) % 3
                    else:
                        state[u] = n + 1, k
                science[name] += word
                combined[name] += word
            edges.update(flow)
            credits.update(dates)
            assert state == PRICES(cut["panel"], roster, edges, credits)
        prior = row["cuts"][-1]["panel"] if row["cuts"] else row["admission"]
        saved = BASE["terminal_savings"](row["cold"], prior, rim)
        hits = {}
        for i, (s, labels) in enumerate(zip(saved, BASE["TASKS"], strict=True)):
            if any(s):
                assert (
                    s == (1, 1, 1) and before[rim[i]][0] == 0 and state[rim[i]][0] == 1
                )
                sign = 1 if i < 3 else -1
                hits[i] = F(
                    sum(v for v, t in zip(s, labels, strict=True) if t == sign), 3
                )
        assert len(hits) == len(expected)
        outcomes.append(hits)
        stages.append(dict(science))
    return outcomes, stages, dict(combined), prior, edges, credits


def histories(group, words):
    sites = group["sites"]
    by_site = {}
    for name, s in words.items():
        out, inc = group["roster"][name]
        by_site[sites.index(int(name))] = tuple(
            (b < 3, sites.index(out[b] if b < 3 else inc[b - 3]))
            for b in bytes.fromhex(s)
        )
    issued = Counter(
        (i, j) for i, entries in by_site.items() for paid, j in entries if paid
    )
    received = Counter(
        (j, i) for i, entries in by_site.items() for paid, j in entries if not paid
    )
    assert issued == received
    return by_site


def threshold_rows(group, panels):
    sites, chart = group["sites"], group["roster"]

    def totals(panel):
        rows = []
        for u in sites[6:12]:
            proof = panel[str(u)]
            assert len(proof) == 3
            costs = {}
            for j, (funds, door, v, receipt) in enumerate(proof):
                assert door == (proof[0][1] + j) % 3 and chart[str(u)][0][door] == v
                assert 3 <= receipt < 6 and chart[str(v)][1][receipt - 3] == u
                assert funds == proof[0][0] + j
                costs[sites.index(v)] = funds
            rows.append(costs)
        return rows

    original = totals(panels["cold"])
    assert all(min(row.values()) == 2 for row in original)
    result = {}
    expected = {"34": ({2, 3}, {1, 4}), "43": ({2, 4}, {1, 3})}
    for key, pairs in expected.items():
        cuts = [original, *(totals(panel) for panel in panels[key])]
        for a, b, hits in zip(cuts[:-1], cuts[1:], pairs, strict=True):
            for i, (x, y) in enumerate(zip(a, b, strict=True)):
                assert x.keys() == y.keys() and all(
                    x[v] - y[v] == int(i in hits) for v in x
                )
        result[key] = cuts
    return result


def check_kinematics(high, low):
    assert high > low > 0

    # Coefficients a,b in M=aR+b, verified directly from the two mass shells.
    def coeff(x, y):
        return y / x, (y * y - x * x) / (2 * x)

    mid = coeff(high, high)
    assert mid == coeff(low, low) == (1, 0)
    hi, lo = coeff(low, high), coeff(high, low)
    assert hi[0] - 1 == (high / low) * (1 - lo[0]) and hi[1] == -(high / low) * lo[1]
    slope, intercept = hi[0] + lo[0] - 2, hi[1] + lo[1]
    assert slope == (high - low) ** 2 / (high * low)
    assert intercept == slope * (high + low) / 2
    threshold = -lo[1] / lo[0]  # require M_low >= 0
    return hi, lo, slope, intercept, threshold


def main():
    d = BASE["load"](HERE / "books.json.gz")
    extra = BASE["load"](HERE / "continuation.json.gz")
    ring, rim = d["ring"], d["rim"]
    programmes = {
        "AB": [(3, 3), (4, 4)],
        "BA": [(4, 4), (3, 3)],
        "joint": [(3, 3, 4, 4)],
        "A": [(3, 3)],
        "B": [(4, 4)],
        "quiet": [()],
    }
    high, low = NOMINAL
    matched = [{2: high, 3: high}, {1: low, 4: low}]
    crossed = [{2: high, 4: low}, {1: low, 3: high}]
    for num, group in enumerate(d["groups"]):
        cases = group["cases"]
        assert cases["A"][0] == cases["AB"][0] and cases["B"][0] == cases["BA"][0]
        rows = {
            k: audit(cases[k], group["roster"], ring + rim, v)
            for k, v in programmes.items()
        }
        ab, ba, joint = (rows[k] for k in ("AB", "BA", "joint"))
        assert ab[0] == matched and ba[0] == crossed
        assert joint[0] == [{1: low, 2: high, 3: high, 4: low}]
        assert (
            ab[3:] == ba[3:] == joint[3:]
        )  # all twelve raw price panels, link totals and credits
        keys = ab[2].keys() | ba[2].keys()
        assert {u for u in keys if ab[2].get(u) != ba[2].get(u)} == {str(ring[2])}
        for i in (3, 4):
            assert ab[2][str(ring[i])] == ba[2][str(ring[i])] == joint[2][str(ring[i])]
            assert len(bytes.fromhex(ab[2][str(ring[i])])) == 2 and ab[5][ring[i]] == 0
        if num == 0:
            assert extra["202"]["records"]["34"]["science"] == ab[1]
            assert extra["202"]["records"]["43"]["science"] == ba[1]
        print("Receiving priority", num, "matched and crossed:", ab[0], ba[0])
    thresholds = BASE["load"](HERE / "thresholds.json.gz")
    comparison = []
    for level in ("202", "1"):
        lab = extra[level]
        left, right = (lab["records"][name] for name in ("34", "43"))
        assert left["late"] == right["late"]
        late = [histories(lab, left["late"][str(n)]) for n in range(4)]
        assert [sum(map(len, a.values())) // 2 for a in late] == [0, 5, 7, 10]
        science = [[histories(lab, w) for w in arm["science"]] for arm in (left, right)]
        comparison.append((science, late, threshold_rows(lab, thresholds[level])))
    assert comparison[0] == comparison[1]
    hi, lo, a, b, r0 = check_kinematics(high, low)
    assert (hi, lo) == ((F(3, 2), F(5, 12)), (F(2, 3), F(-5, 18)))
    assert (a, b, r0, a * r0 + b) == (F(1, 6), F(5, 36), F(5, 12), F(5, 24))
    print(
        "Only ring station 2 has different science words. Late probes match, also on complete Level 1."
    )
    print(
        "Conditional masses:",
        hi,
        lo,
        "and R; upper/lower gap = 3/2; missing-work difference >= 5/24.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
