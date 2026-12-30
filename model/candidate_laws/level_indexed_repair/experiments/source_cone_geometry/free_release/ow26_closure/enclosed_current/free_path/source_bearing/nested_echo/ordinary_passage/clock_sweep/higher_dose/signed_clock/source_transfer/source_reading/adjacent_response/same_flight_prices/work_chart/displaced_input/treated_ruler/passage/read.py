"""Read the additional work bought while one grant is in free passage."""
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PREVIOUS = run_path(str(HERE.parent / "read.py"))
D = PREVIOUS["D"]
TICKETS = D["BASE"]["tickets"]
ROUTE = D["PRICE"]["F"]["P"]["FREE_READ"]["recorded_route"]
BIDS = (6, 12, 24)
CUTS = ("0", "1", "2", "final")


def sign(x):
    return (x > 0) - (x < 0)


def radial_change(a, b, c, q):
    """Exact sign of (√c−√b) − q(√b−√a), q = second / first duration."""
    assert min(a, b, c, q) > 0
    residual = (1 + q)**2 * b - c - q**2 * a
    if residual < 0:
        return 1
    return sign(4 * q**2 * a * c - residual**2)


def grade(arm, n, readings):
    a, b, c = readings
    steps = (sign(b - a), sign(c - b))
    expected = (1, -1) if arm == "away" else (-1, -1)
    assert steps == expected
    # Square root is strictly increasing; the signs of each leg also hold
    # for the unsquared range on every pair of positive durations.
    assert c - 2*b + a < 0 and radial_change(a, b, c, 1) == -1
    if arm == "away":
        assert c == a
        return "second velocity lower for every positive duration pair"
    # For two decreasing ranges each velocity-change expression strictly
    # increases with q. Establish the threshold brackets using exact arithmetic.
    squared_threshold = Fraction(b - c, a - b)
    lo = {6: 2724, 12: 1709, 24: 1287}[n]
    low, high = Fraction(lo, 1000), Fraction(lo + 1, 1000)
    assert radial_change(a, b, c, low) == -1 and radial_change(a, b, c, high) == 1
    assert 1 < squared_threshold < low < high < 3
    return (f"velocity-change threshold t2/t1 = {squared_threshold} on squared range, "
            f"between {low:.3f} and {high:.3f} on range")


def signed_increment(tape, blank_edges, blank_issues, roster, sink):
    edges, issues = TICKETS(tape, roster, sink)
    # Counter subtraction with '-' discards negative entries. Keep them
    # explicitly until checking the sign of every observed change.
    edges.subtract(blank_edges)
    issues.subtract(blank_issues)
    assert all(x >= 0 for x in edges.values()) and all(x >= 0 for x in issues.values())
    by_issuer = Counter()
    for (u, _), amount in edges.items():
        by_issuer[u] += amount
    assert issues == by_issuer
    return +edges, +issues


def join_books(prefix, suffix):
    return {u: prefix.get(u, "") + suffix.get(u, "") for u in prefix.keys() | suffix.keys()
            if prefix.get(u, "") or suffix.get(u, "")}


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    plan = json.loads((HERE / "forecast.json").read_text())["arms"]
    archive = D["book"](HERE / "books.json.gz")
    previous = D["book"](HERE.parent / "books.json.gz")
    roster, sink, _, _ = PREVIOUS["controls"]()
    for data in (previous, archive):
        D["enroll"](roster, data["enrolled"])
    assert archive["arms"].keys() == plan.keys() == {"away", "toward"}
    source, _, _, _, prep, _ = D["PRICE"]["P"]["inputs"]()
    start = source["panels"]["97"]
    first_books = (start["source"], start["trials"][D["PRICE"]["F"]["WEAK"]]["books"],
                   prep["books"]["97"]["flights"]["0"])
    count = 0
    reordered = comparisons = 0
    preflight_comparisons = []
    for name, expected in plan.items():
        arm = archive["arms"][name]
        assert arm["treatment"] == previous["arms"][name]["treatment"]
        assert arm["flight"] == previous["arms"][name]["grant_at_18"]
        route, _ = ROUTE(18, arm["flight"], roster, sink)
        assert route[:3] == expected["route"]
        sites = sorted({5, *route[:3]})
        assert sites == expected["sites"] and set(arm["cuts"]) == set(CUTS)
        if name == "away":
            # One receive credit at 18 on the complete trip. Its issue and its
            # return are consecutive entries. No fractional times are measured.
            cuts = arm["cuts"]
            assert not cuts["0"]["prefix"]
            assert cuts["1"]["prefix"] == {"18":"01", "35":"03"}
            assert cuts["2"]["prefix"] == {"18":"0105", "35":"0302"}
            assert [cuts[str(j)]["funding"]["6"]["18"][1] for j in range(3)] == [123,124,125]
        reference = {}
        for cut in CUTS:
            group = arm["cuts"][cut]
            j = len(route)-1 if cut == "final" else int(cut)
            prefix = group["prefix"]
            assert ROUTE(18, prefix, roster, sink)[0] == route[:j+1]
            assert join_books(prefix, group["blank"]) == arm["flight"]
            blank_edges, blank_issues = TICKETS(group["blank"], roster, sink)
            assert blank_edges == Counter(zip(route[j:], route[j+1:]))
            keys = set(map(str, BIDS))
            assert set(group["funding"]) == set(group["bids"]) == set(expected["bids"]) == keys
            for n in BIDS:
                signed = group["bids"][str(n)]
                grants = group["funding"][str(n)]
                forecast = expected["bids"][str(n)]
                assert set(signed) == set(grants) == set(forecast["edges"]) == set(map(str, sites))
                paid = {}
                for buyer in sites:
                    key = str(buyer)
                    windows = (*first_books, arm["treatment"], prefix)
                    local_version = sum(len(bytes.fromhex(t.get(key, ""))) for t in windows)
                    assert grants[key] == [buyer, local_version, n]
                    edges, paid[buyer] = signed_increment(signed[key], blank_edges, blank_issues,
                                                         roster, sink)
                    assert [[v, w, k] for (v, w), k in sorted(edges.items())] == forecast["edges"][key]
                    index = n, buyer
                    if cut == "0":
                        reference[index] = edges, paid[buyer]
                    else:
                        assert reference[index] == (edges, paid[buyer])
                    if cut != "final":
                        late = arm["cuts"]["final"]["bids"][str(n)][key]
                        reordered += signed[key] != join_books(group["blank"], late)
                        comparisons += 1
                    count += 1
                radii = [paid[5][5]+paid[v][v]-paid[5][v]-paid[v][5] for v in route[:3]]
                assert radii == forecast["radial_numerators"]
                result = grade(name, n, radii)
                if cut == "final":
                    older = previous["arms"][name]["prices"][str(n)]
                    prior_paid = {int(u): TICKETS(tape, roster, sink)[1] for u,tape in older.items()}
                    shifts = {}
                    for v, measured in zip(route[:3], radii, strict=True):
                        if v in prior_paid:
                            opening = prior_paid[5][5]+prior_paid[v][v]-prior_paid[5][v]-prior_paid[v][5]
                            shifts[v] = measured - opening
                    preflight_comparisons.extend(shifts.values())
                    delta = shifts[route[1]] - shifts[route[0]]
                    step = radii[1]-radii[0]
                    assert delta and sign(step) == sign(step-delta)
                    print(name, n, radii, "over", 3*n, result,
                          "first-step numerator before and during passage", (step-delta, step))
                    if name == "away":
                        a, b, c = radii
                        assert b > a == c
                        # t1+t2=1 receive credit gives t1*t2 <= 1/4. Twice
                        # the change of secant velocity per total duration is
                        # -2*delta_r/(t1*t2) <= -8*delta_r, with equality at t1=t2.
                        print(f"  Closed-return work-range bound −8(√{b}−√{a})/√{3*n}"
                              " per observer-18 receive credit squared")
    assert count == 84
    assert len(preflight_comparisons) == 12 and preflight_comparisons.count(0) == 2
    assert (reordered, comparisons) == (54, 63)
    print("54 of 63 pre-clearance bid word sets differ from blank then final-bid concatenation.")
    print("All 84 bid suffixes, eight blank continuations and signed first two steps passed.")


if __name__ == "__main__":
    main()
