"""Glue two echo baselines using all three observers' signed receipts on every eligible run."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RADAR = run_path(str(HERE / "reciprocal.py"))
PREFIX = RADAR["PREFIX"]
LOAD = RADAR["TRAIN"]["load"]
H, T, X = 788046, 788043, 788045
D_HT = F(1, 8)
# Rational endpoints enclosing the proposed (1/8)*sqrt(95/96).
BRACKET = F(31, 250), F(1, 8)


def constraints(rows, chart, edge, formation, stations, arm):
    """Dates have the form a+b*d_HX; each comparable pair gives a strict inequality."""
    h, t, x = stations
    assert edge in ((h, t), (h, x))
    ticks = Counter()
    prior_x = sum(byte % 8 >= 3 for byte in bytes.fromhex(formation.get(str(x), "")))
    assert prior_x == int(arm == "C3")
    assert all(str(u) not in formation for u in (h, t))
    records = [{"words": formation}, *rows]
    _, _, topo, parents, _ = PREFIX["R"]["clock_order"](records, chart, edge)
    site, payments, _ = PREFIX["streams"](records, chart, edge)
    fixed = {}
    for node, (home, _, arrived, _) in site.items():
        if not arrived or home not in stations:
            continue
        ticks[home] += 1
        if home == h:
            date = F(ticks[h])
        elif home == t and arm != "C3":
            date = F(-57, 32) + F(21, 16) * ticks[t]
        else:
            # Both quiet X clocks use this chart, counting new receipts from
            # the restored cut. On C3 its previous formation receipt is X_0.
            index = ticks[home] - (prior_x if home == x else 0)
            date = F(1, 16) + F(3, 4) * index
        fixed[node] = (date, 0)
    designated = RADAR["echo_tickets"](rows, chart, edge)
    assert len(designated) == 2 * len(rows)
    for slot, u, v, k in designated:
        halves = payments[slot + 1, u, v, k]  # formation occupied slot zero
        issue, arrival = halves["send"][0], halves["receive"][0]
        assert issue not in fixed and fixed[arrival][1] == 0
        hear = fixed[arrival][0]
        fixed[issue] = (hear - D_HT, 0) if edge[1] == t else (hear, -1)

    before = {}
    slopes = []
    for node in topo:
        earlier = set()
        for parent in parents[node]:
            earlier.update(before[parent])
            if parent in fixed:
                earlier.add(parent)
        before[node] = earlier
        if node in fixed:
            a, b = fixed[node]
            for parent in earlier:
                c, d = fixed[parent]
                slopes.append((a - c, b - d))
    # Construct a strict dating for every endpoint, including all bystanders,
    # at each end of the enclosing interval. Convex interpolation gives one at
    # the exact algebraic length because all prescribed dates depend affinely on it.
    for transit in BRACKET:
        dated = {node: a + b * transit for node, (a, b) in fixed.items()}
        PREFIX["R"]["extend_dates"](topo, parents, dated)
    return slopes


def programmes(reference, first, second, arm):
    opening = reference["trials"][arm]
    for panel, baseline in ((reference, "original"), (first, "HT"), (second, "HX")):
        trial = panel["trials"][arm]
        assert panel["sources"] == reference["sources"]
        assert trial["formation"] == opening["formation"]
        assert trial["opening_bids"] == opening["opening_bids"]
        for station in panel["roster"].keys() & reference["roster"].keys():
            assert panel["roster"][station] == reference["roster"][station]
        entries = trial["continuation"]
        if baseline == "original":
            entries = {"6+6": entries}
        elif baseline == "HT":
            assert set(entries) == {"3", "9", "6+3", "6+9"}
        else:
            assert set(entries) == {"4", "6", "8"}
        for name, run in entries.items():
            chart = panel["roster"]
            edge = tuple(run["edge"])
            assert tuple(k % 1_000_000 for k in edge) == (
                (H, X) if baseline == "HX" else (H, T)
            )
            earlier = int(baseline == "HX" and arm == "C3")
            assert run["opening_clocks"] == [[0, 0], [earlier, earlier]]
            prefix = []
            for row in run["rounds"]["on_reply"]:
                silent = all(not row["words"].get(str(j)) for j in panel["sources"])
                if (
                    not row["returned"]
                    or not silent
                    or row["bids"] != opening["opening_bids"]
                ):
                    break
                prefix.append(row)
            expected = (
                0
                if (baseline, name) in (("HT", "3"), ("HX", "4")) and arm != "C3"
                else 1
                if (baseline == "HT" and "+" not in name)
                or (baseline == "HX" and name == "4")
                else 2
            )
            assert len(prefix) == expected
            if prefix:
                yield prefix, chart, edge, opening["formation"]


def main():
    original = LOAD(RADAR["PREFIX_FILE"].parent.parent / "same_source/books.json.gz")
    first = LOAD(HERE / "books.json.gz")
    second = LOAD(HERE / "second_baseline/books.json.gz")
    assert BRACKET[0] ** 2 < F(95, 96) * D_HT**2 < BRACKET[1] ** 2
    assert set(original) == set(first) == set(second) == {"14", "18"}
    for width in original:
        ref = original[width]
        chart = ref["roster"]
        stations = tuple(
            next(int(u) for u in chart if int(u) % 1_000_000 == s) for s in (H, T, X)
        )
        for arm in ("C3", "blank", "direct"):
            slopes = [(F(0), 1)]  # positive travel time
            cases = volleys = 0
            for rows, roster, edge, formation in programmes(
                ref, first[width], second[width], arm
            ):
                cases += 1
                volleys += len(rows)
                slopes.extend(constraints(rows, roster, edge, formation, stations, arm))
            assert (cases, volleys) == ((8, 13) if arm == "C3" else (6, 11))
            assert all(a > 0 for a, b in slopes if not b)
            lo = max(-a / b for a, b in slopes if b > 0)
            hi = min(-a / b for a, b in slopes if b < 0)
            assert (lo, hi) == (0, F(3, 16))
            print(
                width,
                arm,
                cases,
                "programmes,",
                volleys,
                "volleys: X period 3/4, offset 1/16; sharp H-X transit",
                lo,
                hi,
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
