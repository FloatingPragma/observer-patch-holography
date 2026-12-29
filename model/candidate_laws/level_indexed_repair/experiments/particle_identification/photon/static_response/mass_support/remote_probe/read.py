"""Read the purchased profiles and each end of the exterior responses."""

from collections import Counter
from fractions import Fraction as F
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def exposure(data, row, boundary, pair, pattern):
    sites, chart = data["sites"], data["chart"]
    assert len(sites) == len(set(sites)) == 24 and data["ballast_site"] not in sites
    active = set(sites[: 12 if boundary == "return" else 6])
    expected = [0 if pattern == "off" else 160] * 6
    if pattern.isdigit():
        j = int(pattern)
        for distance, weight in ((0, 8), (1, -3), (-1, -3)):
            expected[(j + distance) % 6] += 40 * weight
    if pair:
        expected[3] += 1
        expected[4] += 1
    assert row["grants"] == expected and row["ballast"] == 80 * (pattern == "base")
    if pattern != "off":
        assert sum(expected) + row["ballast"] == 1040 + 2 * pair
    holdings = Counter({u: int(u in active) for u in sites})
    holdings.update(dict(zip(sites[:6], expected, strict=True)))
    sent, received, clocks = Counter(), Counter(), Counter()
    for i, u in enumerate(sites):
        doors, inputs = chart[str(u)]
        hand = data["hand"][i]
        for code in bytes.fromhex(row["books"].get(str(u), "")):
            assert 0 <= code < 6
            if code < 3:
                assert u in active and code == hand and holdings[u] > 1
                hand = (hand + 1) % 3
                holdings[u] -= 1
                sent[u, doors[code]] += 1
            else:
                holdings[u] += 1
                received[inputs[code - 3], u] += 1
                clocks[u] += 1
        if not pair:
            assert hand == data["hand"][i]
    assert set(row["books"]) <= set(map(str, sites)) and sent == received
    assert all(holdings[u] == 1 for u in active)
    assert sum(holdings[u] for u in sites if u not in active) == sum(expected)
    terminals = sites[12:] if boundary == "return" else sites[6:12]
    prices = row["bids"]
    assert set(prices) == (set(map(str, terminals)) if pattern == "off" else set())
    for u in terminals if pattern == "off" else ():
        cost, out, v, inc, date = prices[str(u)]
        assert cost == max(0, 2 - holdings[u])
        assert out == data["hand"][sites.index(u)] and chart[str(u)][0][out] == v
        assert (
            3 <= inc <= 5 and chart[str(v)][1][inc - 3] == u and date == clocks[v] + 1
        )
    if pair and pattern == "off":
        assert sorted(holdings[u] for u in terminals)[-2:] == [1, 1]
    return sent, clocks, holdings


def read(data):
    panels = data["panels"]
    assert len(panels) == 40
    sites = data["sites"]
    u, v = sites[0], sites[6]
    results = {}
    for boundary in ("hold", "return"):
        for backward in (0, 1):
            by_pair = []
            for pair in (0, 1):
                records = {}
                for name in ("off", "base", "2", "3", "4"):
                    row = panels[f"{boundary}/{backward}/{pair}/{name}"]
                    records[name] = exposure(data, row, boundary, pair, name)
                by_pair.append(records)
                base = records["base"][0][u, v]
                shifts = [records[s][0][u, v] - base for s in ("2", "3", "4")]
                assert (base, shifts) == (
                    (240, [0, 0, 0]) if boundary == "return" else (160, [-3, -2, -3])
                )
                first = -shifts[1]
                second = 8 * shifts[1] - 3 * (shifts[0] + shifts[2])
                if first:
                    assert F(second, 3 * first) == F(1, 3)
                else:
                    assert second == 0
                results[boundary, backward, pair] = (first, second)
            for name in ("base", "2", "3", "4"):
                signal = by_pair[0][name][0]
                both = by_pair[1][name][0]
                background = by_pair[1]["off"][0]
                assert both == signal + background
    return results


def main():
    with gzip.open(HERE / "books.json.gz", "rt") as stream:
        levels = json.load(stream)
    assert set(levels) == {"1", "202"} and levels["202"]["sites"][0] == 32670721
    assert read(levels["1"]) == read(levels["202"])
    print(
        "Returning exterior: residuals 0, 0. Held exterior: 2, 2; effective shift 1/3."
    )
    print(
        "Two additional grants filled separate outlets; their full directed counts add in every arm."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
