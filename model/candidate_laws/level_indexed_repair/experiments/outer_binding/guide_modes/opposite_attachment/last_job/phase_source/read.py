"""Read the holdings, prices, complete flights and clock brackets from bilateral books."""

import gzip
import json
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RELEASE = run_path(str(HERE.parent / "read.py"))
CLOCK = run_path(str(HERE.parent / "reference/clock_transfer/read.py"))
SITES = (415, 419, 486, 559, 628)
SURVEY = (352, *SITES)
TARGETS = {"long": (482, 482, 419, 486, 555), "short": (352, 356, 421, 636, 711)}
BUYER = 195


def readfile(path):
    raw = path.read_bytes()
    return json.loads(gzip.decompress(raw) if path.suffix == ".gz" else raw)


def egress(decisions, chart, source, receiver):
    decisions[source].append(chart[source][0].index(receiver))
    decisions[receiver].append(3 + chart[receiver][1].index(source))


def decode(raw):
    return {int(u): bytes.fromhex(w) for u, w in raw.items()}


def installation(row, n, mode, chart, holdings, hands):
    paid = defaultdict(bytearray)
    quantities = Counter()
    opening = {}

    def purchase(site):
        assert holdings[site] == 1
        slot = hands[site]
        v = chart[site][0][slot]
        egress(paid, chart, site, v)
        quantities[site] += 1
        hands[site] = (slot + 1) % 3
        return slot

    if mode != "untouched":
        for site in SURVEY:
            opening[site] = purchase(site)
            purchase(site)
            purchase(site)
            assert hands[site] == opening[site]
        if mode != "sham":
            target = mode if mode != "firstOnly" else ("short" if n == 354 else "long")
            for site, v in zip(SITES, TARGETS[target], strict=True):
                if mode == "firstOnly" and site != 415:
                    continue
                while chart[site][0][hands[site]] != v:
                    purchase(site)
        for _ in range(28 - sum(quantities.values())):
            purchase(203)
        assert sum(quantities.values()) == 28
    assert paid == decode(row["setup"])
    assert quantities == {int(u): c for u, c in row["funds"].items()}
    assert opening == {int(u): v for u, v in row["survey"].items()}
    if opening:
        assert chart[352][0][opening[352]] == (299 if n == 358 else 415)
        expected = "long" if n == 354 else "short"
        assert tuple(chart[u][0][opening[u]] for u in SITES) == TARGETS[expected]


def marked(row, flight, path, chart):
    returns = [j for j, u in enumerate(flight) if j and u == BUYER]
    assert len(returns) == 4
    prefix = flight[: returns[1] + 1]
    assert set(prefix) & set(path) == {240, BUYER}
    combined = decode(row["combined"])
    expected = defaultdict(bytearray)
    for route in (prefix, path):
        for a, b in zip(route, route[1:]):
            egress(expected, chart, a, b)
    pilot = 3 + chart[BUYER][1].index(152)
    local = combined[BUYER]
    assert local.count(pilot) == 1
    assert bytes(w for w in local if w != pilot) == expected[BUYER][:-1]
    expected[BUYER] = local
    assert expected == combined
    payers = [chart[BUYER][1][w - 3] for w in local if w >= 3]
    assert payers == ([240, 152, 242] if returns[1] > 52 else [240, 242, 152])
    return returns


def verify(with_clocks=True):
    d = readfile(HERE / "tickets.json.gz")
    original = readfile(HERE.parent / "level202.json.gz")
    common = readfile(HERE.parent / "reference/common.json")
    survey = readfile(HERE.parents[2] / "level202.json.gz")
    late = readfile(HERE.parents[1] / "late.json")["202"]
    chart = {int(u): c for u, c in d["chart"].items()}
    for u, c in original["chart"].items():
        if int(u) in chart:
            assert chart[int(u)] == c[:2]
    initial = dict(zip(survey["sites"], late["hands"][:-1], strict=True))
    allroutes = {}
    ratios = {}
    timed = readfile(HERE / "clocks.json.gz") if with_clocks else {}
    for nz, c in sorted(d["cases"].items()):
        n = int(nz)
        holdings = Counter(original["residents"])
        holdings[1091] += n
        hands = defaultdict(int, initial)
        RELEASE["balances"](
            decode(c["preparation"]), chart, holdings, hands, original["sink"]
        )
        assert holdings[BUYER] == 2 and all(
            s <= 1 or u == BUYER for u, s in holdings.items()
        )
        allroutes[n] = paths = {}
        for mode, r in c["benches"].items():
            set_hands = hands.copy()
            installation(r, n, mode, chart, holdings, set_hands)
            p = RELEASE["track"](
                decode(r["books"]), BUYER, chart, holdings.copy(), set_hands
            )
            paths[mode] = p
            assert p[-1] == 547 and 203 not in p
            returns = marked(r, p, common["path"], chart)
            if mode in TARGETS:
                expected = (
                    [2, 40, 42, 48]
                    if n == 358
                    else [2, 62, 64, 70]
                    if mode == "long"
                    else [2, 46, 48, 54]
                )
                assert returns == expected and len(p) - 1 == expected[-1] + 12
                if with_clocks:
                    bins, _, _, _ = CLOCK["verify"](
                        timed[nz][mode], r["combined"], chart
                    )
                    expected_bins = (
                        (12, 9)
                        if n == 358
                        else (19, 14)
                        if mode == "long"
                        else (14, 10)
                    )
                    assert bins[242] == expected_bins and bins[152] == (16, 12)
                    ratios[n, mode] = CLOCK["elapsed_ratio"](bins[242][0], bins[152][0])
                    print(
                        n,
                        mode,
                        "science and reference at 195 and 240",
                        bins[242],
                        bins[152],
                    )
        assert paths["untouched"] == paths["sham"]
    early, late = allroutes[354]["untouched"], allroutes[355]["untouched"]
    assert early != late
    for n in (354, 355, 356):
        assert allroutes[n]["long"] == early and allroutes[n]["short"] == late
        assert allroutes[n]["firstOnly"] not in (early, late)
    held = allroutes[358]
    assert len({tuple(v) for v in held.values()}) == 1
    assert set(SITES).isdisjoint(held["untouched"])
    if with_clocks:
        assert ratios[356, "short"] == (Fraction(13, 16), Fraction(15, 16))
        assert ratios[358, "short"] == (Fraction(11, 16), Fraction(13, 16))
    print(
        "Five paid settings transfer every free ticket on 354, 355 and 356; 358 bypasses all five."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    verify()
