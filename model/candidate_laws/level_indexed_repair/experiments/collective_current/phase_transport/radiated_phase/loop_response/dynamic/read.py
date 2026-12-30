"""Read phase and DC from bilateral tickets and the two payees' own clock words."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RING = 62832, 62839, 62836, 62795, 62798, 62793
MOTORS = 62845, 63159
OUT = 62834, 63152
PILOTS = RING[1], RING[5]
TICKS = 48


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def receipts(chart, books):
    sent, received = defaultdict(list), defaultdict(list)
    for label, word in books.items():
        u = int(label)
        for value in bytes.fromhex(word):
            ink, port = divmod(value, 8)
            if port < 3:
                v = chart[str(u)][0][port]
                sent[u, v].append(ink)
            else:
                v = chart[str(u)][1][port - 3]
                received[v, u].append(ink)
    assert sent == received
    return Counter({edge: len(stamps) for edge, stamps in sent.items()})


def histogram(chart, row):
    pages = row["words"]
    pairs = receipts(chart, pages)
    for m in MOTORS:
        outs = chart[str(m)][0]
        assert not set(outs).intersection(RING) and all(
            pairs[m, o] == TICKS for o in outs
        )
        assert sum(n for (u, v), n in pairs.items() if v == m) == 0
    bins = {}
    for s, m, ring in zip(OUT, MOTORS, PILOTS, strict=True):
        count = 0
        hist = Counter()
        for w in bytes.fromhex(pages[str(s)]):
            port = w % 8 - 3
            assert 0 <= port <= 2
            source = chart[str(s)][1][port]
            if source == m:
                count += 1
            else:
                assert source == ring and count > 0
                hist[count] += 1
        assert count == TICKS
        bins[s] = hist
    return bins, pairs


def outgoing(chart, paid):
    return [paid[u, next(v for v in chart[str(u)][0] if v not in RING)] for u in RING]


def quarter(hist):
    totals = [sum(n for tick, n in hist.items() if tick % 4 == a) for a in range(4)]
    return totals[0] - totals[2], totals[1] - totals[3]


def main():
    data = load(HERE / "books.json.gz")
    source = load(HERE.parent / "pulses.json.gz")
    initial = load(HERE.parent / "books.json.gz")
    assert set(data) == {"202/44/0/0", "202/44/1/1"}
    expected = ((4, 10, 14, 20, 24, 30, 36), (8, 12, 18, 22, 28, 34, 38))
    for key, pair in data.items():
        assert set(pair) == {"both", "blank"}
        totals = [defaultdict(Counter) for _ in range(2)]
        by_dose = defaultdict(Counter)
        for arm, part in pair.items():
            chart = part["chart"]
            published = initial[key][arm]["charts"]
            assert published.keys() - chart.keys() == {"63112"}
            assert all(
                chart[u] == published[u] for u in published.keys() & chart.keys()
            )
            original = source[key][arm]["crest"]["pass"]
            assert part["arrival"] == original["arrivals"]
            assert [
                [part["start"][str(u)][i] for i in (0, 1)] for u in RING
            ] == original["state"]
            for p in (0, 1):
                part_clock = part["controls"][str(p)]
                for type_, control in part_clock.items():
                    bins, n = histogram(chart, control)
                    pre = receipts(chart, control["preparatory"])
                    if type_ == "noScience":
                        assert not pre and not control["prep"]
                        assert all(not hist for hist in bins.values())
                        assert set(u for (u, v) in n) == set(MOTORS)
                    else:
                        assert type_ == "pilot"
                        for (s, removed, targets), out in zip(
                            control["prep"], OUT, strict=True
                        ):
                            assert removed == part["start"][str(s)][0] - 1
                            k = part["start"][str(s)][1]
                            exits = chart[str(s)][0]
                            assert targets == [
                                exits[(k + j) % 3]
                                for j in range((exits.index(out) - k) % 3)
                            ]
                            assert all(pre[s, v] == 1 for v in targets)
                            assert n[s, out] == 1 and bins[out] == {2 - p: 1}
                for dose in range(40):
                    series = part["runs"][str(p)][str(dose)]
                    counts, n = histogram(chart, series)
                    assert not series["prep"] and all(
                        not w for w in series["preparatory"].values()
                    )
                    assert set(u for u, v in n) <= set(MOTORS) | set(RING)
                    old = original["bids"][str(dose)]
                    same = receipts(published, old["pages"])
                    assert outgoing(chart, n) == outgoing(chart, same)
                    assert old["stock"] == series["closing"] == [1] * 6
                    for out in OUT:
                        if arm == "both":
                            totals[p][out].update(counts[out])
                            by_dose[p, dose, out].update(counts[out])
                        else:
                            totals[p][out].subtract(counts[out])
                            by_dose[p, dose, out].subtract(counts[out])
        for p, bins in enumerate(totals):
            changed = [
                sum(any(by_dose[p, dose, out].values()) for out in OUT)
                for dose in range(40)
            ]
            assert Counter(changed) == {0: 16, 1: 24}
            assert sum(
                any(n < 0 for n in by_dose[p, dose, out].values())
                for dose in range(40)
                for out in OUT
            ) == 10
            for out, times in zip(OUT, expected, strict=True):
                assert {t: n for t, n in bins[out].items() if n} == {
                    t + p: 1 for t in times
                }
            early, late = [sorted(b.elements()) for b in (bins[OUT[0]], bins[OUT[1]])]
            assert all(a < b for a, b in zip(early, late, strict=True))
            assert set(b - a for a, b in zip(early, late, strict=True)) == {2, 4}
            assert sum(b - a for a, b in zip(early, late, strict=True)) == 22
            assert [quarter(bins[out]) for out in OUT] == (
                [(1, 0), (-1, 0)] if p == 0 else [(0, 1), (0, -1)]
            )
            print(
                key,
                "odd first" if p else "even first",
                early,
                late,
                "quarter cycle",
                [quarter(bins[out]) for out in OUT],
            )
    print(
        "Checked all 320 dose-resolved purchases, bilateral clock and pilot payments, and original six-outlet DC totals."
    )


if __name__ == "__main__":
    assert __debug__
    main()
