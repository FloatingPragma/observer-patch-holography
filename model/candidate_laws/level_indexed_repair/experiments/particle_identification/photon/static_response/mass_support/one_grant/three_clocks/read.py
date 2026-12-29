"""Audit receiver clocks and the reciprocal triangle using bilateral receipts."""

from collections import Counter, defaultdict
from fractions import Fraction as F
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SINGLE = run_path(str(HERE.parent / "read.py"))
STATIONS = (0, 2, 4)
FAST = ((0, 4), (4, 2), (2, 0))
SLOW = tuple((v, u) for u, v in FAST)


def decode(pages, chart, rates, span):
    tickets, confirmations = Counter(), Counter()
    history = [[] for _ in range(12)]
    dates = {}
    for u, page in enumerate(pages):
        motor_ticks = 0
        motor_issues = []
        for word in bytes.fromhex(page):
            assert word < 6
            issued = word < 3
            v = chart[u][0 if issued else 1][word if issued else word - 3]
            assert v is not None
            if issued:
                tickets[u, v] += 1
            else:
                confirmations[v, u] += 1
            if u < 12 and v < 12:
                history[u].append((int(issued), v))
            if u in (6, 8, 10):
                j = (u - 6) // 2
                assert not issued
                if v == 12 + j:
                    motor_ticks += 1
                else:
                    assert v == u - 6 and u not in dates and motor_ticks > 0
                    dates[u - 6] = motor_ticks - 1
            if 12 <= u < 15:
                assert issued
                motor_issues.append(v)
        if u in (6, 8, 10):
            assert motor_ticks == 1 + span * rates[(u - 6) // 2]
        if 12 <= u < 15:
            j = u - 12
            assert len(motor_issues) == 3 * (1 + span * rates[j])
            assert motor_issues[0] == 6 + 2 * j and len(set(motor_issues[:3])) == 3
            assert motor_issues == motor_issues[:3] * (len(motor_issues) // 3)
    assert tickets == confirmations
    return tuple(tuple(row) for row in history), dates


def inspect(level):
    with gzip.open(HERE / f"level{level}.json.gz") as f:
        archive = json.load(f)
    with gzip.open(HERE.parent / f"level{level}.json.gz") as f:
        older = json.load(f)
    assert archive["names"][:12] == older["names"][:12]
    assert len(set(archive["names"])) == len(archive["names"]) == len(archive["chart"])
    assert archive["span"] == 15
    openings = SINGLE["roots"]()
    histograms = {}
    reference_paths = {}
    for protocol, declared in archive["protocols"].items():
        runs = archive["runs"][protocol]
        assert len(runs) == 3 * len(openings)
        indices = set(runs) | {archive["blank"][protocol]}
        decoded = {
            i: decode(archive["books"][i], archive["chart"], declared, archive["span"])
            for i in indices
        }
        blank, blank_dates = decoded[archive["blank"][protocol]]
        assert not any(blank) and not blank_dates
        direct = {station: set() for station in STATIONS}
        raw = defaultdict(Counter)
        for k, opening in enumerate(openings):
            for i, src in enumerate(STATIONS):
                hist, dates = decoded[runs[3 * k + i]]
                _, path = SINGLE["strand"](hist, opening, src)
                assert path == reference_paths.setdefault((k, src), path)
                dst = path[-1] - 6
                assert set(dates) == ({dst} if dst in STATIONS else set())
                if dates:
                    raw[src, dst][dates[dst]] += 1
                    if len(path) == 2:
                        assert src == dst
                        direct[dst].add(dates[dst])
        # Calibrate solely on straight one-contact issues before reading cross routes.
        scale = {}
        for station in STATIONS:
            (tick,) = direct[station]
            assert tick > 0
            scale[station] = tick
        assert list(scale.values()) == declared
        normalized = {}
        for (src, dst), panel in raw.items():
            assert all(t % scale[dst] == 0 for t in panel)
            normalized[src, dst] = Counter(
                {t // scale[dst]: n for t, n in panel.items()}
            )
        histograms[protocol] = normalized
    assert histograms["equal"] == histograms["unequal"]
    # The earlier receiver at 0 predicts every distribution using just a cyclic shift.
    earlier = SINGLE["inspect"](level, openings)["clock-first"]
    for (src, dst), panel in histograms["equal"].items():
        assert panel == {t - 1: n for t, n in earlier[(src - dst) % 6].items()}
    return histograms["equal"]


def mean(hist):
    return F(sum(t * n for t, n in hist.items()), hist.total())


def gain(hist, z):
    return sum(n * z**t for t, n in hist.items()) / 320


def compare(h):
    fast, slow = h[FAST[0]], h[SLOW[0]]
    assert fast == {3: 21, 5: 1, 7: 1, 9: 1}
    assert slow == {3: 8, 5: 11, 7: 3, 9: 1, 11: 1}
    assert all(h[edge] == fast for edge in FAST) and all(
        h[edge] == slow for edge in SLOW
    )
    # Hide 0->4 from every predicted number.
    held, a, b = FAST
    pred_mean = sum(mean(h[e]) for e in SLOW) - mean(h[a]) - mean(h[b])
    assert (pred_mean, mean(h[held])) == (8, F(7, 2))
    for z in (F(1), F(1, 2)):
        p, q, r = (gain(h[e], z) for e in SLOW)
        pred = p * q * r / (gain(h[a], z) * gain(h[b], z))
        actual = gain(h[held], z)
        ratio = actual / pred
        if z == 1:
            assert actual == pred == F(24, 320)
        else:
            assert ratio == F(364, 187) ** 3
        print(
            f"Retention {z}: reciprocal forecast {pred}; held {actual}; ratio {ratio}"
        )
    gates = (3, 5, 7, 9, 11)

    def totals(hist):
        return [sum(n for t, n in hist.items() if t <= gate) for gate in gates]

    assert totals(fast) == [21, 22, 23, 24, 24]
    assert totals(slow) == [8, 19, 22, 23, 24]
    delta = pred_mean - mean(fast)
    assert delta / 6 == F(3, 4)
    print("Mean delay predicted from five routes:", pred_mean, "measured:", mean(fast))
    print("Cumulative deliveries at each catcher:", totals(fast), totals(slow))
    return fast, slow


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    ring = inspect(1)
    assert ring == inspect(202)
    compare(ring)
