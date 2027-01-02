"""Compare the eighteenth grant with every width-minimizing sharp six-phase clock."""

from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
NARROW = run_path(str(HERE.parent / "narrow.py"))
LEVELS = NARROW["LEVELS"]
LAB = LEVELS["LAB"]
FLIGHT = run_path(str(HERE.parent / "flight.py"))
DIGEST = "316dde8371c42bd44866b5464bd60c3a3e8409a17cc811812eeeedde19f51108"
T = 108
FLIGHTS = (6, 30, 42)
# Two larger predictors fitted after reading the nineteenth preparation.
REFITS = ((6, (0, 2, 5, 63, 64, 67)), (12, (0, 2, 5, 63, 70, 73)))
SCALES = [(108, d) for d in FLIGHTS] + [(114, d) for d, _ in REFITS]
TEST = {662994: 63, 1728332: 64}


def grids():
    """All increasing six-tuples with 18 disjoint translations apiece."""
    for u in range(2, T, 2):
        # 2d = 2s-u-T, with d and the six phases integral.
        for s in range((T + u) // 2 + 1, T):
            d = s - (T + u) // 2
            forbidden = {(k * d) % T for k in range(-17, 18) if k}
            if 0 in forbidden:
                continue
            for b in range(u + 1, T - s):
                v, t = u + b, s + b
                fixed = 0, u, v, s, t
                if any(y - x in forbidden for x, y in combinations(fixed, 2)):
                    continue
                for r in range(v + 2 * d + 1, s):
                    if any(abs(r - x) in forbidden for x in fixed):
                        continue
                    phases = 0, u, v, r, s, t
                    assert (
                        len({(p + k * d) % T for p in phases for k in range(18)}) == T
                    )
                    yield d, phases


def timing_constraints(sites, chart, run, limits):
    """Remove free dates by longest paths between prescribed dates at P and H."""
    p, h = sites[:2]
    books = {int(u): bytes.fromhex(w) for u, w in run["words"].items()}
    sent, _ = FLIGHT["LINKS"]["match"](chart, books)
    incoming = {y: x for x, y in sent.items()}
    assert len(incoming) == len(sent)
    if p == 662994 and not limits:
        FLIGHT["EQUAL"]["comparison"](sites, books, sent)

    # A receipt has the date of the corresponding issue plus d.
    # A prescribed issue date has the form phase[label] + contact*T + offset*d.
    # Labels 0..5 are at P and 6..11 at H, including H's origin.
    pins = {}
    direct = 0
    for home, peer, base in ((p, h, 0), (h, p, 6)):
        ticks, _ = FLIGHT["CLOCK"]["local"](books[home], home, peer, chart, 192)
        for event, contact in ticks.items():
            root = incoming.get(event, event)
            label = base + books[home][event[1] - 1]
            value = label, contact, -int(event in incoming)
            if root in pins:
                direct += 1
                prev, old, off = pins[root]
                assert (prev, label, value[1] - old, value[2] - off) in (
                    (chart[p][0].index(h), 10, 0, -1),
                    (3 + chart[p][1].index(h), 6, 1, 1),
                )
            else:
                pins[root] = value
    assert direct == 384

    out = defaultdict(list)
    degree = {}
    for u, book in books.items():
        for i in range(1, len(book) + 1):
            event = u, i
            root = incoming.get(event, event)
            degree.setdefault(root, 0)
            if i > 1:
                prev = u, i - 1
                weight = int(prev in incoming) - int(event in incoming)
                out[incoming.get(prev, prev)].append((root, weight))
                degree[root] += 1

    # For each phase of origin keep the greatest lower bound along paths
    # to this issue, in parallel for every flight fraction. All edges are strict.
    todo = [key for key, n in degree.items() if n == 0]
    active = defaultdict(dict)
    for key in todo:
        before = active.pop(key, {})
        if key in pins:
            label, const, coeff = pins[key]
            for src, values in before.items():
                for (n, d), bound in zip(SCALES, values, strict=True):
                    k = src, label, n, d
                    v = bound - const * n - coeff * d
                    if k not in limits or v > limits[k]:
                        limits[k] = v
            before = {label: tuple(const * n + coeff * d for n, d in SCALES)}
        for dest, weight in out[key]:
            right = active[dest]
            for src, values in before.items():
                bound = tuple(
                    x + weight * d for x, (_, d) in zip(values, SCALES, strict=True)
                )
                if src in right:
                    bound = tuple(map(max, right[src], bound))
                right[src] = bound
            degree[dest] -= 1
            if degree[dest] == 0:
                todo.append(dest)
    assert len(todo) == len(degree)
    return len(sent)


def feasible(sites, chart, limits, d, phases, n=T):
    p, h = sites[:2]
    origin = phases[chart[p][0].index(h)] + d - phases[4]
    assert phases[3 + chart[p][1].index(h)] - origin - n == d
    labels = phases + tuple(q + origin for q in phases)
    assert (n, d) in SCALES
    checks = [
        labels[j] - labels[i] > v
        for (i, j, m, step), v in limits.items()
        if (m, step) == (n, d)
    ]
    return bool(checks) and all(checks)


def series():
    last = LAB["archive"](NARROW["BOOK"], NARROW["SHA"])
    held = LAB["archive"](HERE / "books.json.gz", DIGEST)
    for (sites, chart, runs), a, b in zip(LEVELS["series"](), last, held, strict=True):
        for case, k in ((a, 17), (b, 18)):
            assert case["sites"] == sites and set(case["runs"]) == {str(k)}
            assert {int(i): t for i, t in case["chart"].items()} == chart
            runs.append(case["runs"][str(k)])
        yield sites, chart, runs


def verify_source(candidates):
    """Transfer only the phase proportions to the separate source instruments."""
    intervals = HERE.parents[10] / (
        "source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/"
        "source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/"
        "signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/"
        "work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/"
        "repeated/intervals"
    )
    opening = run_path(str(intervals / "turns/opening/read.py"))
    turns = opening["TURNS"]
    source = turns["SOURCE"]
    panels = LAB["archive"](intervals / "turns/books.json.gz", turns["PAID_HASH"])
    shots = LAB["archive"](intervals / "books.json.gz", source["DIGEST"])
    roster = {int(k): v for k, v in shots["roster"].items()}
    sink = shots["sink"]
    local = {
        u: [[-1 if v == sink else v for v in side] for side in both]
        for u, both in roster.items()
    }
    small = {
        k: source["replay"](roster, sink, record["trial"], False)
        for k, record in shots["panels"].items()
    }
    assert set(panels) == set(small) == {"3,3,0,0,0", "4,0,1,0,1", "4,1,1,0,0"}
    passed = []
    for n, d, phase in [(T, *c) for c in candidates] + [(114, *c) for c in REFITS]:
        _, u, v, r, s, t = phase
        if 2 * (r - v) <= n:
            continue
        assert r - v > v + n - t
        # Half-slots allow the direct leg to be half-integral in slots.
        q = tuple(2 * a for a in phase)
        direct = r - v + s - u - n
        offset = q[2] + direct - q[4]
        assert direct > 0
        for k, w in small.items():
            assert source["wider_clock"](w, local, 2 * n, q, offset, direct) > 1000
            row = turns["panel"](k, panels[k], 2 * n, q, direct)
            assert row[:3] == ((132, 332, 346) if k == "4,1,1,0,0" else (130, 320, 342))
        passed.append((2 * n, q, 2 * d, direct))
    assert Counter(row[2] for row in passed) == {60: 33, 84: 4, 12: 1, 24: 1}
    assert opening["opening"](passed) == (620, 162)
    print("All 37 remaining clocks and both refits pass the separate source tests.")


def forecast(sites, chart, old):
    """Use k=0..17 to make all four predictions before reading the last answers."""
    p = sites[0]
    assert len(old) == 18
    for k, run in enumerate(old):
        LAB["replay"](chart, sites, run, {2 + 3 * i: sites[5] for i in range(k)})
    words = [LEVELS["pairs"](run, chart, sites) for run in old]
    assert LEVELS["dimension"]([w[:48] for w in words]) == 144
    LEVELS["forecasts"](words, *LEVELS["patterns"](sites, chart))
    # Check the six phases, including absences, for all 136 contacts.
    codes = FLIGHT["GRID"]["grid_words"](old, p, 6, (0, 2, 4, 6, 8, 10))
    for row in codes:
        assert all(any(row[6 * j + i] == i for j in range(8)) for i in range(6))
    free = words[0]
    calls = {0: tuple((free[i][0], free[i + 2][1]) for i in range(48))}
    for d in FLIGHTS:
        step = 18 * d // T
        assert step * T == 18 * d
        calls[step] = free[step : step + 48]
    ix = TEST[p] - 57
    assert [w[ix] for w in calls.values()] == [(0, 1), (0, 0), (1, 0), (1, 1)]
    return calls


def compare(sites, chart, run, calls):
    p, h, _, s, _, f, _ = sites
    # Replay all signed books. A second pass counts intakes without splitting at 012.
    received = LAB["replay"](chart, sites, run, {2 + 3 * i: f for i in range(18)})[-48:]
    intake = set()
    bits = []
    for code in bytes.fromhex(run["words"][str(p)]):
        if code >= 3:
            payer = chart[p][1][code - 3]
            assert payer not in intake
            intake.add(payer)
        elif intake:
            assert h in intake
            bits.append((int(s in intake), int(f in intake)))
            intake.clear()
            if len(bits) == 104:
                break
    assert tuple(bits[56:]) == received == calls[0]
    misses = {
        k: sum(a != b for a, b in zip(received, v, strict=True))
        for k, v in calls.items()
    }
    assert misses == {0: 0, 1: 48, 5: 24, 7: 36}
    print(p, "at", TEST[p], received[TEST[p] - 57], "mismatches by forecast", misses)
    return misses


def check(full=False):
    candidates = list(grids())
    assert Counter(d for d, _ in candidates) == {6: 275, 30: 33, 42: 4}
    for d, low, high in ((6, 13, 52), (30, 61, 76), (42, 85, 88)):
        gaps = [p[3] - p[2] for e, p in candidates if d == e]
        assert (min(gaps), max(gaps)) == (low, high)
    result = {}
    for sites, chart, runs in series():
        p = sites[0]
        calls = forecast(sites, chart, runs[:-1])
        result[p] = compare(sites, chart, runs[-1], calls)
        # Price all nineteen together. Keep this check apart from the forecasts.
        pairs = [LEVELS["pairs"](r, chart, sites)[:48] for r in runs]
        assert LEVELS["dimension"](pairs) == 152
        FLIGHT["GRID"]["grid_words"](runs, p, 6, (0, 2, 4, 6, 8, 10))
        for d, q in REFITS:
            assert len({(x + k * d) % 114 for x in q for k in range(19)}) == 114
        if full:
            limits = {}
            count = 0
            for k, run in enumerate(runs):
                count += timing_constraints(sites, chart, run, limits)
                if k in (17, 18):
                    assert all(
                        feasible(sites, chart, limits, d, q) for d, q in candidates
                    )
                    assert (
                        count
                        == {662994: (362387, 382808), 1728332: (342338, 361694)}[p][
                            k - 17
                        ]
                    )
                    print(p, k + 1, "releases,", count, "payments, 312 clocks")
            assert all(feasible(sites, chart, limits, d, q, 114) for d, q in REFITS)
    assert result.keys() == TEST.keys()
    if full:
        verify_source(candidates)
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--full"]):
        raise SystemExit(
            "Run with assertions enabled. --full checks all payment dates."
        )
    check(full=bool(sys.argv[1:]))
