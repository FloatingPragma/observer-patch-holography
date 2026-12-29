"""Which sharp scalar can stay with the single excess on every handoff?"""

from collections import defaultdict, deque
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
load, unpack, join = (BASE[k] for k in ("load", "unpack", "join"))
math = run_path(str(BASE["PRIOR"].parent / "local_calibration/check.py"))
solve, dot = math["solution"], math["dot"]
SITES = range(38)
OUT = range(32, 38)


def walk(data, u, chart):
    roster, hands, ticks = chart
    raw, journals, packets = data["flights"][u]
    words = unpack(raw)
    _, ones, exits, _, total = join(
        words, roster, hands, dict.fromkeys(SITES, 1), {u: 1}
    )
    assert (
        total == len(packets) and sum(exits.values()) == 1 and set(ones.values()) == {1}
    )
    clocks = [p[:] for p in data["known"]]
    pages = [p[:] for p in data["pages"]]
    attached = [[] for _ in SITES]
    time = ticks.copy()
    current = u
    marks = []

    def entry(w, packet, kind):
        i = len(attached[w])
        item = journals[w][i]
        assert item.get("grantsSincePrevious", []) == (
            [1] if (w == u and i == 0) else []
        )
        assert item["previous"] == len(data["opening"][w]) + i - 1
        assert item["kind"] == kind and item["clock"]["credit"] == time[w]
        assert item["packetLabels"] == words[w][i] // 8 == 31
        attached[w].append(tuple(packet))
        return words[w][i] % 8, item

    for src, *packet in packets:
        assert current == src and packet == clocks[src] + pages[src]
        side, issue = entry(src, packet, "debit")
        assert side < 3
        dst = current = roster[src][0][side]
        if dst == 40:
            continue
        time[dst] += 1
        slot, receipt = entry(dst, packet, "credit")
        assert (
            slot == 3 + roster[dst][1].index(src)
            and issue["contact"] == receipt["contact"]
        )
        assert issue["peer"] == receipt["owner"] and issue["owner"] == receipt["peer"]
        clocks[dst] = [max(x, y) for x, y in zip(clocks[dst], clocks[src], strict=True)]
        if dst in (0, 11):
            reporter = int(dst == 11)
            clocks[dst][reporter] = time[dst]
            assert receipt["latestForeignCredit"] == clocks[dst][1 - reporter]
        pages[dst] = [a or b for a, b in zip(pages[dst], pages[src], strict=True)]
        marks.append((dst, time[dst], tuple(map(len, attached))))
    assert current == 40 and len(marks) + 1 == total
    assert all(len(attached[w]) == len(words[w]) == len(journals[w]) for w in SITES)
    # Every local instrument sees the shared opening and this continuation.
    local = [
        (w, words[w], tuple(attached[w]), json.dumps(journals[w], sort_keys=True))
        for w in SITES
    ]
    return local, marks


def panels(roster, radius):
    for w in SITES:
        active = {w}
        for _ in range(radius):
            active |= {v for i in active for v in roster[i][0] if v != 40}
        yield sorted(active)


def matches(paths, roster, radius):
    rings = list(panels(roster, radius))
    same = defaultdict(list)
    for source, (local, marks) in enumerate(paths):
        for w, t, prefix in marks:
            region = rings[w]
            # A panel containing the donor sees its local admission. The
            # full continuation and the prefix at the marked receipt are both given.
            key = w, t, tuple((local[i], prefix[i]) for i in region)
            same[key].append(source)
    pairs = {}
    for (w, t, _), sources in same.items():
        assert len(set(sources)) == len(sources)
        if len(sources) > 1:
            assert not set(sources).intersection(rings[w])
        for i, a in enumerate(sources):
            for b in sources[i + 1 :]:
                pairs.setdefault((a, b), (w, t))
    return pairs


def components(pairs):
    groups = [{i} for i in SITES]
    for a, b in pairs:
        group = groups[a] | groups[b]
        for i in group:
            groups[i] = group
    return sorted(
        [sorted(g) for i, g in enumerate(groups) if i == min(g)], key=lambda x: -len(x)
    )


def route(pairs):
    q = deque([(0, [])])
    seen = {0}
    while q:
        u, steps = q.popleft()
        if u == 1:
            return steps
        for (a, b), view in pairs.items():
            if u not in (a, b):
                continue
            v = a + b - u
            if v not in seen:
                q.append((v, steps + [(u, v, *view)]))
                seen.add(v)
    return None


def audit():
    data = load(HERE / "books.json.gz")
    survey = load(BASE["PRIOR"] / "receipts.json.gz")["19"]
    chart = BASE["measured_chart"](survey)
    roster, _, ticks = chart
    assert data["mask"] == [31] * 38 and len(data["flights"]) == 38
    for w, entries in enumerate(data["opening"]):
        assert len(entries) == 1 + len(bytes.fromhex(survey["cold"][str(w)]))
        assert entries[-1]["clock"]["credit"] == ticks[w]
    old = load(HERE.parent / "receipts.json.gz")
    for u, flight in enumerate(old["flights"]):
        assert data["flights"][u][0] == flight["words"]
    paths = [walk(data, u, chart) for u in SITES]
    V = [
        [F(sum(x % 8 == 1 for x in bytes.fromhex(row[str(i)])), 6480) for i in OUT]
        for row in old["cycles"]
    ]
    pairs = [matches(paths, roster, radius) for radius in range(6)]
    assert sum(len(marks) for _, marks in paths) == 1841
    assert [len(p) for p in pairs] == [415, 252, 64, 22, 2, 0]
    assert all(set(b) <= set(a) for a, b in zip(pairs, pairs[1:]))
    assert components(pairs[0]) == [list(SITES)]
    assert route(pairs[0]) == [(0, 2, 15, 91), (2, 1, 17, 93)]
    assert components(pairs[1]) == [[u for u in SITES if u not in (17, 18)], [17, 18]]
    assert [len(components(p)) for p in pairs] == [1, 2, 14, 24, 36, 38]
    # A sharp label that assigns half to the second component passes
    # every radius-one equality, including the two tied sources.
    assert all((a in (17, 18)) == (b in (17, 18)) for a, b in pairs[1])
    # 15 can distinguish 0 and 1 directly. The equality through 2
    # uses different observers on the same unassisted flight.
    assert paths[0][0][15] != paths[1][0][15]
    assert paths[0][0][15] == paths[2][0][15]
    assert paths[1][0][17] == paths[2][0][17]
    for w, first, second, credit in ((15, 0, 2, 91), (17, 2, 1, 93)):
        for u in (first, second):
            assert [t for v, t, _ in paths[u][1] if v == w][0] == credit
            assert len(paths[u][0][w][2]) == 4
            assert all(packet[:2] == (101, 99) for packet in paths[u][0][w][2])
    # At 25 the compact continuations tie but the stamped packets differ.
    a, b = (paths[u][0][25] for u in (0, 1))
    assert a[1] == b[1] and (a[2][0][0], b[2][0][0]) == (102, 103)
    # Verify all census inputs to the six-dimensional bound.
    inv = BASE["inverse"]({u: v[0] for u, v in roster.items()}, SITES)
    assert V == [[inv[u][i] for i in OUT] for u in SITES]
    assert all(sum(v) == 1 for v in V)

    def diff(i, j):
        return tuple(a - b for a, b in zip(V[i], V[j], strict=True))

    witnesses = {
        (8, 25): (12, 92),
        (16, 27): (13, 91),
        (5, 16): (4, 99),
        (5, 24): (34, 55),
        (10, 12): (25, 77),
    }
    assert all(pairs[3][ij] == value for ij, value in witnesses.items())
    assert [len(list(panels(roster, 3))[w]) for w, _ in witnesses.values()] == [
        21,
        21,
        22,
        15,
        18,
    ]
    matrix = [V[0]] + [diff(*ij) for ij in witnesses]
    algebra = run_path(str(HERE.parent / "transport.py"))
    det, B = algebra["invert"](matrix)
    assert det == F(13, 13996800)

    def coeff(v):
        return algebra["multiply"](v, B)

    assert [coeff(v) for v in matrix] == [
        tuple(int(i == j) for j in range(6)) for i in range(6)
    ]
    assert all(r[0] == 1 for r in B)
    bounds = [sum(map(abs, coeff(v)[1:])) for v in V]
    assert bounds[1] == F(73, 52) and max(bounds) == F(2471, 52)
    assert pairs[4] == {(16, 27): (13, 91), (22, 35): (5, 99)}
    assert 8 not in list(panels(roster, 3))[12] and 8 in list(panels(roster, 4))[12]
    assert paths[8][0][8] != paths[25][0][8]
    # Explicit lookup counterexample on the finite set of radius-four views.
    g = solve([V[0], V[1]] + [diff(*ij) for ij in pairs[4]], [1, F(1, 2), 0, 0])
    assert g == tuple(F(n, 160) for n in (-39999, 5229, 43599, -8109, 0, 0))
    q = [dot(v, g) for v in V]
    assert q[:2] == [1, F(1, 2)] and all(q[a] == q[b] for a, b in pairs[4])
    assert q[8] != q[25]
    return pairs, paths


def replay_frame():
    pairs, paths = audit()
    links = route(pairs[0])
    return {
        "label": "Can a receiver tell the two origins apart?",
        "evidence": "signed_exits/arrival/README.md",
        "substrate": "Release one extra unit at each of 38 workers on separate copies of the same cleared Level 0 sphere. Let it travel without further funding.",
        "observer": "15’s records match for releases from 0 or 2. On the very same flight from 2, observer 17’s records match those for a release from 1. Every packet and local entry through collection agrees in each comparison.",
        "clock": f"15 marks its own credit {links[0][3]}. 17 marks its own credit {links[1][3]}. No shared time is assumed.",
        "reading": "Any sharp reading carried unchanged and readable at every single receiver agrees across all 38 sources. A record left with the payer can evade this conclusion. Electrical identification remains open.",
        "values": [
            {
                "label": "Working arrivals checked",
                "value": f"{sum(len(m) for _, m in paths):,}",
            },
            {
                "label": "Source pairs with a matching receiver",
                "value": str(len(pairs[0])),
            },
            {
                "label": "Pairs still matching within three contacts",
                "value": str(len(pairs[3])),
            },
            {
                "label": "Pairs still matching within four contacts",
                "value": str(len(pairs[4])),
            },
        ],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(replay_frame())
