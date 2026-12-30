"""Read directed, paid and returned signals on Z's six enrolled baselines."""

from collections import Counter, deque
from fractions import Fraction as F
from itertools import combinations
from math import isclose, log
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
load = R["load"]
KEYS = R["KEYS"]


def paths(panel):
    """Tie-break in increasing physical address order along the forward side."""
    vs, chart = panel["vertices"], panel["roster"]
    out = {}
    for i, j in combinations(range(4), 2):
        a, b = vs[i], vs[j]
        blocked = set(vs) - {a, b}
        todo = deque([(a,)])
        seen = {a}
        while todo:
            route = todo.popleft()
            h = route[-1]
            if h == b:
                break
            for v in sorted(u for u in chart[str(h)]["doors"] if u is not None):
                if v not in seen | blocked and h in chart[str(v)]["doors"]:
                    todo.append((*route, v))
                    seen.add(v)
        else:
            route = ()
        out[i, j] = route
        out[j, i] = route[::-1]
    return out


def edges(book, chart):
    local = {}
    sent, heard = {}, {}
    for s, data in book.items():
        h = int(s)
        counts = Counter()
        clock = 0
        entries = []
        for idx, byte in enumerate(bytes.fromhex(data)):
            tag, op = divmod(byte, 8)
            incoming = op >= 3
            v = chart[s]["incoming" if incoming else "doors"][op % 3]
            clock += incoming
            ticket = None
            if v is not None:
                a, b = (v, h) if incoming else (h, v)
                counts[a, b] += 1
                ticket = (a, b, counts[a, b])
                (heard if incoming else sent)[ticket] = (idx, tag)
            entries.append((incoming, v, clock, ticket))
        local[h] = entries
    assert sent.keys() == heard.keys()
    assert all(heard[k][1] == tag for k, (_, tag) in sent.items())
    return local, heard


def echoes(lookup, route):
    if not route:
        return []
    local, heard = lookup
    trip = route + route[-2::-1]
    cursor = 0
    result = []
    while len(result) < 6:
        prev = cursor
        depart = None
        waits = []
        arrived = None
        for u, v in zip(trip, trip[1:]):
            tape = local.get(u, ())
            entry = next(
                (
                    (k, c, t)
                    for k, (inc, peer, c, t) in enumerate(tape[prev:], prev)
                    if not inc and peer == v
                ),
                None,
            )
            if entry is None:
                return result
            _, clock, ticket = entry
            if arrived is None:
                depart = clock
            else:
                waits.append((u, clock - arrived))
            index, tag = heard[ticket]
            inc, peer, arrived, t = local[v][index]
            assert inc and t == ticket and peer == u
            prev = index + 1
        cursor = prev
        assert arrived > depart
        result.append((depart, arrived, waits))
    return result


def read(panel):
    routes = paths(panel)
    verts = panel["vertices"]
    out = {}
    for name, s in panel["samples"].items():
        obs = {}
        for i, buyer in enumerate(verts):
            ledger = edges(s["columns"][str(buyer)], panel["roster"])
            for j in range(4):
                if i != j:
                    obs[i, j] = echoes(ledger, routes[i, j])
        out[name] = obs
    return routes, out


def duration(event):
    a, b, _ = event
    return b - a


def check_signals(m, code):
    assert len(m) == 12 and all(m.values())
    signature = tuple(duration(m[0, j][5]) for j in range(1, 4))
    assert signature == code

    # Fit only the first radial pulse from each end. Correct for the
    # receiver's measured interval between receipt and actual reissue.
    def records(i, j):
        a, b, c = m[i, j][0]
        assert len(c) == 1
        return b - a, c[0][1]

    ratios = []
    transits = []
    for j in range(1, 4):
        f, w = records(0, j)
        r, v = records(j, 0)
        q = F(f + v, r + w)
        ratios.append(q)
        transits.append(f - q * w)
    assert ratios == [1, F(3, 2), 1] and transits == [2, F(1, 2), 1]
    assert records(2, 0) == (1, 1)
    fourth = m[0, 2][3]
    assert duration(fourth) == 4 and fourth[2][0][1] == 4
    # A second independent incompatibility with a single static transit.
    # The first two forward waits at station 1 change while Z's duration is 3.
    assert [duration(v) for v in m[0, 1][:2]] == [3, 3]
    assert [v[2][0][1] for v in m[0, 1][:2]] == [1, 0]
    return tuple(
        (duration(m[i, j][0]), duration(m[j, i][0]))
        for i, j in combinations(range(4), 2)
    )


def phase_span(ledger, vertices, sampled):
    z, ack = vertices[0], vertices[2]
    local, heard = ledger
    forward = [
        (t, local[ack][heard[t][0]][2], c)
        for inc, peer, c, t in local[z]
        if not inc and peer == ack
    ]
    # Match actual directed ticket ordinals to the departures of the first,
    # fourth and fifth nonoverlapping returned pulses. No common origin.
    for which, ordinal, start, finish in ((0, 1, 3, 1), (3, 4, 12, 7), (4, 6, 17, 12)):
        ticket, received, launched = forward[ordinal - 1]
        assert ticket == (z, ack, ordinal) and (launched, received) == (start, finish)
        assert sampled[which][0] == start
        assert sum(sc == start for _, _, sc in forward) == 1
    q = F(14, 11)
    times = [
        q * b + 4 - a - phase for a, b, phase in ((3, 1, 1), (12, 7, 0), (17, 12, 1))
    ]
    assert min(times) > 0 and max(times) - min(times) == F(4, 11)


def distributions(signatures, side):
    freq = load(HERE.parents[1] / "books.json.gz")["paths"]
    order = tuple(signatures.values())
    laws = {}
    for arm in ("direct", "crossed", "product"):
        entries = [
            signatures[name]
            for slot in freq.values()
            for name in slot[arm]
            if name.endswith(" EE")
        ]
        counts = Counter(entries)
        n = len(entries)
        # This is the measured distribution of boundary codes.
        p = tuple(F(counts[code], n) for code in order)
        laws[arm] = p
        collision = sum(x * x for x in p)
        assert collision == (F(1, 4) if arm == "product" else F(25, 64))
        mean = sum(x * y for x, y in zip(p, side, strict=True))
        assert mean == {"direct": F(155, 4), "crossed": F(149, 4), "product": 38}[arm]
        print(arm, "mean outer 1→3 return", mean, "coincidence probability", collision)
    direct, crossed, ref = (laws[k] for k in ("direct", "crossed", "product"))
    assert all(d + c == 2 * r for d, c, r in zip(direct, crossed, ref, strict=True))
    for p in (direct, crossed):
        pooled = [(x + 2 * y) / 3 for x, y in zip(p, ref, strict=True)]
        overlap = sum(x * x for x in pooled)
        assert overlap == F(17, 64)
        dc = 2 * sum(x * (y - x) for x, y in zip(p, ref, strict=True))
        assert dc == F(-9, 32)
        ds = -sum(float(y - x) * log(x) for x, y in zip(p, ref, strict=True))
        eta = ds / float(-dc)
        assert isclose(eta, 4 * log(7) / 3)
        gain = R["H"]["entropy"](pooled) - R["H"]["entropy"](p)
        print(
            "Pooled code collision",
            overlap,
            "linearized cap residual",
            round(gain - eta / 8, 9),
        )
        assert abs(gain - eta / 8) > 0.039


def main():
    codes = [(3, 2, 1), (5, 2, 1), (3, 1, 1), (4, 1, 1)]
    seeds = {k + " EE": code for k, code in zip(KEYS, codes, strict=True)}
    purchased = {}
    routes96 = None
    for fname, dose in (("books", 96), ("held", 48)):
        panel = load(HERE / (fname + ".json.gz"))
        assert panel["dose"] == dose
        routes, data = read(panel)
        if routes96 is None:
            routes96 = routes
        assert routes == routes96
        assert [len(routes[i, j]) - 1 for i, j in combinations(range(4), 2)] == [
            1,
            1,
            1,
            4,
            8,
            4,
        ]
        for name, m in data.items():
            pred = seeds.get(name, codes[0])
            received = check_signals(m, pred)
            assert purchased.setdefault(name, received) == received
            ledger = edges(panel["samples"][name]["zero"], panel["roster"])
            untouched = {key: echoes(ledger, route) for key, route in routes.items()}
            # One single continuation with no further grant. All six sides again
            # give both directions, and the same two clock constraints apply.
            stopped = check_signals(untouched, pred)
            phase_span(ledger, panel["vertices"], untouched[0, 2])
            assert (
                stopped[4][0] == received[4][0]
            )  # the externally paid 1→3 timing transfers
        print(
            dose,
            "grants: all six bidirectional baselines returned; all four early",
            "optical words decoded. The untouched and both-late controls passed.",
        )
    side = [purchased[name][4][0] for name in seeds]
    assert side == [38, 36, 38, 40]
    distributions(seeds, side)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
