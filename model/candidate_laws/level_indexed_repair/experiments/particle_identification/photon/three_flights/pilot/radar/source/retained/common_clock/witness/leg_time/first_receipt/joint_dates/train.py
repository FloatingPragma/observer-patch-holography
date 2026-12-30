"""Construct exact dates for the train's pilot, labelled transmissions and waits."""

from collections import defaultdict, deque
from dataclasses import dataclass
from math import isqrt
from pathlib import Path
from runpy import run_path

F, R, P, B, U, V = 62737, 62742, 63112, 62832, 62739, 62748
WAITS = [
    ((R, 46), (R, 47)),
    ((U, 45), (U, 47)),
    ((V, 48), (V, 50)),
    ((F, 53), (F, 54)),
    ((B, 54), (B, 55)),
]
CHAIN = [
    ((F, 47), (R, 46)),
    ((R, 47), (U, 45)),
    ((U, 48), (V, 48)),
    ((R, 52), (F, 53)),
    ((F, 54), (B, 54)),
]
SCALE = 10000


def panel(first, arms, win):
    lab = run_path(str(first / "read.py"))
    model, analyzer, load = lab["m"], lab["far"], lab["load"]
    run = f"{win}/2/three/"
    surveys = load(model["TRAIN"] / "on_ticket/survey.json.gz")
    archived = surveys[run + "prompt"]
    words = archived["cuts"]["zero"]
    events = analyzer["decode"](archived, words)
    directions = analyzer["directions"](events)
    assert analyzer["strip"](words) == surveys[run + "plain"]["cuts"]["zero"]
    outside = load(arms / "flights.json.gz")[f"52/{win}"]
    assert len(events) == 17 and len(outside["books"]) == 51
    assert len(set(events) & set(map(int, outside["books"]))) == 11
    combined = directions.copy()
    for address, (payers, slots, book) in outside["books"].items():
        u = int(address)
        if u in events:
            assert archived["chart"][address] == [payers, slots]
            assert bytes.fromhex(book) == bytes(
                x % 8 for x in bytes.fromhex(words[address])
            )
        signed = [payers[b] if b < 3 else -slots[b - 3] for b in bytes.fromhex(book)]
        assert combined.setdefault(u, signed) == signed
    rec = load(first.parent / "contacts.json.gz")[run + "period"]
    chart = {int(k): v for k, v in rec["chart"].items()}
    ds = analyzer["WORK"]["table"](rec, list(events), chart, -1, 96)
    assert len(combined) == 57
    return directions, combined, events, archived["authored"], ds


def transfers(words, events, writes, ds):
    index = {}
    send = defaultdict(list)
    take = defaultdict(list)
    for u, word in words.items():
        for j, v in enumerate(word, 1):
            index[u, j] = len(index)
            if v > 0:
                send[u, v].append(j)
            else:
                take[-v, u].append(j)
    successors = [[] for _ in index]
    indegree = [0] * len(index)

    def edge(a, b):
        successors[index[a]].append(index[b])
        indegree[index[b]] += 1

    for u, word in words.items():
        for j in range(2, len(word) + 1):
            edge((u, j - 1), (u, j))
    new = {}
    for u, ev in events.items():
        holding = 0
        authored = {after: b for author, b, after in writes if author == u}
        for j, (v, tag) in enumerate(ev, 1):
            if v < 0 and tag & ~holding:
                new[u, j] = tag & ~holding
            holding |= tag | authored.get(j, 0)
    priced = {}
    for u, v in set(send) | set(take):
        if u not in words or v not in words:
            continue
        for a, b in zip(send[u, v], take[u, v], strict=True):
            edge((u, a), (v, b))
            if u in events and v in events:
                assert events[u][a - 1][1] == events[v][b - 1][1]
                if (v, b) in new:
                    priced[(u, a), (v, b)] = ds[u, v]
    assert set(CHAIN) <= priced.keys()
    for ((u, r), (v, p)), (_, arrival) in zip(WAITS, CHAIN, strict=True):
        assert (u, r) == arrival and u == v
        assert p == next(
            j for j in range(r + 1, len(words[u]) + 1) if words[u][j - 1] > 0
        )
        assert events[u][p - 1][1] & new[u, r]
    return index, indegree, successors, priced


def ordering(words, events, writes, ds, g_denom, pair_offset=None):
    index, indegree, successors, priced = transfers(words, events, writes, ds)
    ticks = {
        (F, j): n * SCALE
        for n, j in enumerate((j for j, v in enumerate(words[F], 1) if v == -P), 1)
    }
    if pair_offset is not None:
        ticks = {
            (u, j): n * SCALE + b
            for u, b in ((R, 0), (B, pair_offset))
            for n, j in enumerate((j for j, v in enumerate(words[u], 1) if v == -F), 1)
        }
    assert [j for j, v in enumerate(words[F], 1) if v == -P][:3] == [2, 8, 14]
    first, second = [(F, j) for j, v in enumerate(words[F], 1) if v == R][:2]
    assert (first, second) == ((F, 4), (F, 10))
    assert len(priced) == 37
    pins = set(ticks) | {first, second} | {e for leg in (*WAITS, *priced) for e in leg}
    ordered = sorted(pins)
    selected = {index[e]: k for k, e in enumerate(ordered)}
    past = [0] * len(index)
    queue = deque(k for k, d in enumerate(indegree) if not d)
    ids = {e: j for j, e in enumerate(sorted(pins - set(ticks)), 1)}
    constraints = {}

    def requirement(a, b, c):
        key = ids.get(a, 0), ids.get(b, 0)
        weight = c + ticks.get(a, 0) - ticks.get(b, 0)
        constraints[key] = max(weight, constraints.get(key, weight))

    traversal = []
    while queue:
        h = queue.popleft()
        traversal.append(h)
        ancestors = past[h]
        if h in selected:
            to = selected[h]
            while ancestors:
                source = ancestors & -ancestors
                requirement(ordered[source.bit_length() - 1], ordered[to], 1)
                ancestors ^= source
            ancestors = 1 << to
        for v in successors[h]:
            past[v] |= ancestors
            indegree[v] -= 1
            if not indegree[v]:
                queue.append(v)
    assert len(traversal) == len(index)
    for (a, b), q in priced.items():
        # Round g sqrt(q) upwards. The resulting integer certificate
        # satisfies the original real lower bound on every priced leg.
        sq = q * SCALE**2 / g_denom**2
        n = isqrt(sq.numerator // sq.denominator)
        n += int(n * n < sq)
        assert (n - 1) ** 2 < sq <= n * n
        requirement(a, b, n)
    return Calibration(
        index, successors, traversal, ids, ticks, constraints, priced, g_denom
    )


@dataclass
class Calibration:
    index: dict
    successors: list
    traversal: list
    pins: dict
    ticks: dict
    constraints: dict
    priced: dict
    denom: int


def complete(calibration, values):
    # Split each reserved anchor interval into at least N+1 equal parts.
    # Each local edge and each matched issue-to-receipt edge takes one part
    # or more. Pin times are in units of 1/SCALE of a pilot period.
    C = calibration
    N = len(C.index)
    scale = N + 1
    anchors = {**C.ticks, **{e: values[j] - values[0] for e, j in C.pins.items()}}
    targets = {C.index[e]: v * scale for e, v in anchors.items()}
    times = [min(targets.values()) - scale] * N
    for n in C.traversal:
        if n in targets:
            assert times[n] <= targets[n]
            times[n] = targets[n]
        for v in C.successors[n]:
            times[v] = max(times[v], times[n] + 1)
    assert all(times[j] == p for j, p in targets.items())
    assert all(
        times[j] < times[v] for j, links in enumerate(C.successors) for v in links
    )
    inverse_gain_squared = C.denom**2
    for (a, b), q in C.priced.items():
        dt = times[C.index[b]] - times[C.index[a]]
        assert (
            dt > 0
            and dt * dt * inverse_gain_squared * q.denominator
            >= q.numerator * (scale * SCALE) ** 2
        )
    return times, scale * SCALE


def fit(calibration, waits, early_separation):
    ids = calibration.pins
    graph = calibration.constraints.copy()
    exact = list(zip(WAITS, waits, strict=True))
    first_two = (((F, 4), (F, 10)), early_separation) if early_separation else None
    if first_two is not None:
        exact.append(first_two)
    for (a, b), w in exact:
        w += calibration.ticks.get(a, 0) - calibration.ticks.get(b, 0)
        ia, ib = ids.get(a, 0), ids.get(b, 0)
        for u, v, amount in ((ia, ib, w), (ib, ia, -w)):
            graph[u, v] = max(graph.get((u, v), amount), amount)
    vals = [0] * (len(ids) + 1)
    for _ in vals:
        moved = False
        for (u, v), w in graph.items():
            if vals[u] + w > vals[v]:
                vals[v] = vals[u] + w
                moved = True
        if not moved:
            assert all(vals[v] - vals[u] >= w for (u, v), w in graph.items())
            times, units = complete(calibration, vals)
            for (u, v), amount in exact:
                assert (
                    times[calibration.index[v]] - times[calibration.index[u]]
                ) * SCALE == amount * units
            return
    raise AssertionError("No feasible integer assignment for the chosen waits.")


def check(first, arms):
    for win in (0, 1):
        inner, combined, events, writes, ds = panel(first, arms, win)
        for words in (inner, combined):
            for den in (200, 400):
                order = ordering(words, events, writes, ds, den)
                for skip in range(5):
                    hold = [40] * 5
                    hold[1 if skip == 2 else 2] = 9720
                    hold[3 if skip == 4 else 4] = 9800
                    assert sum(hold) - hold[skip] == 19600
                    fit(order, hold, None)
                for h in (2500, 3750):
                    fit(order, [h] * 5, 4 * h)
                pair = ordering(words, events, writes, ds, den, pair_offset=SCALE // 2)
                for sep, hold in (
                    (10000, [2500] * 5),
                    (15000, [1000, 11000, 1000, 1000, 4750]),
                ):
                    assert 4 * sum(hold) == 5 * sep
                    fit(pair, hold, sep)
                # Hold the phase fixed across all the following equalities.
                later = ordering(words, events, writes, ds, den, pair_offset=9900)
                for skip in range(5):
                    if skip == 3:
                        hold = [30, 19490, 30, 30, 50]
                    else:
                        hold = [40] * 5
                        hold[1 if skip in (2, 4) else 2] = 9810
                        hold[3] = 9710
                    assert sum(hold) - hold[skip] == 19600
                    fit(later, hold, 20000)
                for sep, hold in (
                    (10000, [250, 11500, 250, 450, 50]),
                    (15000, [250, 17750, 250, 450, 50]),
                ):
                    assert 4 * sum(hold) == 5 * sep
                    fit(later, hold, sep)
                print(
                    f"Window {win}, {len(words)} books, {len(order.index)} entries,"
                    f" {len(order.priced)} priced deliveries, g=1/{den}:"
                    " five omissions and both complete means dated on F and on R/B."
                )


if __name__ == "__main__":
    import sys

    if not __debug__:
        raise SystemExit("Enable assertions.")
    if len(sys.argv) == 3:
        first, arms = map(Path, sys.argv[1:])
    elif len(sys.argv) == 1:
        experiments = next(
            p for p in Path(__file__).resolve().parents if p.name == "experiments"
        )
        first = (
            experiments
            / "particle_identification/photon/three_flights/pilot/radar/source/retained/common_clock/witness/leg_time/first_receipt"
        )
        arms = (
            experiments
            / "collective_current/phase_transport/radiated_phase/crest_clocks/third/on_ticket/outside/arms"
        )
    else:
        raise SystemExit("Usage: python3 -IBS train.py [FIRST_RECEIPT OUTSIDE_ARMS]")
    check(first, arms)
