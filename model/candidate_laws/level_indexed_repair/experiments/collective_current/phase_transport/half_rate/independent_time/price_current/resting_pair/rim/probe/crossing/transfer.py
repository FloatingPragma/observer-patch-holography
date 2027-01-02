"""Compare two controlled payments under three exterior funding conditions."""

from collections import Counter, defaultdict
from itertools import groupby
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
CTL = run_path(str(HERE / "control.py"))
VFY, LAB, Q, F, R, U, C, X, H, V, Y, D, P, S, T, Z, CHART = (
    CTL[name] for name in "VFY LAB Q F R U C X H V Y D P S T Z CHART".split()
)
FILES = {"six": "transfer.json.gz", "nine": "nine.json.gz", "extra": "extra.json.gz"}
MARKS = (5, 7, 9)
SETTINGS = CTL["SETTINGS"][2:]


def preparation(panel):
    budget = 9 if panel == "nine" else 6
    keys, start, rows = VFY["load"](
        HERE.parent / Q["TESTS"][budget][0], Q["TESTS"][budget][1]
    )
    for (site, arm, stops), (w, j, books) in zip(
        rows, Q["histories"](budget), strict=True
    ):
        assert (w, j) == (site, arm)
        if arm == 3 and (panel != "extra" or site == 62094):
            yield keys, start, site, books, stops


def eligible(before, pre, state):
    return pre[U] == before[U] + bytes([CHART[U][0].index(S)]) and all(
        state[w] == (0, CHART[w][0].index(Z)) for w in (D, T)
    )


def acquire(panel, record):
    budget = 9 if panel == "nine" else 6
    out = HERE / FILES[panel]
    src = run_path(str(R["LAB"] / "passive_run.py"))
    paid = run_path(str(HERE.parents[2] / "acquire.py"))
    base, nodes, ring, shifts, _ = src["prepare"](202, False)
    slot = 3 + CHART[U][1].index(P)
    amounts, doors = src["openings"]()[54]
    hot = src["FULL"]["launch"](
        base,
        nodes,
        ring,
        amounts,
        [(j + k) % 3 for j, k in zip(doors, shifts, strict=True)],
    )
    output = []
    for keys, start, site, books, stops in preparation(panel):
        assert keys == sorted(nodes)
        stock = hot.a.stock.copy()
        stock[nodes[LAB["A"]["B"]]] += 1
        stock[nodes[site]] += budget
        bank = type(hot)(replace(hot.a, sources=[], mask=hot.a.mask * 0, stock=stock))
        for k in MARKS:
            while bank.words(nodes[U]).tobytes().count(slot) < k:
                assert not bank.settled
                bank.advance(limit=1)
            old = stops[k - 5][0]
            assert old == [len(bank.words(nodes[w])) for w in keys]
            before = {w: books[w][:m] for w, m in zip(keys, old, strict=True)}
            bank.advance(limit=1)
            cut = [len(bank.words(nodes[w])) for w in keys]
            pre, state = Q["recover"](CHART, keys, start, site, budget, 3, books, cut)
            tests = []
            if eligible(before, pre, state):
                for setting in SETTINGS:
                    grants = [nodes[v] for v in setting] + [nodes[Y]] * (
                        panel == "extra"
                    )
                    fork = paid["reserve"](bank, grants)
                    paid["advance_reserved"](fork, grants, limit=0)
                    tickets = [
                        list(map(int, src["LAB"]["PAY"](fork, nodes[v])))
                        for v in setting
                        if v != Z
                    ]
                    # Keep complete continuations in the original panel. Eight half-services
                    # suffice for the subsequent three-intake checks in the two new panels.
                    fork.advance(limit=-1 if panel == "six" else 8)
                    tests.append(
                        [
                            tickets,
                            [
                                fork.words(nodes[w])[m:].tobytes().hex()
                                for w, m in zip(keys, cut, strict=True)
                            ],
                        ]
                    )
                    if panel != "six":
                        fork.advance()
                    assert fork.settled and not fork.remaining
            output.append([site, k, cut, tests])
        bank.advance()
        assert bank.settled and all(
            bank.words(nodes[w]).tobytes() == books[w] for w in keys
        )
    raw = json.dumps(output, separators=(",", ":")).encode()
    if record:
        with out.open("xb") as f:
            f.write(compress(raw, compresslevel=2, mtime=0))
    assert decompress(out.read_bytes()) == raw
    print(sha256(raw).hexdigest(), sum(bool(r[-1]) for r in output))


DIGEST = {
    "six": "d2dad30b8609dcefac3901634f0262ab98b857b1e63e752734c6f38b131aeb24",
    "nine": "fe52ad0cbc061f927057cda78361af51f5171a709ad8d98fc12af3c810799f89",
    "extra": "6045df5e3e671b70914555a96f05ce7e952bacf7a677316e636f0f109c3f7483",
}


def conditional(clock, books, i):
    timing, cal, chart, _ = clock
    a = timing["A"]
    short = {}
    for w in (U, P, S):
        m = 0
        page = bytearray()
        for incoming, group in groupby(books[w], lambda t: t >= 3):
            m += incoming
            if m > i + 3:
                break
            page.extend(group)
        short[w] = bytes(page)
    sent, got, n, _ = a["ledger"](chart, short, {U, P, S})
    edges = a["matched"](sent, got)
    timing["CL"]["witness"](edges)
    routes = {}
    for (w, v, _), (j, m) in edges.items():
        assert (w, j, v) not in routes
        routes[w, j, v] = (m, (("h", w, n[w, j]), ("f", w, v)))
    for start, v in ((i, S), (i + 1, P)):
        j, terms = routes[U, start, v]
        k, more = routes[v, j, U]
        assert k == start + 1 and timing["CL"]["compare"](cal, terms + more, cal[2]), (
            i,
            v,
            j,
            k,
            terms,
            more,
        )


def channels(pre, status, keys, setting, sample, boost):
    tickets, continuation = sample
    full = F["decode"](
        keys, [pre[w].hex() + p for w, p in zip(keys, continuation, strict=True)]
    )
    # The two settings leave the same local balances at every site.
    state = status.copy()
    pages = pre.copy()
    for w in list(setting) + [Y] * boost:
        n, d = state[w]
        state[w] = n + 1, d
    for w, ticket in zip((w for w in setting if w != Z), tickets, strict=True):
        door = state[w][1]
        assert VFY["offer"](state, w) == Z
        slot = 3 + CHART[Z][1].index(w)
        assert ticket == [
            w,
            Z,
            door,
            slot,
            1 + sum(t < 3 for t in pages[w]),
            1 + sum(t >= 3 for t in pages[Z]),
        ]
        pages[w] += bytes([door])
        pages[Z] += bytes([slot])
    assert all(
        state[w]
        == (n + 2 * (w == Z) + boost * (w == Y), (d + (w in setting and w != Z)) % 3)
        for w, (n, d) in status.items()
    )
    assert all(full[w].startswith(pages[w]) for w in keys)
    return full, state, pages


def local_prediction(state, pages, full):
    """Read a five-link neighbourhood forward, narrowing to U with each service."""
    fronts = [{U}]
    for _ in range(5):
        fronts.append({u for w in fronts[-1] for u in CHART[w][1]})
    assert (fronts[4] | fronts[5]) <= set(pages)
    ledger = pages.copy()
    local = state.copy()
    for r in range(5, 0, -1):
        outgoing = {}
        for w in fronts[r]:
            n, d = local[w]
            parts = bytes((d + j) % 3 for j in range(min(n, 3)))
            outgoing[w] = {CHART[w][0][p] for p in parts}
            ledger[w] += parts
            local[w] = n - len(parts), (d + len(parts)) % 3
        for v in fronts[r - 1]:
            n, d = local[v]
            arrivals = bytes(
                3 + j for j, w in enumerate(CHART[v][1]) if v in outgoing[w]
            )
            ledger[v] += arrivals
            local[v] = n + len(arrivals), d
    n, d = local[U]
    ledger[U] += bytes((d + j) % 3 for j in range(min(n, 3)))
    assert all(full[w].startswith(page) for w, page in ledger.items())
    return ledger[U][len(pages[U]) :]


def third_clock(tools, full, i, include_d):
    """Check the next gap on matched ordinary contacts away from the funded sites."""
    timing, cal, chart, panel = tools
    station = panel - {T, Z, Y}
    if not include_d:
        station = station - {D}
    a = timing["A"]
    short = {}
    for w in station:
        page = bytearray()
        m = 0
        for incoming, group in groupby(full[w], lambda v: v >= 3):
            m += incoming
            if m > i + 4:
                break
            page.extend(group)
        short[w] = bytes(page)
    sent, got, n, _ = a["ledger"](chart, short, station)
    edges = a["matched"](sent, got)
    timing["CL"]["witness"](edges)

    class Path(timing["Timing"]):
        def __init__(self):
            self.cal = cal
            self.graph = defaultdict(list)
            self.pred = defaultdict(list)
            for (x, y, _), (j, k) in edges.items():
                u, v = (x, j), (y, k)
                self.pred[v].append(u)
                terms = (("h", x, n[u]), ("f", x, y))
                if all(t in cal[0] for t in terms):
                    self.graph[u].append((v, terms, ()))
                    self.graph[v].append((u, (), terms))

    return Path().span(U, i + 2, i + 3, station)


def analysis(panel, tools):
    budget = 9 if panel == "nine" else 6
    boost = int(panel == "extra")
    data = VFY["load"](HERE / FILES[panel], DIGEST[panel])
    assert len(data) == (3 if boost else 90)
    rows = iter(data)
    stats = Counter()
    periods = Counter()
    examples = Counter()
    patterns = Counter()
    books_seen = set()
    local_seen = set()
    failures = []

    for keys, start, site, books, stops in preparation(panel):
        for k in MARKS:
            w, num, cut, tests = next(rows)
            assert (site, k) == (w, num)
            before, prev, _ = VFY["cut"](
                keys, start, site, budget, 3, books, stops[k - 5][0]
            )
            past = list(Q["intakes"](CHART, before[U]))
            assert sum(P in g for g in past) == k and P in past[-1]
            pre, status = Q["recover"](CHART, keys, start, site, budget, 3, books, cut)
            assert VFY["next_service"](prev, before, books) == {
                w: pre[w] for w in VFY["RING"]
            }
            assert bool(tests) == eligible(before, pre, status)
            if not tests:
                continue
            stats[k] += 1
            books_seen.add(tuple(pre[w] for w in (U, P, C, S, D, Y, T, Z)))
            local_seen.add(tuple(status[w] for w in (U, P, C, S, D, Y, T, Z)))
            y = (CHART[Y][0].index(D) - status[Y][1]) % 3 < status[Y][0] + boost
            if y:
                examples[site, k] += 1
            for setting, sample in zip(SETTINGS, tests, strict=True):
                c, s = D in setting, T in setting

                # Fix the two predicted readings before looking at the continuation.
                def target(bit):
                    return (
                        (C, S),
                        tuple(v for v, b in ((C, bit), (S, s), (P, True)) if b),
                        bit == s,
                    )

                old, new = target(c), target(c or y)
                full, state, pages = channels(pre, status, keys, setting, sample, boost)
                prefix = local_prediction(state, pages, full)
                future = [
                    tuple(v)
                    for _, v in groupby(full[U][len(pages[U]) :], lambda t: t >= 3)
                ][:6]
                assert len(future) == 6
                word = bytes(t for g in future for t in g)
                assert word.startswith(prefix)
                stats["late"] += prefix != word
                received = list(Q["intakes"](CHART, word))
                door = CHART[U][0].index(P)
                last = door in future[5]
                actual = received[0], received[1], last
                # P checks the same directed ordinal at its own receipt slot.
                count = pre[U].count(door) + word.count(door)
                slot = 3 + CHART[P][1].index(U)
                assert full[P].count(slot) >= count and full[U].count(door) == full[
                    P
                ].count(slot)
                if last:
                    assert full[P].count(slot) > pre[P].count(slot)
                first_y = next(groupby(full[Y][len(pages[Y]) :], lambda t: t >= 3))
                assert not first_y[0] and y == (
                    CHART[Y][0].index(D) in tuple(first_y[1])
                )
                conditional(tools, full, len(past))
                periods[
                    (c or y, s, third_clock(tools, full, len(past), not (c or y) and s))
                ] += 1
                stats["count"] += 1
                stats["oldgroups"] += actual[:2] == old[:2]
                stats["oldpay"] += actual[2] == old[2]
                stats["groups"] += actual[:2] == new[:2]
                stats["pay"] += actual[2] == new[2]
                patterns[c or y, s, tuple(received), future[5], prefix != word] += 1
                if actual != new:
                    failures.append((site, k, setting, actual))
    expected = {
        "six": (308, 304, 79, 8, 4, {(64842, 7), (64890, 9)}),
        "nine": (308, 302, 80, 8, 4, {(64842, 7), (64844, 9), (64890, 9)}),
        "extra": (12, 6, 6, 3, 1, {(62094, k) for k in MARKS}),
    }
    total, original, late, distinct, inputs, at = expected[panel]
    assert set(examples) == at and all(q == 1 for q in examples.values())
    assert (len(books_seen), len(local_seen)) == (distinct, inputs)
    assert (stats[5], stats[7], stats[9]) == ((1, 1, 1) if boost else (30, 26, 21))
    assert stats["count"] == stats["groups"] == stats["pay"] == total and not failures
    assert stats["oldgroups"] == stats["oldpay"] == original
    assert stats["late"] == late
    print("elapsed", periods, flush=True)
    assert all(dt == 1 + int(b and s) for b, s, dt in periods)
    assert sum(periods.values()) == total
    for (b, s, arrivals, out, skipped), n in patterns.items():
        expected_third, recipients = {
            (False, False): ((C, S), (P, C)),
            (True, False): ((S,), (C,)),
            (False, True): ((C,), (C,)),
            (True, True): ((C, S, P), (S, P, C)),
        }[b, s]
        assert arrivals[2] == expected_third and skipped == (b and s)
        assert tuple(CHART[U][0][door] for door in out) == recipients
        assert periods[b, s, 1 + int(skipped)] == n
    print(
        panel,
        stats,
        "histories",
        len(books_seen),
        len(local_seen),
        "Y",
        examples,
        "failures",
        len(failures),
        failures[:3],
        flush=True,
    )
    print(periods, flush=True)


def verify():
    tools = CTL["timing_tools"]()
    for name in ("extra", "six", "nine"):
        analysis(name, tools)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if len(sys.argv) == 1:
        verify()
    elif (
        sys.argv[1] in ("--replay", "--record")
        and sys.argv[2:]
        and set(sys.argv[2:]) <= set(FILES)
    ):
        for name in sys.argv[2:]:
            acquire(name, sys.argv[1] == "--record")
    else:
        raise SystemExit(
            "Use no flags for verification, --replay six nine extra to regenerate."
        )
