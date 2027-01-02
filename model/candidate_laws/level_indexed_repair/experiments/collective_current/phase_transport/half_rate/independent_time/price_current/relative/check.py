"""Authenticate the records, reconstruct every payment, and check all predictions."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "acquire.py"))
B = run_path(str(HERE.parent / "portable/check.py"))
M, P, T = R["M"], R["P"], R["T"]
SALE = M["SALE"]
U, C, X, H, V, Y, D = (R[v] for v in "UCXHVYD")
RING = (U, C, X, H, V, Y, D)
DIGEST = "db5ec5b54267764c43914412740ec41a543573f7b50dd48849adc1af9f6ae20e"


def release(side, amounts, pages):
    """Spendable amounts and next doors from the opening and signed past."""
    starts = dict(zip((U, X, V, D), amounts, strict=True))
    state = []
    for w in side:
        issued = [q for q in pages[w] if q < 3]
        assert issued and all(q == (issued[0] + n) % 3 for n, q in enumerate(issued))
        spare = starts.get(w, 0) + len(pages[w]) - 2 * len(issued)
        assert 0 <= spare <= 3
        state.append((spare, (issued[-1] + 1) % 3))
    return tuple(state)


def check_probe(chart, members, pre, amounts, schedule, sample):
    jobs, added = sample
    pages = pre.copy()
    available = dict(zip((X, C, D), release((X, C, D), amounts, pre), strict=True))
    route = []
    for letter, ticket in zip(schedule, jobs, strict=True):
        a = R["WHO"][letter]
        spare, door = available[a]
        assert bool(ticket) == (spare > 0)
        if not ticket:
            route.append(None)
            continue
        b = chart[a][0][door]
        slot = chart[b][1].index(a) + 3
        assert ticket == [
            a,
            b,
            door,
            slot,
            SALE["issues"](pages[a]) + 1,
            len(pages[b]) - SALE["issues"](pages[b]) + 1,
        ]
        assert pages[a].count(door) == pages[b].count(slot)
        pages[a] += bytes([door])
        pages[b] += bytes([slot])
        available[a] = spare - 1, (door + 1) % 3
        if b in available:
            n, d = available[b]
            available[b] = n + 1, d
        route.append(b)
    assert [pages[w][len(pre[w]) :].hex() for w in members] == added
    return tuple(route)


def shortest(chart, states):
    """Reachable four-preparation tables with fixed requests on the seven sites."""

    def step(state, j):
        n, door = state[j]
        if not n:
            return state, 0
        other = chart[RING[j]][0][door]
        result = list(state)
        result[j] = n - 1, (door + 1) % 3
        if other in RING:
            z = RING.index(other)
            m, d = result[z]
            result[z] = m + 1, d
        return tuple(result), 1

    start = tuple(states[key] for key in ("-", "3", "4", "34"))
    level = {start: {""}}
    seen = {start}
    hits = set()
    sizes = []
    for k in range(7):
        sizes.append(len(level))
        more = {}
        for quartet, words in level.items():
            for j in range(7):
                after, bits = zip(*(step(state, j) for state in quartet))
                extensions = {w + "UCXHVYD"[j] for w in words}
                if bits in ((0, 1, 1, 0), (1, 0, 0, 1)):
                    assert k == 6 and bits == (0, 1, 1, 0)
                    hits.update(extensions)
                if k < 6 and after not in seen:
                    more.setdefault(after, set()).update(extensions)
        if k < 6:
            level = more
            seen.update(more)
    assert hits == {"DDCXDCD", "DDCDXCD"}
    assert sizes == [1, 4, 12, 26, 51, 88, 145]
    print("New request tables at depths 0 to 6", sizes)


def main():
    records = B["load"](R["FILE"], DIGEST)
    raw = P["load"]()
    starts = B["load"](R["LAB"] / "aliases.json.gz", B["OPENINGS"])
    pulses = T["archive"](2) | T["archive"](3)
    passive = {
        (rev, flip, i): cuts
        for rev, flip, i, cuts in B["load"](
            HERE.parent / "portable/turns.json.gz", B["DIGEST"]
        )
    }
    archive = {
        (rev, pr, pl): cuts
        for lv, rev, pr, pl, cuts, _ in SALE["read"](SALE["FILE"], SALE["DIGEST"])
        if lv == 202 and pr != 2
    }
    keys = [(i, "") for i in range(96)] + [(3, s) for s in T["CASES"] + T["OTHER"]]
    assert [row[:4] for row in records] == [
        [r, f, i, p] for r, f in product((False, True), repeat=2) for i, p in keys
    ]
    states = {}
    reports = Counter()
    prices = Counter()
    passive_misses = Counter()
    routes = {}
    for rev, flip in product((False, True), repeat=2):
        chart = P["layout"](202, flip)[0]
        old_misses = passive_misses.copy()
        free = list(P["trials"](raw[f"202/{int(rev)}/{int(flip)}"]))
        members = sorted(
            set(R["WHO"].values()) | {v for w in R["WHO"].values() for v in chart[w][0]}
        )
        for a, b, i, trigger, stops in records:
            if (a, b) != (rev, flip):
                continue
            reference = (
                {
                    int(k): bytes.fromhex(w)
                    for k, w in pulses[202, rev, flip, trigger][2].items()
                }
                if trigger
                else {k: w.translate(P["STRIP"]) for k, w in free[i].items()}
            )
            amounts = starts[i][0]
            bills = []
            results = []
            for k, (lengths, samples) in zip((5, 6), stops, strict=True):
                if trigger:
                    _, prev, *_ = archive[rev, flip, trigger][k - 5]
                    previous = dict(
                        zip(SALE["layout"](202, flip)[1], prev, strict=True)
                    )
                else:
                    saved = passive[rev, flip, i][k - 5]
                    previous = dict(zip(sorted(reference), saved[0], strict=True))
                pos = dict(zip(members, lengths, strict=True))
                assert all(pos[w] == previous[w] for w in members if w in previous)
                pre = {w: reference[w][:j] for w, j in pos.items()}
                assert all(len(pre[w]) == j for w, j in pos.items())
                assert pre[U].count(3 + chart[U][1].index(R["PAYER"])) == k
                s = release(
                    RING, amounts, {w: reference[w][: previous[w]] for w in RING}
                )
                x, c, d, v = (s[j][0] for j in (2, 1, 6, 4))
                assert c == 0 and d <= 2 and v <= 1
                bill = 10 - x - d - v
                if trigger:
                    if k == 5:
                        assert states.setdefault(trigger, s) == s
                else:
                    assert bill == sum(saved[2][0])
                bills.append(bill)
                tests = [
                    check_probe(chart, members, pre, amounts, plan, sample)
                    for plan, sample in zip(R["PLANS"], samples, strict=True)
                ]
                results.append(tuple(int(ts[-1] is not None) for ts in tests))
                if trigger:
                    assert routes.setdefault((trigger, k), tests[2]) == tests[2]
            if trigger in ("-", "3", "4", "34"):
                assert results[0][:2] == (int("3" in trigger), int("4" in trigger))
            for j, (early, late, final, control) in enumerate(results):
                if final:
                    assert stops[j][1][2][0][-1][1] == (C if bills[j] == 5 else Y)
                expected = 6 - bills[j], 6 - bills[1 - j]
                if trigger:
                    assert (early, late) == expected
                else:
                    passive_misses[j] += int((early, late) != expected)
                    if j == 0:
                        prices[rev, flip, tuple(bills)] += 1
                assert control == 0 and final == int(bills[0] != bills[1])
                reports[bool(trigger), final] += 1
        assert (passive_misses - old_misses) == {0: 63, 1: 63}
        assert [prices[rev, flip, q] for q in [(6, 6), (5, 6), (6, 5), (5, 5)]] == [
            37,
            3,
            2,
            54,
        ]
    assert reports == {(False, 0): 728, (False, 1): 40, (True, 0): 48, (True, 1): 48}
    assert passive_misses == {0: 252, 1: 252}
    for a, b, trigger in ((0, 0, "-"), (1, 0, "3"), (0, 1, "4"), (1, 1, "34")):
        s = states[trigger]
        assert (s[1], s[2], s[6]) == ((0, 0 if a else 2), (2 + a, 1), (1 + b, 0))
    print(reports, passive_misses)
    print({k: r for k, r in routes.items() if k[1] == 5})
    shortest(chart, states)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
