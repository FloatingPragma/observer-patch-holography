"""Solve the inverse problem for a binary reader of one native pair page."""

from collections import Counter
from functools import cache
from itertools import combinations, groupby, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
GUARD = run_path(str(HERE / "guard_read.py"))
RADAR = GUARD["RADAR"]
TARGETS = {224, 268, 274, 286, 392, 394, 400, 404, 526, 534, 538}


def arrangements(level):
    # Explicit addresses independent of the generator's face arithmetic.
    return {
        2: ((44, 50, 62, 110, 118, 122, 136, 138, 144, 146, 148), (166, 188, 224), (256, 260, 274)),
        3: ((140, 146, 158, 398, 406, 410, 520, 522, 528, 530, 532), (48, 102, 124), (352, 356, 370)),
        4: ((524, 530, 542, 1550, 1558, 1562, 2056, 2058, 2064, 2066, 2068),
            (48, 102, 124), (1120, 1124, 1138)),
    }[level]


def supports(level, chart, past, messages=None):
    books, order, sent = GUARD["past_books"](level, chart, past)
    whole, partial = set(), set()

    @cache
    def before(u, end):
        mask = 1 << (u//2) if u % 2 == 0 else 0
        counts = Counter()
        for inc, rows in groupby(books[u][:end], lambda x: x % 8 >= 3):
            if not inc:
                continue
            union = {mask}
            for op in rows:
                v = order[u][op % 8 - 3]
                i, _ = sent[v, u][counts[v]]
                bits = before(v, i)
                if messages is not None and u == 0 and counts[v] == 3:
                    messages[v] = bits
                counts[v] += 1
                union |= {m | bits for m in union}
                mask |= bits
            partial.update(union)
            whole.add(mask)
        return mask

    w = 4*4**level+3
    return before(w, len(books[w])), whole, partial


def bits(mask):
    while mask:
        k = mask & -mask
        yield k
        mask ^= k


def home(bit):
    return 2*(bit.bit_length()-1)


def solutions(common, prompt, absent):
    """Return all unordered pairs and one extra site that work in this polarity."""
    for x, y in combinations(bits(common), 2):
        pair = x | y
        # The third bit must block every possible writing on absent trials.
        possible = common & ~pair
        for support in absent:
            if support & pair == pair:
                possible &= support
                if not possible:
                    break
        # In each positive trial at least one full intake must still force a page.
        for full in prompt:
            if not possible:
                break
            blocked = possible
            for support in full:
                if support & pair == pair:
                    blocked &= support
            possible &= ~blocked
        for guard in bits(possible):
            yield home(x), home(y), home(guard)


def minimum(level, panel, chart):
    trials = []
    t = 2*4**level
    for a, b in product((0, 1), repeat=2):
        incoming = {}
        trials.append(supports(level, chart, panel[f"{a}/{b}/0/1"]["past"], incoming))
        for x, y, q in product(*arrangements(level)):
            tags = (1 << (x//2), 1 << (y//2), 1 << (q//2))
            masks = {h: sum(1 << i for i, bit in enumerate(tags) if m & bit)
                     for h, m in incoming.items()}
            assert masks == {7: 2 if a else 6, t+1: 0, 2*t+1: 1 if b else 5}
    common = trials[0][0]
    # The same eligible sites reach W in all four cases. With just two
    # bits, W gets a page precisely when both sites reach it.
    assert all(reached == common for reached, _, _ in trials)
    assert common.bit_count() == {2: 152, 3: 135, 4: 136}[level]
    fast = [whole for _, whole, _ in trials[:3]]
    late = trials[3]
    triples = set(solutions(common, fast, late[2]))
    reverse = solutions(common, [late[1]], set.union(*(part for _, _, part in trials[:3])))
    xs, ys, guards = arrangements(level)
    wanted_late = {(min(x, y), max(x, y), g) for x, y, g in product(xs, ys, guards)}
    assert len(wanted_late) == 99 and set(reverse) == wanted_late
    wanted = {(min(x, 370), max(x, 370), 368) for x in TARGETS} if level == 3 else set()
    assert triples == wanted
    # Independently check the positive four-source construction by the same
    # prefix test. On Level 3 this is an upper bound only.
    sites = (274, 104, 258, 14) if level == 2 else (2*t+114, 3*t+8, 2*t+98, 14)
    x, y, q, r = (1 << (u//2) for u in sites)
    assert (x | y | q | r) & common == x | y | q | r
    assert all(any(m & (x | y | q | r) == x | y for m in full) for full in fast)
    assert all(m & (x | y | q | r) != x | y for m in late[2])
    print("Level", level, "sites", common.bit_count(), "prompt", len(triples), "late", len(wanted_late))


def releases(data, late):
    totals = Counter()
    trials = (2, 3, 4) if late else (0, 1)
    assert set(data) == set(map(str, trials))
    traffic = {}
    for trial in trials:
        d = data[str(trial)]
        level = trial if late else 3
        t = 2*4**level
        chart = {int(k): v for k, v in d["chart"].items()}
        assert len(chart) == 25 and len(d["rows"]) == 44
        for u, (doors, priority) in chart.items():
            assert tuple(doors) == RADAR["EXTENT"]["contacts"](level, u)
            assert sorted(doors) == sorted(priority)
        sites = arrangements(level)[0] if late else TARGETS
        for site, left, right in product(sites, (0, 1), (0, 1)):
            row = d["rows"][f"{site}/{left}/{right}"]
            predicted = 3 + int(bool(row["page"]) == late)
            cost, books = GUARD["LAB"]["measured"](t, chart, row, left, right)
            if late:
                assert dict(books[0][1][3]) == {7: 2 if left else 6, t+1: 0, 2*t+1: 1 if right else 5}
            assert predicted == cost == 3 + left*right
            digest = row["traffic" if late else "normal"]
            assert traffic.setdefault((level, left, right), digest) == digest
            totals[cost] += 1
    assert totals == ({3: 99, 4: 33} if late else {3: 66, 4: 22})
    print("Late" if late else "Prompt", "page on fresh orders", dict(totals))


def main():
    ordered = RADAR["load"]("guard_order.json.gz",
                            "13d0fb437715903b600f324dbde01fc7917613895a948ec915982b09eb707ad5")
    earlier = RADAR["load"]("shift_seal.json.gz",
                            "a4c855a784638c7f5dc837d88cced2dbdc6a69c8f2a95d4b96ebc0b47dcdc826")
    for level in (2, 3, 4):
        chart = {int(k): v for k, v in earlier[f"1477/{level}/0"]["chart"].items()}
        minimum(level, ordered[str(level)], chart)
    releases(RADAR["load"]("page_count.json.gz",
                           "670d39d7640ecb6854ecb6ce342d335ce2b60a6123dbb6061f14a4796e875d1f"), False)
    releases(RADAR["load"]("late_page.json.gz",
                           "fda6b0fe3911e56a4315b312f9891391f46b328fe5536cc0dd6f7b4ffaec324f"), True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
