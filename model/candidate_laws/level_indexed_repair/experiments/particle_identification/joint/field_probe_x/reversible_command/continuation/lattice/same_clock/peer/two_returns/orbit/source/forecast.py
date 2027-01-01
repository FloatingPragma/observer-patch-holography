"""Compare local periods, reports and purchase prices with no common time axis."""

from itertools import groupby


def stream(word, incoming, payer):
    """One indicator per turn on a saturated sender's own book."""
    return tuple(
        3 + incoming.index(payer) in group
        for group in word.split(bytes(range(3)))[1:105]
    )


def slow_signs(series):
    first = series.index(True)
    return tuple(int(series[j] == series[j + 3]) for j in range(first, first + 8))


def shifted(before, advance):
    return before[advance:] + before[:advance]


def cycle(word, period):
    # A repeated reference read before any injection, aligned to local group 1.
    ref = word[16 - period : 16]
    assert word[16:22] == (ref * 2)[:6]
    return ref


def bills(run, index):
    costs = [run["bills"][str(t)]["requests"][index].count("1") for t in range(44, 49)]
    return tuple(b - a for a, b in zip(costs, costs[1:]))


def predicted_costs(fast, other, issued):
    # Exactly groups 45–48. The first tuple is a four-group reference.
    return tuple(issued - fast[j % 4] - other[j] for j in range(44, 48))


def decode(slow, fast, prices):
    """Only P's references and P's price differences. No grant or answer key."""
    choices = []
    for step in range(8):
        ref = shifted(slow, step)
        if predicted_costs(fast, ref * 6, 2) == prices:
            choices.append(step)
    assert 1 <= len(choices) <= 2
    return choices


def resolve(slow, choices, receipt):
    """One additional bit on P's book only where two shifts share a price."""
    if len(choices) == 1:
        return choices[0]
    j = next(i for i in range(40, 44) if len({slow[(i + k) % 8] for k in choices}) > 1)
    bit = receipt(j)
    (chosen,) = [k for k in choices if slow[(j + k) % 8] == bit]
    return chosen


def report_dates(ref, advance):
    return tuple(t for t in range(41, 57) if ref[(t - 2 + advance) % len(ref)])


def coincidence(slow, fast):
    """P shifts an eight-turn strip of its own fast record cyclically."""
    assert sum(slow) == 3 and sum(fast) == 6 and fast[:4] == fast[4:]
    counts = tuple(
        sum(bit and fast[(j + t) % 8] for j, bit in enumerate(slow)) for t in range(4)
    )
    assert sorted(counts) == [2, 2, 2, 3]
    return counts.index(3)


def phase(slow, fast):
    """Use two local overlaps and, where required, a single S receipt."""
    origin = coincidence(slow[12:20], fast[12:20])
    later = coincidence(slow[36:44], fast[36:44])
    residue = (later - origin) % 4
    assert residue in (1, 3)
    ref = slow[12:20]
    # The slow cycle repeats after eight, leaving a twofold ambiguity.
    options = (residue, residue + 4)
    j = next(
        i for i in range(8) if ref[(i + residue) % 8] != ref[(i + residue + 4) % 8]
    )
    (chosen,) = [k for k in options if ref[(j + k) % 8] == slow[36 + j]]
    return chosen


def learned(run, p, h, chart, start=41, end=56):
    """Only H's own book and the two exchanged marks enter the echo duration."""
    code = 3 + chart[h][1].index(p)
    outgoing, home = run["marks"]
    counts = [0]
    latest = 0
    dates = []
    for op, m in zip(
        (v for v in bytes.fromhex(run["words"][str(h)]) if v >= 3), home, strict=True
    ):
        q = counts[-1] + (op == code)
        counts.append(q)
        if m > latest and start <= q <= end:
            assert op == code and outgoing[m - 1] < len(counts) - 1
            assert q - counts[outgoing[m - 1]] == 3
            dates.append(q)
        latest = m
    return tuple(dates)


def background(word, chart, d, f):
    door = 3 + chart[d][1].index(f)
    return tuple(sum(k != door for k in g) for g in word.split(bytes(range(3)))[1:49])


def audit(sites, chart, run, blocks, early, exterior, stats):
    p, h, d, s, x, f, y = sites

    def book(i):
        return bytes.fromhex(run["words"][str(i)])

    inc = chart[p][1]
    slow = stream(book(p), inc, s)
    fast = stream(book(p), inc, f)
    fp = cycle(fast, 4)
    sp = cycle(slow, 8)
    assert sum(fp) == sum(sp) == 3
    assert len(set(shifted(fp, t) for t in range(4))) == 4
    assert len(set(shifted(sp, t) for t in range(8))) == 8
    assert background(book(d), chart, d, f) == exterior
    fast_turn = (early[0] + 3 * early[1]) // 2 % 4
    fd = cycle(tuple(chart[f][0].index(d) in block for block in blocks), 4)
    fd = shifted(fd, fast_turn)
    assert bills(run, -1) == predicted_costs(fd, exterior, 3)
    if len(early) == 2:
        stats["omitted"] += sum(
            a == b
            for a, b in zip(
                bills(run, -1), predicted_costs(fd, (0,) * 48, 3), strict=True
            )
        )
        ref = cycle(tuple(len(block) == 3 for block in blocks), 4)
        advance = fast_turn
        if advance % 2:
            assert set(report_dates(ref, advance)).isdisjoint(
                report_dates(ref, -advance)
            )
        stats["Y"] += 4
    else:
        advance = (early[2] + 3 * early[3]) % 8
        paid = bills(run, 0)
        assert paid == predicted_costs(fp, shifted(sp, advance) * 6, 2)
        choices = decode(sp, fp, paid)
        chosen = resolve(sp, choices, lambda j: slow[j])
        assert phase(slow, fast) == chosen
        (reference,) = learned(run, p, h, chart, 9, 16)
        predicted = tuple(t for t in range(41, 57) if (t + chosen - reference) % 8 == 0)
        assert learned(run, p, h, chart) == predicted and len(predicted) == 2
        assert [i for i in choices if i % 2] == [chosen]
        assert chosen == advance
        stats["alias"] += int(len(choices) > 1)
        assert paid != predicted_costs(fp, shifted(sp, -advance % 8) * 6, 2)
        # Select X returns in S's own P receipt groups.
        groups = [tuple(g) for inc, g in groupby(book(s), lambda op: op >= 3) if inc][
            :22
        ]
        assert all(3 + chart[s][1].index(p) in g for g in groups)
        ref = cycle(tuple(3 + chart[s][1].index(x) in g for g in groups), 8)
        assert set(report_dates(ref, chosen)).isdisjoint(report_dates(ref, -chosen))
        stats["X"] += 2
    assert sum(ref) == 1 and learned(run, p, h, chart) == report_dates(ref, advance)
    start = slow[:16].index(True)
    later = slow[32 + start : 32 + start + 11]
    signs = tuple(int(a == b) for a, b in zip(later, later[3:]))
    assert signs == shifted(slow_signs(slow[:16]), advance if len(early) == 4 else 0)
    return signs
