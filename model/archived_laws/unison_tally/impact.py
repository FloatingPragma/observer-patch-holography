"""The two impacts and the separate exit counters."""

from collections import Counter
from .meters import REBATE, ACK_A, ACK_B, require


def reconstruct(ratios):
    # This function gets exactly the two pairs of ticket counts.
    keep = refund = 0
    eq = []
    for f, g in ratios:
        require((f == 0) == (g == 0), "uncharged receipt")
        keep += f
        eq.append((-g, f, g * keep + f * refund))
        refund += g
    (x, y, z), (p, q, r) = eq
    determinant = x * q - p * y
    if not determinant:
        return
    a, u = divmod(z * q - r * y, determinant)
    b, v = divmod(x * r - p * z, determinant)
    require(a > 0 and b > refund and not (u or v), "incoming solution")
    ans = [(a, b)]
    for f, g in ratios:
        a += f
        b -= g
        ans.append((a, b))
    return ans


def compare_trace(start, periods, hits, terminal, stats):
    stats["complete"] += 1
    answer = reconstruct(hits)
    if answer is not None:
        stats["two_hits"] += 1
        require(sorted(answer[-1]) == sorted(terminal), "terminal power")
    else:
        stats["singular"] += 1
    # Assigning strips to the input needs a direction. The two
    # mechanical counter readings themselves predict unordered sizes.
    f = sum(x for x, y in hits)
    g = sum(y for x, y in hits)
    alternatives = []
    for x, y in set([terminal, terminal[::-1]]):
        if x <= f:
            continue
        if (x - f) * (y + g) != x * y:
            continue
        a, b = x - f, y + g
        seq = [(a, b)]
        for amount, change in hits:
            a += amount
            b -= change
            if a * b != x * y:
                break
            seq.append((a, b))
        if len(seq) == 3:
            alternatives.append(seq)
    require(alternatives, "undo")
    require(answer is None or answer in alternatives, "mechanical")
    if len(alternatives) > 1:
        stats["orientation_open"] += 1
    m2 = 4 * terminal[0] * terminal[1]
    expected = answer if answer is not None else alternatives[0]
    matches = True
    with_rest = False
    for (delta, rnge, short), (a, b) in zip(periods, expected, strict=True):
        require(
            (a + b) == delta and sorted([short, delta - short]) == sorted([a, b]),
            "pulse duration",
        )
        require(rnge <= abs(a - b), "range too long")
        if rnge != abs(a - b):
            matches = False
        if rnge == 0 and a == b:
            with_rest = True
    if matches:
        stats["all_ranges"] += 1
        if answer is not None:
            stats["two_ranges"] += 1
        if len(set(d for d, x, s in periods)) > 1:
            stats["motion_change"] += 1
        stats["reversal"] += int(len(set(d for d, x, s in periods)) == 1 and f > 0)
        if with_rest and any(r for d, r, s in periods):
            stats["moving_and_rest"] += 1
            if answer is not None:
                stats["direct_rest"] += 1
    return dict(
        start=start,
        impact=hits,
        reading=answer,
        terminal=terminal,
        m2=m2,
        durations=periods,
        clock=matches,
        rest=with_rest,
    )


def track(data, *, edges=True):
    graph, ranges, meetings, movements, starts, end, gates, emitted = data
    totals = Counter()
    traces = []
    for t, x in starts:
        totals["born"] += 1
        if meetings[t, x][0] != 1:
            totals["birth_cut"] += 1
            continue
        prev = t, x
        short = None
        periods = []
        hits = []
        h = x
        path = [h]
        exits = []
        prediction = None
        for tm in range(t, end):
            choices = movements.get((tm, h), {})
            require(sum(choices.values()) == 1, "lost charge")
            z = next(iter(choices))
            if edges and movements.get((tm, z), {}).get(h, 0):
                totals["crossed"] += 1
                break
            h = z
            path.append(h)
            count, change, tick = meetings[tm + 1, h]
            if count != 1:
                totals["cut"] += 1
                break
            if change:
                require(short is None, "extra reversal")
                short = tm + 1 - prev[0]
            if not tick:
                continue
            require(short and tm + 1 > prev[0] + short, "turn")
            periods.append((tm + 1 - prev[0], int(ranges[prev[1], h]), short))
            prev = (tm + 1, h)
            exits.append(h)
            short = None
            asked, paid, retired = gates[prev]
            if tm + 1 == end:
                totals["late_meter"] += 1
                break
            receipt = emitted.get(prev, Counter())
            if len(periods) < 3:
                require(
                    asked == len(periods) and paid in (0, asked) and not retired,
                    "wrong offer",
                )
                hits.append((paid, receipt[REBATE]))
                totals["accepted" if paid else "refused"] += 1
                if len(hits) == 2:
                    prediction = reconstruct(hits)
                    if prediction:
                        totals["unique_before_capture"] += 1
                        # The refund reaches the meter after one admitted hop.
                        require(sum(prediction[-1]) >= 2, "not before release")
            else:
                require(retired == 1 and not asked and not paid, "terminal")
                a, b = receipt[ACK_A], receipt[ACK_B]
                require(a > 0 and b > 0, "lost exit")
                trace = compare_trace((t, x), periods, hits, (a, b), totals)
                require(prediction == trace["reading"], "late change")
                prediction_check(trace)
                trace["ends"] = exits
                trace["travel"] = path
                traces.append(trace)
                break
        else:
            totals["stopped"] += 1
    return totals, traces


def prediction_check(trace):
    out = blinded(trace["impact"])
    if out is None:
        require(trace["reading"] is None, "singular")
        return
    periods = trace["durations"]
    require(out[0] == [trace["m2"]] * 3, "independent mass")
    require(out[1] == [k[0] for k in periods], "independent clock")
    require((out[2] == [k[1] for k in periods]) == trace["clock"], "range")


def blinded(e):
    # Independent work calculation. Never gets the clock, widths or release.
    (f, g), (ff, gg) = e
    # Constant mass under directed power transfer: 2wE-2pP=p^2-w^2
    w, p = f - g, f + g
    ww, pp = ff - gg, ff + gg
    a, b = w + ww, p + pp
    determinant = p * a - b * w
    if not determinant:
        return
    d = (p * p - w * w) // 2
    z = (b * b - a * a) // 2
    energy, rem = divmod(p * z - b * d, determinant)
    momentum, rem2 = divmod(w * z - a * d, determinant)
    require(not (rem or rem2) and energy > abs(momentum), "no scale")
    return (
        3 * [energy * energy - momentum * momentum],
        [energy, energy + w, energy + a],
        [abs(momentum), abs(momentum + p), abs(momentum + b)],
    )
