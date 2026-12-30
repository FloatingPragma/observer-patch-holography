"""Check endpoint-order conventions and constant direct travel times on the untouched two volleys."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from graphlib import TopologicalSorter
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))


def streams(rows, chart, edge):
    # Node numbering is shared with clock_order: one node per journal entry.
    site, pair, receipts, current = {}, {}, {}, Counter()
    seq = 0
    for frame, row in enumerate(rows):
        for text, words in row["words"].items():
            h = int(text)
            counts = Counter()
            for raw in bytes.fromhex(words):
                tag, op = divmod(raw, 8)
                links = chart[text]
                link = (
                    (h, links["doors"][op])
                    if op < 3
                    else (links["incoming"][op - 3], h)
                )
                counts[link] += 1
                t = (frame, *link, counts[link])
                pair.setdefault(t, {})["send" if op < 3 else "receive"] = (seq, tag)
                if op >= 3:
                    current[h] += 1
                    if h in edge:
                        receipts[t] = (edge.index(h), current[h])
                site[seq] = (h, t, op >= 3, current[h])
                seq += 1
    for (_, _, dest, _), halves in pair.items():
        if dest is None:
            assert set(halves) == {"send"}
        else:
            assert halves["send"][1] == halves["receive"][1]
    return site, pair, receipts


def zero_time(site, anchors, edge):
    # Each distinct local entry may share a time with its neighbour. Consecutive
    # receipts of any one station must remain strictly separated.
    parents, last, prev_receipt = defaultdict(dict), {}, {}
    for h, t, received, _ in site.values():
        pre = parents[t]
        if h in last:
            pre.setdefault(last[h], 0)
        if received:
            if h in prev_receipt:
                pre[prev_receipt[h]] = 1
            prev_receipt[h] = t
        last[h] = t
    topo = list(TopologicalSorter(parents).static_order())
    step = F(1, len(topo) + 1)
    times = {}
    for t in topo:
        after = max(
            (times[k] + strict * step for k, strict in parents[t].items()),
            default=F(-2),
        )
        if t in anchors:
            side, i = anchors[t]
            times[t] = F(i - side)
            assert times[t] >= after
        else:
            times[t] = after
    return times


def reduce_forms(forms):
    """Keep the tightest constant for each proportional directional inequality."""
    unique = {}
    for c, *linear in forms:
        if not any(linear):
            if c <= 0:
                return [(F(-1),) + (0,) * len(linear)]
            continue
        divisor = gcd(*linear)
        direction = tuple(v // divisor for v in linear)
        intercept = F(c, divisor)
        if direction not in unique or intercept < unique[direction]:
            unique[direction] = intercept
    return [(c, *v) for v, c in unique.items()]


def eliminate(forms, index):
    pos = [f for f in forms if f[index] > 0]
    neg = [f for f in forms if f[index] < 0]
    rest = [f for f in forms if f[index] == 0]
    for p in pos:
        for n in neg:
            rest.append(
                tuple(a * p[index] - b * n[index] for a, b in zip(n, p, strict=True))
            )
    return reduce_forms(rest)


def dated_constraints(rows, chart, edge, include_start=True, tickets=None):
    """Dates on all H/T receipts and the issues of the specified direct tickets.

    A ticket is (frame, sender, recipient, directional ordinal). With no selection
    every direct ticket is eligible. Bracketed mode omits issues without a
    preceding and a subsequent receipt at that sender inside the observation.
    """
    order = R["clock_order"](rows, chart, edge)
    _, totals, topo, parents, stamps = order
    site, pairs, anchors = streams(rows, chart, edge)
    assert all(anchors[site[k][1]] == value[:2] for k, value in stamps.items())
    forms = {}  # date = constant + b*q + c*o + d*forward + e*return
    for t, (side, i) in anchors.items():
        node = pairs[t]["receive"][0]
        forms[node] = (i, 0, 0, 0, 0) if side == 0 else (0, i, 1, 0, 0)
    if tickets is not None:
        assert all(t in pairs and t[1:3] in (edge, edge[::-1]) for t in tickets)
    for t, halves in pairs.items():
        u, v = t[1:3]
        if (u, v) not in (edge, edge[::-1]) or (
            tickets is not None and t not in tickets
        ):
            continue
        send = halves["send"][0]
        recv = halves["receive"][0]
        side = edge.index(u)
        s = site[send][-1]
        if include_start or 0 < s < totals[-1][side]:
            f = list(forms[recv])
            f[3 + side] = -1
            forms[send] = tuple(f)
    before = {}
    constraints = [(0, 1, 0, 0, 0), (0, 0, 0, 1, 0), (0, 0, 0, 0, 1)]
    for node in topo:
        known = set()
        for parent in parents[node]:
            known.update(before[parent])
            if parent in forms:
                known.add(parent)
        before[node] = known
        if node in forms:
            constraints.extend(
                tuple(x - y for x, y in zip(forms[node], forms[k], strict=True))
                for k in known
            )
    return reduce_forms(constraints), (topo, parents, forms)


def joint(rows, chart, edge, include_start):
    constraints, (topo, parents, forms) = dated_constraints(
        rows, chart, edge, include_start
    )
    steps = []
    remaining = [2, 3, 4]
    while remaining:
        index = min(
            remaining,
            key=lambda i: sum(f[i] < 0 for f in constraints)
            * sum(f[i] > 0 for f in constraints),
        )
        steps.append((index, constraints))
        remaining.remove(index)
        constraints = eliminate(constraints, index)
    if any(c <= 0 and not any(v) for c, *v in constraints):
        return None
    lower = max((-F(f[0], f[1]) for f in constraints if f[1] > 0), default=F(0))
    upper = min((-F(f[0], f[1]) for f in constraints if f[1] < 0), default=None)
    if upper is not None and lower >= upper:
        return None
    values = [F(1), (lower + upper) / 2 if upper is not None else lower + 1, 0, 0, 0]
    for index, group in reversed(steps):
        limits = [
            (-sum(x * y for x, y in zip(f, values, strict=True)) / f[index], f[index])
            for f in group
            if f[index]
        ]
        low = max((k for k, sign in limits if sign > 0), default=None)
        high = min((k for k, sign in limits if sign < 0), default=None)
        values[index] = (
            (low + high) / 2
            if low is not None and high is not None
            else low + 1
            if low is not None
            else high - 1
            if high is not None
            else F(0)
        )
        assert all(
            sum(x * y for x, y in zip(f, values, strict=True)) > 0 for f in group
        )
    dates = {
        node: sum(x * y for x, y in zip(form, values, strict=True))
        for node, form in forms.items()
    }
    R["extend_dates"](topo, parents, dates)
    return lower, upper, tuple(values[1:])


def main():
    data = R["TRAIN"]["load"](HERE.parent / "books.json.gz")
    for width, panel in data.items():
        for arm, trial in panel["trials"].items():
            run = trial["continuation"]
            rows = run["rounds"]["on_reply"][:2]
            edge = tuple(run["edge"])
            site, _, anchors = streams(rows, panel["roster"], edge)
            zero_time(site, anchors, edge)
            for all_legs in (False, True):
                result = joint(rows, panel["roster"], edge, all_legs)
                if arm == "C3":
                    assert result[:2] == (F(2, 3) if all_legs else F(1, 2), F(1))
                else:
                    assert result is None
                print(
                    width,
                    arm,
                    "all direct tickets" if all_legs else "bracketed only",
                    result,
                )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
