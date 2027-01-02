"""Compare spendable work at three observers on matched two-grant trials."""

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE.parent / "read.py"))
A, R, Q = M["A"], M["R"], M["Q"]
DIGEST = "49bfac1ccec130b31431f685f5b6f1163c4d2a0179f12f6e14dab0d4e59ca62b"


def stations(rings, chart):
    u, c, d, w, _, y, b, _ = rings[0]
    (n,) = set(chart[b][0]) - {c, y}
    a, back, z = chart[n][0]
    # N is at the edge of the archive. N alone records its A and Z contacts.
    assert back == b and {a, z}.isdisjoint(chart)
    return u, c, d, w, y, b, n, a, z


def bursts(page, chart, x):
    return [
        (incoming, tuple(chart[x][int(incoming)][p % 8 % 3] for p in codes))
        for incoming, codes in groupby(page, lambda p: p % 8 >= 3)
    ]


def selected(history, chart, x, index, payer=None):
    page = M["word"](history, x)
    blocks = bursts(page, chart, x)
    positions = [
        i
        for i, (inc, people) in enumerate(blocks)
        if inc and (payer is None or payer in people)
    ]
    first = positions[index - 1]
    offset = sum(len(q) for _, q in blocks[:first])
    return page[:offset], blocks[first:]


def ticket(history, chart, x, y, n):
    """Issue/receipt positions of directed payment n from the cut."""

    def position(v, slot):
        return [i for i, p in enumerate(M["word"](history, v)) if p % 8 == slot][n - 1]

    return position(x, chart[x][0].index(y)), position(y, 3 + chart[y][1].index(x))


def checkpoint(
    site, index, payer, counts, order, history, chart, prefix, start, grant=0
):
    before, blocks = selected(history, chart, site, index, payer)
    available, door = R["at_cut"](prefix[site], start[site])
    available, door = R["at_cut"](
        bytes(v % 8 for v in before), (available + grant + 1, door)
    )
    assert available == 0
    expected = tuple(chart[site][0][(door + i) % 3] for i in range(sum(counts)))
    assert expected == order
    assert len(set(order[:3])) == 3
    offset = 0
    for j, size in enumerate(counts):
        (inc, people), (pay, outputs) = blocks[2 * j : 2 * j + 2]
        assert inc and not pay and len(people) == size
        assert outputs == order[offset : offset + size]
        offset += size
    # Exact minimum extra grants. No further receipts before finishing
    # the fixed order. All available credits were spent on its prefix.
    assert counts[0] <= 3 <= len(order)
    return (
        before,
        [set(v) for inc, v in blocks[: 2 * len(counts)] if inc],
        3 - counts[0],
    )


def trial(layout, k, h, early, history, prefix, start, short):
    _, readers, rings, chart, _ = layout
    u, c, d, w, y, b, n, a, z = stations(rings, chart)
    j = 2 * h
    for v in (c, b):
        assert sum(inc for inc, _ in bursts(prefix[v], chart, v)) == 2 * k - 1
    assert prefix[n].count(3 + chart[n][1].index(b)) == k - 1
    first, cin, cost_c = checkpoint(
        c,
        j,
        None,
        (2, 1) if early else (1, 2),
        (d, b, u),
        history,
        chart,
        prefix,
        start,
    )
    second, bin_, cost_b = checkpoint(
        b,
        j,
        None,
        (3, 1, 2) if early else (2, 1, 3),
        (c, y, n) * 2,
        history,
        chart,
        prefix,
        start,
        1,
    )
    assert cin == ([{u, d}, {b}] if early else [{u}, {d, b}])
    assert bin_ == ([{c, n, y}, {n}, {c, y}] if early else [{n, y}, {c}, {n, y, c}])
    inbound = [{b}, {a}, {b, z}] if short else [{b}, {a, z}, {b}]
    if not early:
        inbound = [{b, a}, {b, z}] if short else [{b, a, z}, {b}]
    third, nin, cost_n = checkpoint(
        n,
        h + 2,
        b,
        tuple(map(len, inbound)),
        (b, z, a, b),
        history,
        chart,
        prefix,
        start,
    )
    assert nin == inbound
    # The same ordinal goes first in opposite directions on the two copies.
    cb, bc_in = ticket(history, chart, c, b, h + 1)
    bc, cb_in = ticket(history, chart, b, c, h + 1)
    assert (cb < cb_in) == (bc_in < bc) == early
    dc, dc_in = ticket(history, chart, d, c, h + 1)
    _, wd_in = ticket(history, chart, w, d, h)
    assert (dc < wd_in) == early

    def at(receipt, before, groups, i):
        start = len(before) + 2 * sum(map(len, groups[:i]))
        return start <= receipt < start + len(groups[i])

    assert at(dc_in, first, cin, 1 - early)
    assert at(cb_in, first, cin, 1)
    assert at(bc_in, second, bin_, 1 - early)
    bn, bn_in = ticket(history, chart, b, n, h + 2)
    assert at(bn_in, third, nin, 0)
    # Both local issues actually occur at the selected position in the order.
    assert cb == len(first) + 1 + len(cin[0]) + (0 if early else len(cin[1]))
    assert bc == len(second) + len(bin_[0])
    assert bn == len(second) + 2 + len(bin_[0]) + (0 if early else len(bin_[1]))
    return (first, second, third), (cost_c, cost_b, cost_n)


def purchases():
    data = (HERE / "purchases.json").read_bytes()
    assert sha256(data).hexdigest() == DIGEST
    return {
        (key, k, v): (calls, transfers)
        for key, k, v, calls, transfers in json.loads(data)
    }


def audit_order(purchase, chart, launch, prefix, history, v, before, order, cost):
    calls, transfers = purchase
    assert calls == [[0, 0]] * (3 - cost) + [[0, 8], [1, 0], [0, 0]] * cost + [[0, 8]]

    def base(x):
        return sum(x in ticket[:2] for ticket in launch) + len(prefix[x])

    end = len(before) + 3 - cost
    for i in range(1, len(history) + 1):
        if len(M["word"](history[:i], v)) == end:
            break
    assert (
        M["word"](history[:i], v).startswith(before)
        and len(M["word"](history[:i], v)) == end
    )
    for j, (destination, (peer, s, out, r, inc)) in enumerate(
        zip(order, transfers, strict=True), 1
    ):
        assert s == base(v) + end + j and peer == destination
        assert out % 8 == chart[v][0].index(peer) and out // 8 == inc // 8
        if peer in chart:
            assert inc % 8 == 3 + chart[peer][1].index(v)
            assert r == base(peer) + len(M["word"](history[:i], peer)) + 1


def check():
    free = Q["load"]()
    layouts = {n: Q["LAB"]["layout"](n) for n in (202, 5)}
    now = M["load"]("FILE", M["FIRST"])
    later = M["load"]("LATER", M["NEXT"])
    matched = defaultdict(dict)
    controls = Counter()
    receipts = purchases()
    assert len(receipts) == 12
    for level, scan, key, state, stops in A["openings"]():
        layout = layouts[level]
        _, readers, rings, chart, _ = layout
        u, c, d, w, y, b, n, a, z = stations(rings, chart)
        assert (c, b, n, a, z) == {
            202: (65277, 65278, 65275, 65268, 65258),
            5: (1641, 1646, 1645, 1578, 1656),
        }[level]
        initial = dict(zip(sorted(chart), state, strict=True))
        raw = free[f"{level}/{scan}"][key]
        books, _ = Q["validate_release"](chart, rings, key, raw)
        for k, (lengths, _) in enumerate(stops, 1):
            cut = R["T"]["CHECK"](chart, books, lengths, readers[1], k)
            left, right = M["phases"](readers, chart, books, k)
            count = 0 if key[1] == "-" else 2 if key[1] == "b" else 1
            h = 5 - count
            *tag, copies = next(now)
            assert tag == [level, scan, key, k] and len(copies) == 4
            for f, history in zip(A["FOUR"], copies, strict=True):
                M["verify_frames"](history, chart, cut, books, not any(f))
                _, groups = selected(history, chart, c, 2 * h)
                assert groups[0][0] and not groups[1][0]
                assert len(groups[0][1]) == len(groups[1][1]) == 1 + right * f[1]
                changed = groups[1][1][0] != d
                if f[0]:
                    assert not changed
                controls[f, changed] += 1
            for delay in range(3):
                if k + delay > len(stops):
                    continue
                history = copies[3]
                if delay:
                    *tag, issued, history = next(later)
                    assert tag == [level, scan, key, k, delay]
                    assert history[:issued] == copies[1][:issued]
                    centre, _, primary, _ = readers[1]
                    slot = 3 + chart[centre][1].index(primary)
                    assert [
                        i
                        for i, step in enumerate(history, 1)
                        for v in bytes.fromhex(step.get(str(centre), ""))
                        if v % 8 == slot
                    ][delay - 1] == issued
                    M["verify_frames"](history, chart, cut, books)
                early = right ^ (delay % 2)
                short = (level, key[1], k, delay) == (5, "-", 4, 0)
                past, cost = trial(
                    layout, k, h + delay, early, history, cut, initial, short
                )
                if level == 5 and not scan and not delay and (key, k, c) in receipts:
                    orders = {c: (d, b, u), b: (c, y, n), n: (b, z, a)}
                    for v, before, price in zip(orders, past, cost, strict=True):
                        audit_order(
                            receipts.pop((key, k, v)),
                            chart,
                            raw[0],
                            cut,
                            history,
                            v,
                            before,
                            orders[v],
                            price,
                        )
                local = tuple(
                    (
                        tuple(tuple(act) for act in raw[0] if v in act[:2]),
                        initial[v],
                        cut[v],
                        p,
                    )
                    for v, p in zip((c, b, n), past, strict=True)
                )
                matched[level, scan, key[:2], k, delay][early] = local, cost
    assert next(now, None) is None and next(later, None) is None
    assert len(matched) == 384 and not receipts
    results = Counter()
    for pair in matched.values():
        (late, a), (early, b) = pair[0], pair[1]
        assert late == early
        results[a, b] += 1
    assert results == {((2, 1, 0), (1, 0, 2)): 380, ((2, 1, 1), (1, 0, 2)): 4}
    assert all(controls[(1, g), False] == 320 for g in (0, 1))
    assert all(controls[(0, g), True] == 192 for g in (0, 1))
    print(
        "Minimum grants (C,B,N) on separate copies, later and earlier D payment",
        results,
    )
    print(
        "Changed first door at C without the left grant",
        controls[(0, 1), True],
        "of 320",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
