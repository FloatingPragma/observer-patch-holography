"""Translate a local reply count to a difference of incoming partner dates."""

from collections import Counter
from itertools import groupby

D = [1, 3, 8, 21, 55, 144, 377]


def outstanding(events, row, route):
    """Prefix at every forward issue and at the final station's forward receipts."""
    lines = []
    for i, site in enumerate(route[1:], 1):
        parent = route[i-1]
        child = route[i+1] if i+1 < len(route) else None
        received = returned = inward = unpaid = 0
        out = []
        for intake, peer in events(row, site):
            if intake:
                unpaid += 1
                received += peer == parent
                inward += peer == child
                if child is None and peer == parent:
                    out.append(returned)
            else:
                unpaid -= 1
                returned += peer == parent
                if peer == child:
                    out.append((received, returned, unpaid, inward))
        lines.append(out)
    return lines


def gaps(row, events, arm, drive, depth):
    route = arm(drive)[:depth+1]
    partner = 0 if drive == "L" else 7
    end = route[-1]
    dates = next(b for x, y, _, b in row["feeds"] if x == partner and y == end)
    peers = [j for incoming, j in events(row, end) if incoming]
    stamps = [n for j, n in zip(peers, dates, strict=True) if j == route[-2]]
    lines = outstanding(events, row, route)
    old = None
    counts = Counter()
    for seq, (b, stamp) in enumerate(zip(lines[-1], stamps, strict=True), 1):
        # Trace the latest chain of outward issues, never using a date
        # to pick a predecessor. The residual is a retrospective reading.
        ticket, back, rest = seq, b, 0
        for i in range(depth-2, -1, -1):
            if not ticket:
                break
            ticket, sent, unpaid, heard = lines[i][ticket-1]
            assert back >= heard and unpaid >= 0
            rest += D[i] * (unpaid + back - heard)
            back = sent
        if not ticket:
            assert old is None and row["key"][-1] == "X"
            counts["early"] += 1
            continue
        if ticket > 1100:
            break
        assert stamp == ticket - 1
        if old is not None:
            date, previous, correction = old
            estimate = D[depth-1] - D[depth-2]*(b-previous)
            error = stamp - date - estimate
            assert error == rest - correction
            counts[error] += 1
        old = stamp, b, rest
    return counts


def rates(row, events):
    """Price a group only at its last receipt. Scale all prices by 21."""
    drive = row["key"][-1]
    period = 375 if drive == "X" else 377
    for x, y, dates, _ in row["feeds"]:
        if y not in (2, 5):
            continue
        partner = {1: 0, 6: 7, 0: 1, 7: 6}[x]
        payers = [j for incoming, j in events(row, x) if incoming]
        close = [t for j, t in zip(payers, dates, strict=True) if j == partner]
        if x in (1, 6) and row["address"][x][1]:
            close = close[1:]  # An intake before the first purchase.
        t = [0] + close
        outside, inside = (1, 3) if y == 2 else (6, 4)
        prices, intake, payments = [0], [None], []
        outer = inner = together = 0
        for incoming, g in groupby(events(row, y), key=lambda event: event[0]):
            block = [j for _, j in g]
            if incoming:
                assert len(block) == len(set(block)) and set(block) <= {outside, inside}
                for j in block:
                    outer += j == outside
                    inner += j == inside
                    together += len(block) == 2 and j == outside
                    intake.append((outer, inner, together, len(payments)))
                    prices.append(prices[-1])
                prices[-1] += 21 if outside in block else 374
            else:
                payments.extend(block)
        if drive == "X":
            expected, turns = (375, 75, 75), 150
        elif x in (1, 6):
            expected, turns = (377, 55, 55), 144
        else:
            expected, turns = (3, 21, 0), 8
        for i in range(500, 1101-period):
            a, b = t[i], t[i+period]
            first, last = intake[a], intake[b]
            issues = payments[first[3]:last[3]]
            assert tuple(last[j]-first[j] for j in range(3)) == expected
            assert all(issues.count(j) == turns for j in (outside, inside, 8))
            assert prices[b] - prices[a] == 21*period
        yield sum(prices[t[j+1]] - prices[t[j]] != 21 for j in range(500, 1100))


def run(rows, events, arm):
    delays = Counter()
    single = []
    for row in rows:
        key = row["key"][-1]
        if key in "YZ":
            continue
        single.extend(rates(row, events))
        for drive in ("LR" if key == "X" else key):
            for d in ([4] if key == "X" else [2, 4, 6]):
                for x, n in gaps(row, events, arm, drive, d).items():
                    delays[key == "X", d, x] += n
    assert single == [600]*120
    assert delays == {(False, 2, 0): 14808, (False, 2, 1): 138, (False, 2, -1): 138,
                      (False, 4, 0): 2180, (False, 6, 0): 286,
                      (True, 4, 0): 5256, (True, 4, "early"): 6}
    print("All 22,806 assigned gaps balance, including the 276 local errors.")
