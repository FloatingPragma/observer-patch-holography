"""Bounded 1486. Check the branches allowing arbitrarily short 21–38 flights."""

from collections import Counter
from fractions import Fraction as Q
from itertools import groupby
from pathlib import Path
from runpy import run_path

PAIR = run_path(str(Path(__file__).resolve().with_name("unequal.py")))
T, C, U = (PAIR[key] for key in ("T", "C", "U"))
D = PAIR["STATIC"]["MENU"]["PANEL"]
FIT = D["FIT"]
IDS = FIT["U"]


def groups(dates, names):
    return {
        d: tuple(x for _, x in g)
        for d, g in groupby(zip(dates, names, strict=True), key=lambda z: z[0])
    }


def verify(row, extra, orders, stop, counts):
    pr, s, _, _, n, _, log, raw, x, y, bills = row
    words, reports, paid, prices, received, sent = FIT["forecast"](
        *row[:6], orders(*row[1:6])
    )
    assert words == raw and sorted(log) == sorted(paid)
    assert reports == {0: x[0], 7: y[0]}
    pos = [i for i, b in enumerate(bytes.fromhex(words[0]), 1) if b >= 3]
    expected = []
    for i in range(3):
        j = pos[stop(s, n, i) - 1]
        expected.append([j, bytes(k % 3 for k in range(prices[j])).hex(), 8])
    assert expected == bills
    counts["entries"] += sum(len(w) // 2 for w in words)
    counts["reports"] += len(x[0]) + len(y[0])
    counts["stops"] += len(bills)
    # Books identify the links by ordinal. The dates are predictions of FIT.
    obs = PAIR["inspect"](row, extra)
    k = received[0][42 + 2 * s - 1]
    assert k == 4 * (82 + 4 * s) - 1
    for u, offset, sponsor in ((8, 1, 0), (23, 3, 7)):
        j = IDS.index(u)
        assert sent[sponsor] == [t for t in range(offset - 1, 800, 4) for _ in range(3)]
        assert sorted(set(received[j])) == list(range(offset, 800, 4))
        assert sorted(set(sent[j])) == list(range(offset + 1, 800, 4))
        assert [len(list(g)) for _, g in groupby(received[j])] == list(
            map(len, obs[u][0])
        )
        assert [len(list(g)) for _, g in groupby(sent[j])] == list(map(len, obs[u][1]))

    j = IDS.index(38)
    ins, outs = obs[38]
    dates = sorted(set(received[j]))
    assert sorted(set(sent[j])) == [d + 1 for d in dates]
    assert [len(list(g)) for _, g in groupby(received[j])] == list(map(len, ins))
    assert [len(list(g)) for _, g in groupby(sent[j])] == list(map(len, outs))
    at = dict(zip(dates, zip(ins, outs, strict=True), strict=True))
    assert dates[0] == 5 and dates[-1] == 797
    assert ins[0] == (21,)
    first_back = next(d + 1 for d, (_, tx) in at.items() if 21 in tx)
    assert first_back == 10 and first_back + 1 < k - 1
    counts["first return", first_back] += 1
    for i, (d, (rx, tx)) in enumerate(at.items()):
        if i:
            assert d - dates[i - 1] >= 4
        if len(rx) > 1:
            assert d <= k - 14
        if d <= k:
            continue
        if rx == (21,):
            assert tx == (23,) and ins[i - 1] == (23,)
            gap = d - dates[i - 1]
            assert gap in (4, 8)
            counts["gap", gap] += 1
        else:
            assert rx == (23,)
    for i in (196, 200) if extra else (194, 198):
        d = 4 * (i - 1) - 7
        assert d > k + 4
        assert at[d] == ((21,), (23,)) and at[d + 4] == ((23,), (21,))
        assert d - 4 not in at and at[d - 8][0] == (23,)
        intake = obs[23][0][i - 3]
        assert (intake.index(40) < intake.index(38)) == pr
        counts["late pairs"] += 1

    j = IDS.index(10)
    slots = FIT["P"]["slots"](pr)[10]
    sources = [slots[b - 3] for b in bytes.fromhex(words[j]) if b >= 3]
    pairs = groups(received[j], sources)
    ties = [d for d, g in pairs.items() if len(g) == 2]
    assert all(pairs[d] == slots for d in ties)
    assert (slots.index(23) < slots.index(3)) == pr
    assert ties[0] < k - 1 and ties[-1] > k + 4
    assert ties[0] in (9, 25) and ties[-1] == (789 if extra else 797)
    counts["settings"] += 1
    for u, v in ((21, 38), (38, 21)):
        i, j = IDS.index(u), IDS.index(v)
        out = [FIT["NEAR"][i][b] for b in bytes.fromhex(words[i]) if b < 3]
        slots = FIT["P"]["slots"](pr)[v]
        arrivals = [slots[b - 3] for b in bytes.fromhex(words[j]) if b >= 3]
        departures = [t for t, name in zip(sent[i], out, strict=True) if name == v]
        dates_in = [
            t for t, name in zip(received[j], arrivals, strict=True) if name == u
        ]
        assert dates_in == [t + 1 for t in departures]
        assert departures[1] + 1 < k - 1
        assert k + 4 < departures[48] < departures[49] < departures[50]
        shift = 0 if u == 21 else 6
        assert departures[49:51] == [
            4 * (i - 1) - 8 + shift for i in ((196, 200) if extra else (194, 198))
        ]
        counts["triples"] += 1
    return obs, ties


def records():
    counts = Counter()
    panels = (
        (T["records"](), T["plan"], T["target"], False),
        (C["records"](), T["plan"], T["target"], False),
        (U["records"](T), U["H"]["orders"], U["H"]["stop_at"], False),
        (D["records"](), D["orders"], D["stop"], True),
    )
    for rows, orders, stop, extra in panels:
        index = {tuple(row[:6]): row for row in rows}
        assert len(index) == len(rows) == 2 * sum(not r[0] for r in rows)
        for key, row in index.items():
            if key[0]:
                continue
            rev = index[True, *key[1:]]
            a, ties = verify(row, extra, orders, stop, counts)
            b, other = verify(rev, extra, orders, stop, counts)
            assert ties == other
            for u, (rx, tx) in a.items():
                assert b[u][1] == tx and list(b[u][0]) == [g[::-1] for g in rx]
            counts["priority pairs"] += 1
        print(len(rows), "settings verified")
    print(dict(counts))
    assert counts["priority pairs"] == 496 and counts["late pairs"] == 1984
    assert counts["gap", 4] == 1472 and counts["gap", 8] == 22280
    assert counts["entries"] == 3813504 and counts["reports"] == 201792
    assert counts["stops"] == 2976 and counts["triples"] == 1984


def controls():
    """Exact timing checks. A curved test derivative on a finite interval."""
    count = 0
    for slope in (Q(0), Q(1, 512), Q(1, 1024)):
        # Origin at onset. All samples lie inside the inverse's domain.
        def S(u):
            return u / (1 + slope * max(u, 0))

        def inv(t):
            assert t * slope < 1
            return t / (1 - slope * max(t, 0))

        def light(t, z, w):
            d = abs(z - w)
            return S(inv(t - z) + d + z - w) + w

        for n in (7, 12, 20):
            q, ell, p = Q(1, 2**n), Q(1, 4), Q(3, 8)
            compact = dict(zip(IDS, (0, -ell, 0, -q, -q - p, -q, 0, -q), strict=True))
            separate = dict(
                zip(IDS, (0, -ell, -q, -2 * q, -p, -3 * q, q, -4 * q), strict=True)
            )
            assert len(set(separate.values())) == 8
            for z in (compact, separate):
                for t in map(Q, (-4, 0, 4, 200, 470)):
                    for u, peers in zip(IDS, FIT["P"]["PEERS"], strict=True):
                        low = min(z[v] for v in peers)
                        w = z[u]
                        shift = 0
                        if u in (8, 23):
                            shift = t + low - w - light(t, low, w)
                        for v in peers:
                            d = abs(z[v] - w)
                            assert 0 < d <= p + q
                            first = light(t, z[v], w)
                            correction = t + d - first - shift
                            assert 0 <= correction <= 8 * q
                            assert first + 1 - d + correction == t + 1 - shift
                            if z == compact and (v, u) not in ((21, 38), (3, 10)):
                                assert correction == 0
                            if (v, u) == (3, 10):
                                assert (correction > 0) == (slope > 0 and t >= 0)
                            count += 1

                    # No varying wait at 38. Recovering after a gap of four
                    # swallows the advance. A gap of eight passes it on.
                    first = light(t, 0, -q)
                    loss = t + q - first
                    assert 0 <= loss < 2 * q
                    for gap in (4, 8):
                        issue = max(first + 2 - q, t + 2 - gap + 4)
                        a = t + 2 - issue
                        assert a == (0 if gap == 4 else loss)
                        early = light(issue, -q, -q - p)
                        direct = light(t + 2, -q, -q - p)
                        assert 0 <= direct - early <= a
                        assert (direct > early) == (a > 0)
                    # Use a later independent return, in both directions.
                    back = t + 6
                    end = light(back, -q, 0)
                    direct_E = (end - t) - (back - first)
                    registered_E = (end + 1 - q - t) - (back - (first + 1 - q))
                    assert direct_E == 2 * q - loss and registered_E == 2 - loss
                    assert registered_E + loss == 2
    print(count, "directed registration controls")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    controls()
    records()
