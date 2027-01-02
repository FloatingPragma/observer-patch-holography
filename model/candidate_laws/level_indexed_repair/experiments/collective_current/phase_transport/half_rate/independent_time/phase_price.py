"""Compare measured grant prices at one final outgoing ordinal of X."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "turn_pair.py"))
P = T["P"]


def order(page):
    return bytes(q for q in page if q < 3)


def measure(offer, chart, x, start, target, bonus):
    """Read the grant cost to the same last job, including the purchase control."""
    status, records = offer
    full = P["LAB"]["BILL"](x, chart, offer)
    after = {int(v): bytes.fromhex(w) for v, w in records.items()}
    jobs = after[x]
    done = order(start)
    remaining = target - len(done)
    assert 1 <= remaining <= len(status) == len(jobs) == 12
    # X starts with one resident. No other ordinary grant precedes the sale.
    spare = len(start) - 2 * len(done) + bonus
    assert 0 <= spare < remaining
    assert status == [0] * spare + [8] * (12 - spare)
    price = status[:remaining].count(8)
    assert price == remaining - spare
    issued = done + jobs[:remaining]
    assert len(issued) == target and all(
        q == (issued[0] + i) % 3 for i, q in enumerate(issued)
    )
    # All other issuers are held during the purchase. Each corresponding
    # prefix of destination receipts is the one that closes these jobs.
    for d, v in enumerate(chart[x][0]):
        received = after[v][: jobs[:remaining].count(d)]
        assert received == bytes([3 + chart[v][1].index(x)]) * jobs[:remaining].count(d)
    return price, issued, full, (jobs[-1] + 1) % 3


def check():
    early, both, shifted = (T["archive"](i) for i in (1, 2, 3))
    counts = Counter()
    for level, rev in T["PANELS"]:
        for flip in (False, True):
            chart, at = P["layout"](level, flip)
            u, x, p, s = (at[j] for j in (2034, 2036, 2045, 1941))
            local = level == 5 or not flip
            reports = defaultdict(dict)
            for plan in T["CASES"] + T["OTHER"]:
                key = (level, rev, flip, plan)
                if plan in T["CASES"]:
                    launches, p_bids, raw = both[key]
                    again, s_bids, old = early[key]
                    assert launches == again and all(
                        raw[k] == w for k, w in old.items()
                    )
                else:
                    launches, bids, raw = shifted[key]
                    p_bids, s_bids = bids[::2], bids[1::2]
                books = {int(v): bytes.fromhex(w) for v, w in raw.items()}
                hits = T["check_launch"](chart, at, books, launches, False, plan)
                assert len(p_bids) == len(s_bids) == (5 if level == 202 else 2)
                for payer, series in ((p, p_bids), (s, s_bids)):
                    for j, (k, prefix, sales) in enumerate(series, 5):
                        assert k == j
                        w = books[u]
                        slot = 3 + chart[u][1].index(payer)
                        m = prefix[0]
                        assert w[:m].count(slot) == k and w[m - 1] >= 3 and w[m] < 3
                        assert all(q >= 3 for q in w[w.rindex(slot, 0, m) : m])
                        page = books[x][: prefix[3]]
                        if local and payer == p:
                            stop = next(
                                i + 1
                                for i, q in enumerate(books[x])
                                if q == 5 and len(order(books[x][:i])) == 3 * k - 3
                            )
                            assert stop == len(page)
                            counts["local"] += 1
                        a, b = sales
                        assert a[1] == b[1]
                        target = 3 * k + 9
                        amount, paid, full, end = measure(a, chart, x, page, target, 0)
                        cheaper, control, lower, same = measure(
                            b, chart, x, page, target, 1
                        )
                        assert (
                            amount == cheaper + 1
                            and paid == control
                            and end == same
                            and full == lower + 1
                        )
                        assert (
                            a[1][str(x)][:2]
                            == f"{next(q for q in books[x][prefix[3] :] if q < 3):02x}"
                        )
                        if payer == p:
                            first_group = next(i for i, t in enumerate(w[m:]) if t >= 3)
                            assert first_group == amount - 8
                            for j in range(m, m + first_group):
                                v = chart[u][0][w[j]]
                                code = 3 + chart[v][1].index(u)
                                assert books[v].count(code) >= w.count(w[j], 0, j + 1)
                        reports[k, payer][plan] = (page, amount, paid, full, end, a[1])
                        counts["meter"] += 1
                for k in range(5, 10 if level == 202 else 7):
                    d = sum((k - h) % 2 == 0 for h in hits)
                    assert d in (0, 1)
                    for v in (p, s):
                        page, amount, _, full, _, _ = reports[k, v][plan]
                        issues = len(order(page))
                        receipts = len(page) - issues
                        if v == p:
                            assert (issues, receipts, amount, full) == (
                                3 * k - 3,
                                3 * k - 1 + d,
                                10 - d,
                                10 - d,
                            )
                        else:
                            assert (issues, receipts, amount, full) == (
                                3 * k - 1 + d,
                                3 * k,
                                9,
                                11 + d,
                            )
                for k in range(5, 9 if level == 202 else 6):
                    assert sum(reports[i, p][plan][1] for i in (k, k + 1)) == 20 - len(
                        hits
                    )
                    counts["pairs"] += 1
            for k in range(5, 10 if level == 202 else 7):
                primary, other = reports[k, p], reports[k, s]
                assert len(primary) == len(other) == 12
                assert (
                    len({m[2] for group in (primary, other) for m in group.values()})
                    == 1
                )
                assert all(m[5] == primary["-"][5] for m in primary.values())
                assert len({m[4] for m in other.values()}) == 2
                if k == 5 and not local:
                    assert primary["3"][0] == primary["-"][0] + bytes([5])
                    counts["ambiguous"] += 1
    assert counts == {"meter": 576, "pairs": 216, "local": 168, "ambiguous": 2}
    print("576 fixed-target prices plus controls, 216 pairs, 168 local primary stops.")
    print("On each reversed Level 202 patch one extra receipt defeats the local stop.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
