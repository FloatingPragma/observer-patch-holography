"""Recover the return currents, work and restoration from bilateral tickets."""

from collections import Counter
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PACKET = run_path(str(HERE.parents[2] / "read.py"))
load, payment = PACKET["load"], PACKET["payment"]
X, Y, Z, W, L, R = 33360896, 32674305, 32676864, 32674310, 32674307, 32674309


def purchase(attempts, chart):
    assert [status for status, _ in attempts] in ([0], [8, 0])
    assert all(not ticket for _, ticket in attempts[:-1])
    ticket = attempts[-1][1]
    assert all(all(b < 6 for b in bytes.fromhex(v)) for v in ticket.values())
    return len(attempts) - 1, payment(ticket, chart)


def panel(offers, owners, chart):
    view = {}
    for u, bids in zip(owners, offers, strict=True):
        price, (payer, _, hand) = purchase(bids, chart)
        assert u == payer
        view[u] = (2 - price, hand)
    return view


def transferred_meter(chart, q, offsets):
    # Demonstrate sharpness of the bound on the four neighboring gains.
    bank = run_path(str(HERE.parent / "read.py"))
    lab = bank["LAB"]
    static = load(lab["STATIC"] / "books.json.gz")
    sites = static["sites"]
    routes, _, _ = lab["RING"]["read_records"](static, lab["RING"]["MOUNTS"])
    shots = bank["calibration"](routes, sites, static["chart"])
    outer = [v for c in (L, R) for v in chart[str(c)][0] if v != W]
    possible = [[n for n in range(-14, 15) if n % 3 == q.get(v, 0)] for v in outer]
    assert sum(map(min, possible)) == -51 and sum(map(max, possible)) == 51
    for k in (-1, 1):
        # Two of the four buyers are also terminals in the original bank.
        far = {
            32674328: 15 * k,
            32676868: 12 * k,
            33360898: 14 if k == 1 else -13,
            32674332: 13 if k == 1 else -14,
        }
        terms = [list(pair) for pair in bank["BANKS"][k]]
        for v in set(outer) & set(sites[12:]):
            i, j = divmod(sites[12:].index(v), 2)
            terms[i][1 - j] += terms[i][j] - far[v]
            terms[i][j] = far[v]
        gain, _, _ = bank["accounts"](sites, static["chart"], q, offsets, terms, shots)
        assert (gain[X], gain[Y], gain[Z], gain[W]) == (1, 3 * k, -1, 9 * k)
        assert gain[L] + gain[R] == 24 * k
        gain.update(far)
        # This common exterior neighbor of two buyers can take a free gain.
        shared = 32674335
        assert shared in chart["32674328"][0] and shared in chart["32674332"][0]
        gain[shared] = q.get(shared, 0)
        for d in outer:
            doors = chart[str(d)][0]
            (missing,) = (v for v in doors if v not in gain)
            gain[missing] = 3 * gain[d] - sum(gain[v] for v in doors if v != missing)
        assert set(far) == set(outer) and sum(far.values()) == 54 * k
        assert max(map(abs, far.values())) == 15
        assert all(n % 3 == q.get(v, 0) for v, n in gain.items())
        for u in [*sites[:12], L, R, *outer]:
            doors = (static["chart"] if u in sites[:12] else chart)[str(u)][0]
            assert 3 * gain[u] == sum(gain[v] for v in doors)


def read():
    charge = PACKET["OLD"]["CHARGE"]
    q, offsets = run_path(str(charge / "read.py"))["calibrate"](
        load(charge / "books.json.gz")
    )
    data = load(HERE / "books.json.gz")
    chart, cases = data["chart"], data["cases"]
    assert [q.get(u, 0) for u in (X, Z, Y, W, L, R)] == [1, 2, 0, 0, 0, 0]
    assert {d: q.get(d, 0) for d in chart[str(R)][0]} == {
        33360898: 2,
        32674332: 1,
        W: 0,
    }
    assert all(q.get(d, 0) == 0 for d in chart[str(L)][0])
    for u in (X, Z, Y, W, L, R, *chart[str(L)][0], *chart[str(R)][0]):
        doors, b = chart[str(u)][0], offsets.get(u, (0, 0, 0))
        assert all(
            (b[(i + 1) % 3] - b[i] - q.get(u, 0) + q.get(v, 0)) % 3 == 0
            for i, v in enumerate(doors)
        )

    def charge_at(u, view):
        n, h = view[u]
        return (n * q.get(u, 0) + offsets.get(u, (0, 0, 0))[h]) % 3

    prices = {}
    total_grants = total_sales = 0
    for c in (L, R):
        for d in (v for v in chart[str(c)][0] if v != W):
            owners = (c, d)
            for target in (0, 1):
                matched = []
                for source, path in (
                    ("blank", []),
                    ("X", [X, Y, W, c]),
                    ("Z", [Z, Y, W, c]),
                    ("Y", [Y, W, c]),
                    ("local", [c]),
                ):
                    a = cases[f"{c}/{d}/{source}/{target}"]
                    assert a["launch"] == path[:1] and a["reference"] == [d] * target
                    legs = [payment(t, chart)[:2] for t in a["trail"]]
                    assert legs == list(zip(path, path[1:]))
                    assert all(q.get(v, 0) == 0 for _, v in legs)
                    if source in ("X", "Z", "Y"):
                        matched.append(
                            (
                                a["trail"][-1],
                                a["opening"],
                                a["sales"],
                                a["echo"],
                                a["final"],
                            )
                        )

                    before = panel(a["opening"], owners, chart)
                    echo = panel(a["echo"], owners, chart)
                    closed = panel(a["final"], owners, chart)
                    entering = int(bool(path))
                    assert before[c][0] == 1 + entering and before[d][0] == 1 + target
                    assert all(closed[u] == (1, before[u][1]) for u in owners)
                    stock = {u: before[u][0] for u in owners}
                    hand = {u: before[u][1] for u in owners}
                    external = Counter()
                    spend = 0
                    for n, (active, bids) in enumerate(
                        zip((c, d, d, d, c, c), a["sales"], strict=True)
                    ):
                        price, (u, v, slot) = purchase(bids, chart)
                        assert (
                            u == active
                            and slot == hand[u]
                            and price == max(0, 2 - stock[u])
                        )
                        assert n >= 2 or v == owners[1 - n]
                        stock[u] += price - 1
                        hand[u] = (hand[u] + 1) % 3
                        if v in owners:
                            stock[v] += 1
                        else:
                            external[u, v] += 1
                        spend += price
                        if n == 1:
                            assert all(echo[h] == (stock[h], hand[h]) for h in owners)
                            assert (
                                charge_at(d, echo) - charge_at(d, before)
                            ) % 3 == q.get(d, 0)
                            assert (
                                charge_at(c, echo) - charge_at(c, before)
                            ) % 3 == -q.get(d, 0) % 3
                    assert all(closed[u] == (stock[u], hand[u]) for u in owners)
                    assert external == Counter(
                        (u, v)
                        for u in owners
                        for v in chart[str(u)][0]
                        if v not in owners
                    )
                    assert external.total() == 4 and spend == 4 - entering - target
                    prices[c, d, source, target] = spend
                    total_grants += spend
                    total_sales += len(a["sales"])
                assert matched[0] == matched[1] == matched[2]
    assert (
        len(prices) == len(cases) == 40 and total_sales == 240 and total_grants == 108
    )
    for c, d, source, _ in prices:
        assert (
            prices[c, d, source, 1]
            - prices[c, d, source, 0]
            - prices[c, d, "blank", 1]
            + prices[c, d, "blank", 0]
        ) == 0
    transferred_meter(chart, q, offsets)
    return prices


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    read()
    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["rows"] == ["OW-01"] and all(
        (HERE / p["evidence"]).is_file() for p in deck["frames"]
    )
    print("40 preparations, 240 paid closing jobs and 108 grants after refusals.")
    print(
        "Both doors and stocks restored. Closed work [neither, source, reference, both] = [4,3,3,2]."
    )
    print(
        "Signed currents on the reciprocal tickets at R: (−1,0) or (+1,0); both L controls: (0,0)."
    )
    print(
        "Transferred real meter: four neighbor gains sum to 54k; peak 15 admits either neighboring lift."
    )
