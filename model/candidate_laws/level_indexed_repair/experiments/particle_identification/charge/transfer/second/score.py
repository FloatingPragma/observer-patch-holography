"""Reconstruct every local signed change in two ways from the paired books."""

from collections import Counter, defaultdict
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from check import book, calibrate, panel, sparse  # noqa: E402

Q, OFFSETS = calibrate(book(HERE.parents[1] / "books.json.gz"))


def read(row, roster, group, setting):
    s, u, t, b, w, z, p, r, y, end = group
    traffic, credits = Counter(), Counter()
    cold = panel(row["cold"], roster, traffic, credits)
    residents = {s, u, b, w, z, p, r, y}
    residents -= {"gap": {p}, "catch": {w}}.get(setting, set())
    stock = Counter(residents)
    assert set(cold) == set(group[:-1])
    assert all(cold[j][0] == stock[j] for j in cold)
    turned = setting in ("turn", "four")
    for j, v in (
        (s, u),
        (u, s),
        (t, b),
        (b, t),
        (w, end),
        (z, p),
        (p, r),
        (r, y),
        (y, b),
    ):
        ready = (cold[j][1] - int(j == s or (j == u and turned))) % 3
        assert roster[str(j)][0][ready] == v
    grants = {
        "blank": [],
        "source": [s],
        "pump": [u] * 4,
        "one": [t],
        "two": [t, t],
        "five": [u] * 5,
        "four": [u] * 4,
    }.get(setting, [s] + [u] * 4)
    assert row["grants"] == grants
    stock.update(grants)
    signed = Counter({v: n * Q.get(v, 0) for v, n in Counter(grants).items()})
    initial = sum(signed.values()) % 3
    books = defaultdict(list)
    events = []

    def snapshot(rows):
        prices = panel(rows, roster, traffic, credits)
        assert prices.keys() == cold.keys()
        local = {}
        for j, (count, side) in prices.items():
            n, h = cold[j]
            assert count == stock[j] and side == (h + sum(a < 3 for a in books[j])) % 3
            offsets = OFFSETS.get(j, (0, 0, 0))
            local[j] = Q.get(j, 0) * (count - n) + offsets[side] - offsets[h]
        assert sparse(local) == sparse(signed)
        assert sum(signed.values()) % 3 == initial
        return sparse(local), {j: n - 1 for j, n in stock.items() if n > 1}

    cuts = [snapshot(row["admission"])]
    for cut in row["cuts"]:
        sent, got = Counter(), Counter()
        for name, raw in cut["entries"].items():
            j = int(name)
            doors, payers = roster[name]
            for k in bytes.fromhex(raw):
                assert k < 6
                if k < 3:
                    v = doors[k]
                    assert k == (cold[j][1] + sum(a < 3 for a in books[j])) % 3
                    sent[j, v] += 1
                else:
                    got[payers[k - 3], j] += 1
                    credits[j] += 1
                books[j].append(k)
        assert sent and got == sent
        assert all(n == 1 and stock[j] > 1 for (j, v), n in sent.items())
        for j, v in sent:
            stock[j] -= 1
            stock[v] += 1
            signed[j] -= Q.get(v, 0)
            signed[v] += Q.get(v, 0)
            events.append((j, v, credits[j], credits[v]))
        assert min(stock.values()) >= 0
        traffic.update(sent)
        cuts.append(snapshot(cut["panel"]))
    assert not cuts[-1][1]
    return cuts, events, books


def test(trials, group):
    s, u, t, b, w, z, p, r, y, end = group
    q = Q[s]
    assert Q[t] == 3 - q and Q[w] == q and set(group) & Q.keys() == {s, t, w}

    def only(j, free=None):
        return {j: q}, ({free: 1} if free is not None else {})

    chain = [
        (t, b, 2, 1),
        (b, t, 1, 3),
        (t, z, 3, 1),
        (z, p, 1, 1),
        (p, r, 1, 1),
        (r, y, 1, 1),
        (y, b, 1, 2),
        (b, w, 2, 1),
        (w, end, 1, 1),
    ]
    expected = [
        only(t, t),
        only(t, b),
        *[only(b, j) for j in (t, z, p, r, y, b)],
        only(w, w),
        only(w),
    ]
    cuts, events, records = trials["full"]
    assert cuts[0] == ({s: q}, {s: 1, u: 4})
    assert len(events) == 17 and events[-10:] == [(u, t, 1, 2)] + chain
    assert cuts[-10:] == expected
    for arm, change in (
        ("turn", {s: -q, u: q}),
        ("five", {s: -q}),
        ("four", {s: q, u: q}),
    ):
        other, steps, pages = trials[arm]
        # In the five-unit neutral arm S can still spend at T's second
        # receipt. S and T issue in the same service. Compare local books.
        assert [e for e in steps if e[0] != s][-10:] == [(u, t, 0, 2)] + chain
        assert all(pages[j] == records[j] for j in group[2:])
        forecast = [(sparse(local | change), work.copy()) for local, work in expected]
        if arm == "five":
            forecast[0][1][s] = 1
        assert other[-10:] == forecast
    gap, steps, _ = trials["gap"]
    assert (
        steps == events[:-5] and gap[:-1] == cuts[: len(gap) - 1] and gap[-1] == only(b)
    )
    catch, steps, _ = trials["catch"]
    assert steps == events[:-1] and catch[:-1] == cuts[:-2] and catch[-1] == only(w)
    direct, steps, pages = trials["two"]
    assert direct == expected
    assert [(j, v) for j, v, _, _ in steps] == [(j, v) for j, v, _, _ in chain]
    assert all(pages[j] == records[j] for j in group[3:])
    assert trials["blank"][0] == [({}, {})]
    assert trials["one"][0] == [({t: 3 - q}, {})]
    assert trials["source"][0][-1] == only(s)
    assert trials["pump"][0][-1] == (sparse({s: -q, u: -q, t: -q}), {})
    for arm in ("one", "source", "pump", "blank"):
        assert not trials[arm][2][w]
    return q


def late_price(s, u, case):
    return next(
        grants
        for grants, k, ordinal, cu, v, slot, cv in case["cuts"][-1]["panel"][str(s)]
        if v == u
    )


def main():
    data = book(HERE / "books.json.gz")
    more = book(HERE / "neutral.json.gz")
    assert data["guides"] == more["guides"] and len(data["guides"]) == 6
    assert len(set(group[0] for group in data["guides"])) == 6
    assert len(data["cases"]) == 108 and len(more["cases"]) == 24
    signs = Counter()
    for i, group in enumerate(data["guides"]):
        for k in range(2):
            prefix = f"{i}/{k}/"
            trials = {
                name.split("/")[-1]: read(
                    row, source["rosters"][k], group, name.split("/")[-1]
                )
                for source in (data, more)
                for name, row in source["cases"].items()
                if name.startswith(prefix)
            }
            signs[test(trials, group)] += 1
            s, u = group[:2]
            full = data["cases"][prefix + "full"]
            five = more["cases"][prefix + "five"]
            assert (late_price(s, u, full), late_price(s, u, five)) == (3, 1)
            for j in group[:-1]:

                def price_series(row):
                    return [
                        (cost, door)
                        for cost, door, *_ in row["cuts"][-1]["panel"][str(j)]
                    ]

                assert (price_series(full) == price_series(five)) == (j != s)
    assert signs == {1: 6, 2: 6}
    print(
        "132 exposures. Six guides, both priorities. Sign and task at T credit 2 and W credit 1."
    )
    print(
        "Unchanged downstream books from signed and neutral inputs. Gap strands the sign at B."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
