"""Verify the complete chart, every payment, and the priced local charge changes."""

from collections import Counter
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PI = HERE.parents[2]
PROFILE = runpy.run_path(str(HERE / "profile.py"))
FIELD = runpy.run_path(str(PI / "joint/collective_field/read.py"))
decode, price, signed = (FIELD[k] for k in ("read_books", "price", "signed"))


def terms(u, roster, q):
    charge = q[u // 2]
    row = roster[str(u)][0]
    values = [0]
    for v in row:
        values.append(signed(values[-1] + charge - q.get(v // 2, 0)))
    assert values[3] == 0
    return values[:3]


def chosen(row, guide, setting, roster, q):
    src = guide[0]
    source = q[src // 2]
    tip = guide[-1]
    branch = next(v for v in roster[str(tip)][0] if q.get(v // 2, 0) == setting)
    residents = set(guide) | set(roster[str(tip)][0])
    assert set(row["residents"]) == residents and row["grants"] == [src]
    cold = {int(u): price(rec, roster, int(u)) for u, rec in row["base"].items()}
    assert set(cold) == residents | {
        v for u in residents for v in roster[str(u)][0] if str(v) in roster
    }
    assert all(n == int(u in residents) for u, (n, h) in cold.items())
    stock = Counter(residents)
    stock[src] += 1
    hand = {u: h for u, (n, h) in cold.items()}
    path = [src]
    ledger = Counter({src: source})
    together = 0
    for k in range(len(row["frames"]) + 1):
        if k:
            local, paid = decode(row["frames"][k - 1], roster)
            ((u, v, tag),) = paid
            assert u == path[-1] and v in cold and paid[u, v, tag] == 1 and tag == 0
            assert local == {u: [("out", v, 0)], v: [("in", u, 0)]}
            assert u in residents and stock[u] == 2 and v == roster[str(u)][0][hand[u]]
            hand[u] = (hand[u] + 1) % 3
            stock[u] -= 1
            stock[v] += 1
            ledger[u] -= q[v // 2]
            ledger[v] += q[v // 2]
            path.append(v)
        v = path[-1]
        outside = v not in residents
        assert {j: n for j, n in stock.items() if n > 1} == ({} if outside else {v: 2})
        if outside:
            assert k == len(row["frames"])
        checked = row["panels"][str(k)]
        sites = {int(j) for j in checked}
        expected = residents if k in (len(guide) - 1, len(guide)) else set(path[-2:])
        assert sites == expected
        observed = {j: signed(n) for j, n in ledger.items() if signed(n)}
        assert signed(sum(observed.values())) == source
        for key, record in checked.items():
            j = int(key)
            n, h = price(record, roster, j)
            assert (n, h) == (stock[j], hand[j])
            offset = terms(j, roster, q)
            start, h0 = cold[j]
            assert signed(
                q[j // 2] * (n - start) + offset[h] - offset[h0]
            ) == observed.get(j, 0)
        if not outside and observed == ({v: source} if source else {}):
            if together == k - 1:
                together = k
        if k < len(guide):
            assert (
                v == guide[k]
                and not outside
                and observed == ({v: source} if source else {})
            )
        if k == len(guide):
            assert v == branch and not outside
            expected = {tip: signed(source - setting), branch: setting}
            assert observed == {j: n for j, n in expected.items() if n}
    assert len(path) > len(guide) + 1 and path[-1] not in residents
    return path, together


def main():
    data = FIELD["load"](HERE / "books.json.gz")
    graph, drains, q = PROFILE["study"]()
    assert (
        data["level"] == 4
        and data["placement"] == 1
        and data["drains"] == sorted(drains)
    )
    guides = [PROFILE["longest"](graph, q, s) for s in (-1, 0, 1)]
    assert guides == data["guides"] and [len(p) - 1 for p in guides] == [8, 8, 11]
    results = []
    for priority, rows in enumerate(data["runs"]):
        roster = {}
        for h, vs in graph.items():
            for lane in (0, 1):
                sides = [2 * v + 1 - lane for v in vs]
                payers = sorted(
                    (v for v in sides if v // 2 not in drains), reverse=bool(priority)
                )
                roster[str(2 * h + lane)] = [sides, payers]
        result = {}
        assert len(rows) == 9
        for s, g in zip((-1, 0, 1), guides, strict=True):
            prefix = None
            for setting in (-1, 0, 1):
                row = rows[f"{s}/{setting}"]
                path, together = chosen(row, g, setting, roster, q)
                if prefix is None:
                    prefix = row["frames"][: len(g) - 1]
                assert prefix == row["frames"][: len(g) - 1]
                result[s, setting] = (path, together)
        results.append(result)
    assert len(results) == 2 and results[0] == results[1]
    got = results[0]
    negative, ncount = got[-1, -1]
    assert ncount == 18 and negative[ncount] == negative[0]
    assert negative[0] not in negative[1:ncount]
    positive, pcount = got[1, 1]
    assert pcount == 14 and positive[pcount] == 5790
    for s, g in zip((-1, 0, 1), guides, strict=True):
        print(
            f"Source {g[0]}, coefficient {s:+}: full inventory and mobile work follow {len(g) - 1} distinct contacts to {g[-1]}."
        )
        assert all(got[s, t][1] == len(g) - 1 for t in (-1, 0, 1) if t != s)
    print(
        "The − track returns to its source after 18 matching payments. The + track carries the full sign through 14."
    )
    print(
        "Both held tip departures select the measured recipient coefficient and leave the predicted signed wake. 18 native flights and all priced cuts passed."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
