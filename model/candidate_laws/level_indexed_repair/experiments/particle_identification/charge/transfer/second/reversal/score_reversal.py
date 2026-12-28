"""Compare blinded task-price readings to signed flow on every scientific contact."""

from collections import Counter
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
old = runpy.run_path(str(HERE.parent / "echo" / "score_echo.py"))
load, visible, contacts, working = (
    old[k] for k in ("load", "visible", "contacts", "working")
)
meter = runpy.run_path(str(HERE.parents[1] / "check.py"))
panel, sparse, calibrate = (meter[k] for k in ("panel", "sparse", "calibrate"))


def layout(rig, q):
    s, u, t, b, w, z, p, r, y, end = rig["group"]
    j, h, k, x, n, path = (
        rig[name] for name in ("join", "helper", "turn", "outside", "neutral", "path")
    )
    assert set(contacts(s)) == {h, j, u} and set(contacts(w)) == {j, b, end}
    assert set(contacts(u)) == {s, t, x} and set(contacts(h)) == {s, n, path[0]}
    assert set(contacts(j)) == {s, k, w}
    assert q[s] == q[w] and q[t] == q[path[0]] == 3 - q[s] and h not in q and n not in q
    assert contacts(s)[(contacts(s).index(h) + 1) % 3] == j
    assert contacts(h)[(contacts(h).index(n) + 1) % 3] == path[0]
    forbidden = (set(rig["group"]) | {j, h, k, x, n}) - {end}
    assert (
        len(path) == len(set(path)) == 8
        and path[-1] == end
        and set(path).isdisjoint(forbidden)
    )
    assert all(working(v) for v in (*rig["group"], j, h, k, x, n, *path))
    assert all(v in contacts(a) for a, v in zip(path, path[1:]))
    ball = {end}
    for _ in range(7):
        assert path[0] not in ball
        ball |= {
            v for a in ball for v in contacts(a) if v not in forbidden and working(v)
        }
    assert path[0] in ball


def inspect(case, roster, rig, setting, q, offsets):
    s, u, t, b, w, z, p, r, y, end = rig["group"]
    j, h, k, n, path = (
        rig[name] for name in ("join", "helper", "turn", "neutral", "path")
    )
    residents = {s, u, b, w, z, p, r, y, k, *path}
    assert case["residents"] == sorted(residents)
    grants = [s, s if setting == "double" else h] + [u] * 4
    assert case["grants"] == grants
    first = {
        s: j if setting == "turned" else h,
        u: s,
        t: b,
        b: t,
        w: j,
        z: p,
        p: r,
        r: y,
        y: b,
        j: s,
        h: n,
        k: j,
        end: w,
        **dict(zip(path, path[1:])),
    }
    traffic, credits, debits = Counter(), Counter(), Counter()
    cold = panel(case["cold"], roster, traffic, credits)
    assert set(cold) == {s, u, t, b, w, h}
    for v, (balance, door) in cold.items():
        assert balance == int(v in residents) and contacts(v)[door] == first[v]
    stock = Counter(residents)
    stock.update(grants)
    charge = Counter({v: count * q.get(v, 0) for v, count in Counter(grants).items()})
    answer = {}
    trace = []
    for idx, cut in enumerate(case["cuts"]):
        issued, got = Counter(), Counter()
        stamp = {}
        for name, raw in cut.items():
            v = int(name)
            doors, payers = roster[name]
            for word in bytes.fromhex(raw):
                assert word < 6
                if word < 3:
                    start = doors.index(first[v]) if v in first else 0
                    assert word == (start + debits[v]) % 3
                    debits[v] += 1
                    dest = doors[word]
                    issued[v, dest] += 1
                    stamp[v, dest] = (credits[v], credits[v] + debits[v])
                else:
                    got[payers[word - 3], v] += 1
                    credits[v] += 1
        assert issued and issued == got
        (lane,) = {a % 2 for a, v in issued}
        assert Counter(a for a, v in issued.elements()) == {
            a: min(3, num - 1) for a, num in stock.items() if a % 2 == lane and num > 1
        }
        for (a, v), count in issued.items():
            stock[a] -= count
            stock[v] += count
            charge[a] -= count * q.get(v, 0)
            charge[v] += count * q.get(v, 0)
        assert sum(stock.values()) == len(residents) + 6 and min(stock.values()) >= 0
        traffic.update(issued)
        if answer:
            ((a, v),) = issued
            assert issued[a, v] == 1
            trace.append((a, v, *stamp[a, v]))
        elif credits[w] == 1:
            measured = panel(case["first"], roster, traffic, credits)
            assert set(measured) == set(cold)
            inventory = {}
            for v, (balance, door) in measured.items():
                old_balance, old_door = cold[v]
                value = offsets.get(v, (0, 0, 0))
                inventory[v] = (
                    q.get(v, 0) * (balance - old_balance)
                    + value[door]
                    - value[old_door]
                )
                assert stock[v] == balance and (old_door + debits[v]) % 3 == door
            expected = {w: q[s]}
            if setting == "double":
                expected[s] = q[s]
            assert sparse(inventory) == sparse(charge) == expected
            assert {v for v, count in stock.items() if count > 1} == {w} and stock[
                w
            ] == 2
            answer = dict(
                costs=measured,
                w_panel=case["first"][str(w)],
                tickets=traffic.copy(),
                stock=stock.copy(),
                suffix=case["cuts"][idx + 1 :],
                source_hand=cold[s][1],
                sum=sum(inventory.values()) % 3,
            )
    expected_path = (
        [w, j, s, h, *path, w] if setting == "split" else [w, j, s, j, k, j, w]
    )
    assert [(a, v) for a, v, _, _ in trace] == list(
        zip(expected_path, expected_path[1:])
    )
    assert trace[2][2:] == (3, 8 if setting == "double" else 7)
    assert credits[w] == 2 and debits[w] == 1 and stock[w] == 2
    assert all(count <= 1 for v, count in stock.items() if v != w)
    assert charge[w] % 3 == 2 * q[s] % 3
    reply = end if setting == "split" else j
    assert visible(case["cuts"], w, roster) == [("in", b), ("out", j), ("in", reply)]
    assert answer["sum"] == (2 if setting == "double" else 1) * q[s] % 3
    return answer


def main():
    data = load(HERE / "books.json.gz")
    q, offsets = calibrate(load(HERE.parents[2] / "books.json.gz"))
    assert len(data["rigs"]) == 6 and len(data["cases"]) == 36
    signs = Counter()
    for i, rig in enumerate(data["rigs"]):
        layout(rig, q)
        s, _, _, _, w, *_ = rig["group"]
        h = rig["helper"]
        signs[q[s]] += 1
        for p, roster in enumerate(data["rosters"]):
            for name, (doors, payers) in roster.items():
                assert tuple(doors) == contacts(int(name))
                assert payers == sorted(
                    (v for v in doors if working(v)), reverse=bool(p)
                )
            split, double, turned = [
                inspect(
                    data["cases"][f"{i}/{p}/{setting}"],
                    roster,
                    rig,
                    setting,
                    q,
                    offsets,
                )
                for setting in ("split", "double", "turned")
            ]
            assert split["w_panel"] == double["w_panel"] == turned["w_panel"]
            assert split["sum"] == turned["sum"] == -double["sum"] % 3
            assert (
                turned["costs"] == double["costs"]
                and turned["stock"] == double["stock"]
            )
            # Before W's first receipt the sole difference in directed totals
            # is one extra S -> H in double. This compensates exactly for
            # the different grant locations and S's one-door initial shift.
            assert double["tickets"] == turned["tickets"] + Counter({(s, h): 1})
            assert (double["source_hand"] + 1) % 3 == turned["source_hand"]
            assert (
                offsets[s][turned["source_hand"]] - offsets[s][double["source_hand"]]
            ) % 3 == q[s]
            assert double["suffix"] == turned["suffix"]
            assert split["source_hand"] == double["source_hand"]
    assert signs == {1: 3, 2: 3}
    print(
        "36 exposures. Independent signed price inventory and paired flux agree at W credit one."
    )
    print(
        "W identifies the original opposite increments. A signed guide control reproduces the opposing reply."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
