"""Locate the entire full-minus-vacant difference at named local events."""

from collections import Counter
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
TRANSFER = HERE.parents[1] / "charge/transfer"
sys.path.insert(0, str(TRANSFER))
from check import book, calibrate, panel  # noqa: E402

Q, OFFSET = calibrate(book(TRANSFER.parent / "books.json.gz"))


def read(case, roster, group, rest):
    s, u, t, b, w, z, p, r, y, end = group
    (x,) = set(roster[str(u)][0]) - {s, t}
    traffic, credit, stock, ledger = Counter(), Counter(), Counter(), Counter()
    cold = panel(case["cold"], roster, traffic, credit)
    residents = {u, b, w, z, p, r, y} | ({s} if rest else set())
    assert {a: n for a, (n, _) in cold.items() if n} == dict.fromkeys(residents, 1)
    stock.update(residents)
    stock.update(case["grants"])
    for a, n in stock.items():
        ledger[a] = n * Q.get(a, 0)
    initial_side = {a: h for a, (_, h) in cold.items()}
    local = []
    source_dates = []

    def snapshot(rows):
        assay = panel(rows, roster, traffic, credit)
        assert cold.keys() == assay.keys()
        for a, (n, side) in assay.items():
            assert n == stock[a]
            rot = OFFSET.get(a, (0, 0, 0))
            assert (
                Q.get(a, 0) * n + rot[side] - rot[initial_side[a]] - ledger[a]
            ) % 3 == 0
        assert all(n == 0 for a, n in stock.items() if a not in assay)
        assert all(q % 3 == 0 for a, q in ledger.items() if a not in assay)
        return stock.copy(), ledger.copy(), assay, rows[str(u)]

    snap = snapshot(case["admission"])
    out = {
        "cold": (
            Counter(residents),
            Counter({a: Q.get(a, 0) for a in residents}),
            cold,
            case["cold"][str(u)],
        )
    }
    for cut in case["cuts"]:
        sent, got = Counter(), Counter()
        for key, word in cut["entries"].items():
            a = int(key)
            doors, payers = roster[key]
            for v in bytes.fromhex(word):
                if v < 3:
                    target = doors[v]
                    sent[a, target] += 1
                    if (a, target) == (s, u):
                        source_dates.append(credit[s])
                    if a == u:
                        local.append(("out", target))
                else:
                    assert 3 <= v < 6
                    sender = payers[v - 3]
                    got[sender, a] += 1
                    credit[a] += 1
                    if a == u:
                        local.append(("in", sender))
        assert sent == got
        for (a, v), n in sent.items():
            stock[a] -= n
            stock[v] += n
            ledger[a] -= n * Q.get(v, 0)
            ledger[v] += n * Q.get(v, 0)
        traffic.update(sent)
        snap = snapshot(cut["panel"])
        if credit[u] == 2 and "two" not in out:
            assert {v for d, v in local if d == "in"} == {s, x}
            assert traffic[s, u] == traffic[x, u] == 1
            out["two"] = snap
            out["history"] = local.copy()
        if sent[u, t] and traffic[u, t] == 1:
            out["task"] = snap
    out["sourceDates"] = source_dates
    out["end"] = snap
    return out


def diff(full, empty):
    n, q = full[:2]
    a, b = empty[:2]
    return (
        {k: n[k] - a[k] for k in n.keys() | a.keys() if n[k] != a[k]},
        {k: (q[k] - b[k]) % 3 for k in q.keys() | b.keys() if (q[k] - b[k]) % 3},
    )


def predict_end(s, vacant, roster):
    """Add the resident only to the vacant run's terminal task readings."""
    tasks = vacant["end"][2].copy()
    signed = Counter({s: Q[s]})
    current = s
    path = [s]
    seen = set()
    while True:
        key = current, tuple(tasks.values())
        assert key not in seen
        seen.add(key)
        units, door = tasks[current]
        assert units in (0, 1)
        if not units:
            tasks[current] = (1, door)
            break
        dest = roster[str(current)][0][door]
        tasks[current] = (1, (door + 1) % 3)
        signed[current] -= Q.get(dest, 0)
        signed[dest] += Q.get(dest, 0)
        current = dest
        path.append(dest)
    return path, tasks, {v: n % 3 for v, n in signed.items() if n % 3}


def main():
    archive = book(HERE / "books.json.gz")
    assert len(archive["guides"]) == 6 and len(archive["cases"]) == 60
    for i, group in enumerate(archive["guides"]):
        s, u, t, *_ = group
        for order, roster in enumerate(archive["rosters"]):
            (x,) = set(roster[str(u)][0]) - {s, t}
            for mode in (
                ("sham", "both", "no-S", "no-X", "less-S")
                if i == 0
                else ("sham", "both")
            ):
                rows = [
                    archive["cases"][f"{i}/{order}/{rest}/{mode}"] for rest in (0, 1)
                ]
                a, d = {
                    "sham": (0, 0),
                    "both": (3, 3),
                    "no-S": (0, 3),
                    "no-X": (3, 0),
                    "less-S": (2, 3),
                }[mode]
                assert all(row["grants"] == [s] * a + [x] * d for row in rows)
                assert all(
                    str(group[4]) not in cut["entries"]
                    for row in rows
                    for cut in row["cuts"]
                )
                empty = read(rows[0], roster, group, 0)
                path, tasks, signed = predict_end(s, empty, roster)
                full = read(rows[1], roster, group, 1)
                assert tasks == full["end"][2]
                assert diff(full["end"], empty["end"]) == ({path[-1]: 1}, signed)
                assert path[-1] == s or signed != {path[-1]: Q[s]}
                assert diff(full["cold"], empty["cold"]) == ({s: 1}, {s: Q[s]})
                if mode == "both":
                    assert Q.get(u, 0) == Q.get(x, 0) == 0
                    assert full["sourceDates"] == [0] and empty["sourceDates"] == [1]
                    assert diff(full["two"], empty["two"]) == ({u: 1}, {u: Q[s]})
                    assert [p for d, p in full["history"] if d == "out"] == []
                    assert empty["history"] == [("in", x), ("out", s), ("in", s)]
                    assert [event[4] for event in full["two"][3] if event[0] == 0] == [
                        s,
                        t,
                    ]
                    assert [event[4] for event in empty["two"][3] if event[0] == 0] == [
                        t
                    ]
                    assert diff(full["task"], empty["task"]) == ({s: 1}, {s: Q[s]})
                    delta = diff(full["end"], empty["end"])
                    assert list(delta[0].values()) == [1] and set(delta[1]) != set(
                        delta[0]
                    )
                    if order == 0:
                        print(
                            i,
                            "resident",
                            s,
                            "U at credit two",
                            u,
                            "closing holding",
                            delta[0],
                        )
                else:
                    assert ("two" in empty, "two" in full) == (False, mode == "less-S")
    print("All 60 paid preparations and both endpoint receipts checked.")
    print("All 30 terminal task panels and sign differences recovered from vacant controls.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
