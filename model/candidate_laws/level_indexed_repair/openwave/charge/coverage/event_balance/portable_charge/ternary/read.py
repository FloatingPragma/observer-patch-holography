"""Read a modulo-three sum from fresh paid probes on each native program."""

import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SURVEY = run_path(str(HERE.parent / "read.py"))
read_books, unpack = SURVEY["read_books"], SURVEY["unpack"]
MOUNTS = (19, 16, 15)
PROGRAMS = {
    "blank": (),
    "standard-a": (28,),
    "standard-b": (29,),
    "dark-a": (14,),
    "dark-b": (15,),
    "0": (0,),
    "1": (1,),
    "00": (0, 0),
    "11": (1, 1),
    "01": (0, 1),
    "10": (1, 0),
    "000": (0, 0, 0),
    "111": (1, 1, 1),
}


def load_books(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def reading_of_paid_probes(panel, roster):
    """Blind read of separately enrolled workers, before source records are opened."""
    assert set(map(int, panel)) == set(roster)
    doors = {}
    for name, (_, raw) in panel.items():
        u = int(name)
        books = unpack(raw)
        assert len(books[u]) == 1
        word = books[u][0]
        k = word % 8
        assert k < 3
        payee = roster[u][0][k]
        if payee == 40:
            assert set(books) == {u}
        else:
            incoming = roster[payee][1].index(u) + 3
            assert books[payee] == bytes([word - k + incoming])
            assert set(books) == {u, payee}
        doors[u] = k
    return doors


def credits(bits):
    return sum(x % 8 >= 3 for x in bits)


def cuts():
    """Yield verified fixed local sides, working stocks and cumulative outlet counts per arm."""
    parent = load_books(HERE.parent / "receipts.json.gz")
    held = load_books(HERE / "receipts.json.gz")
    assert set(map(int, held)) == set(MOUNTS)
    for m in MOUNTS:
        setup = parent[str(m)]
        roster = {int(u): p for u, p in setup["roster"].items()}
        cold = unpack(setup["cold"])
        initial, stocks, _, _, _ = read_books(
            cold, roster, dict.fromkeys(roster, None), dict.fromkeys(roster, 4), {}
        )
        programs = held[str(m)]
        assert set(programs) == set(PROGRAMS)
        before = reading_of_paid_probes(programs["blank"]["probes"], roster)
        assert before == initial and set(stocks.values()) == {1}
        for name, row in programs.items():
            after = reading_of_paid_probes(row["probes"], roster)
            hands, amounts = before, stocks
            dates = {u: credits(bits) for u, bits in cold.items()}
            exits = {u: 0 for u, (out, _) in roster.items() if 40 in out}
            source_log = row["sources"]
            assert [x["worker"] for x in source_log] == list(PROGRAMS[name])
            for source in source_log:
                u = source["worker"]
                tapes = unpack(source["words"])
                start = dates[u]
                hands, amounts, new_exits, _, _ = read_books(
                    tapes, roster, hands, amounts, {u: 1}
                )
                for v, bits in tapes.items():
                    dates[v] += credits(bits)
                assert source["sourceCredits"] == [start, dates[u]]
                assert amounts == stocks and sum(new_exits.values()) == 1
                for v, n in new_exits.items():
                    exits[v] += n
            assert hands == after
            assert all(value[0] == dates[int(u)] for u, value in row["probes"].items())
            yield {
                "collector": m,
                "program": name,
                "sources": PROGRAMS[name],
                "roster": roster,
                "before": before,
                "after": after,
                "stocks": stocks,
                "exits": exits,
            }


def kernel(matrix):
    """One basis of the nullspace of a 20-home matrix over F3."""
    rows = [row.copy() for row in matrix]
    pivots = []
    for column in range(20):
        n = len(pivots)
        i = next((i for i in range(n, len(rows)) if rows[i][column] % 3), None)
        if i is None:
            continue
        rows[i], rows[n] = rows[n], rows[i]
        inv = pow(rows[n][column], -1, 3)
        rows[n] = [x * inv % 3 for x in rows[n]]
        for i, row in enumerate(rows):
            if i != n:
                rows[i] = [
                    (x - row[column] * y) % 3 for x, y in zip(row, rows[n], strict=True)
                ]
        pivots.append(column)
    return [
        [
            int(i == free) if i not in pivots else -rows[pivots.index(i)][free] % 3
            for i in range(20)
        ]
        for free in range(20)
        if free not in pivots
    ]


def calibrations():
    parent = load_books(HERE.parent / "receipts.json.gz")
    full = {}
    for m in MOUNTS:
        row = parent[str(m)]
        for name, raw in row["turns"].items():
            u = int(name)
            bits = unpack(raw)
            near = row["roster"][name][0]
            sides = [x % 8 for x in bits[u]]
            assert sorted(sides) == [0, 1, 2] and 40 not in near and u not in full
            assert set(bits) == {u, *near}
            for x in bits[u]:
                k = x % 8
                v = near[k]
                j = row["roster"][str(v)][1].index(u) + 3
                assert bits[v] == bytes([x - k + j])
            full[u] = tuple(near)
    assert set(full) == set(range(40))
    adj = {}
    for i in range(20):
        even, odd = full[2 * i], full[2 * i + 1]
        assert all(v % 2 for v in even) and set(odd) == {v ^ 1 for v in even}
        adj[i] = {v // 2 for v in even}
    rows = [[int(j in adj[i]) for j in range(20)] for i in range(20)]
    assert len(kernel(rows)) == 5
    basis = kernel(rows + [[int(j == m) for j in range(20)] for m in MOUNTS])
    assert len(basis) == 2
    vectors = [
        tuple((a * x + b * y) % 3 for x, y in zip(*basis, strict=True))
        for a in range(3)
        for b in range(3)
    ]
    assert len(set(vectors)) == 9
    assert all(v[0] == v[14] for v in vectors)
    assert all(
        all(sum(v[j] for j in neighbours) % 3 == 0 for neighbours in adj.values())
        for v in vectors
    )
    # Calibrate the two lanes independently with a remote unit and remote zero.
    (pos,) = [v for v in vectors if (v[14], v[7]) == (1, 0)]
    (neg,) = [v for v in vectors if (v[14], v[7]) == (2, 0)]
    (other,) = [v for v in vectors if (v[14], v[7]) == (1, 1)]
    assert all((x + y) % 3 == 0 for x, y in zip(pos, neg, strict=True))
    selected = {u: (neg if u % 2 else pos)[u // 2] for u in full}
    alternative = {u: (-1 if u % 2 else 1) * other[u // 2] % 3 for u in full}
    return selected, alternative


def residue(cut, unit):
    """Only local pre/post probe sides enter this reading; every stock closes and every exit is grounded."""
    value = 0
    for u, (peers, _) in cut["roster"].items():
        steps = [unit[u] - unit.get(v, 0) for v in peers]
        assert sum(steps) % 3 == 0
        value += sum(steps[: cut["after"][u]]) - sum(steps[: cut["before"][u]])
    return value % 3


def audit():
    unit, rival = calibrations()
    results = {}
    checks = 0
    for cut in cuts():
        m, name = cut["collector"], cut["program"]
        selected, other = residue(cut, unit), residue(cut, rival)
        for val, weights in [(selected, unit), (other, rival)]:
            assert val == sum(weights[u] for u in cut["sources"]) % 3
        expected = {
            "blank": 0,
            "standard-a": 1,
            "standard-b": 2,
            "dark-a": 0,
            "dark-b": 0,
            "0": 1,
            "1": 2,
            "00": 2,
            "11": 1,
            "01": 0,
            "10": 0,
            "000": 0,
            "111": 0,
        }
        assert selected == expected[name]
        results.setdefault(m, {})[name] = (selected, other)
        checks += len(cut["after"])
    assert all(
        x["dark-a"] == (0, 1)
        and x["dark-b"] == (0, 2)
        and x["standard-a"] == (1, 1)
        and x["standard-b"] == (2, 2)
        for x in results.values()
    )
    assert all(v == results[19] for v in results.values())
    return {
        "probes": checks,
        "trials": sum(map(len, results.values())),
        "classes": results[19],
    }


def replay_frame():
    data = audit()

    def signed(v):
        return ("0", "+1", "−1")[v]

    def show(keys):
        return ", ".join(signed(data["classes"][key][0]) for key in keys)

    return {
        "label": "Compare a three-valued reading across collectors",
        "substrate": "Three complete Level 0 collector placements. One paid local issue per reporting worker on separate copies after each clearance.",
        "observer": "Working registers price their first affordable doors. Two remote homes select the orientation and zero of the three-valued meter.",
        "clock": "Each reporting worker dates its first funded issue by its own receipt count. Each source dates the opening and clearance of its own grants.",
        "reading": "The readings add modulo three across the collector changes. Three identical grants return to zero. Identifying a real electric charge and its unit remains open.",
        "values": [
            {"label": "Paid first-door probes", "value": str(data["probes"])},
            {"label": "One grant at 0 or at 1", "value": show(("0", "1"))},
            {
                "label": "Two at 0, two at 1, or one at each",
                "value": show(("00", "11", "01")),
            },
        ],
        "evidence": "event_balance/portable_charge/ternary/README.md",
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(audit())
