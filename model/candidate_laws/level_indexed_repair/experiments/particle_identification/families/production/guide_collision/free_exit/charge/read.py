"""Score the 62 calibrated degrees of freedom and the independent local bids."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PI = HERE.parents[4]
F = run_path(str(HERE.parent / "read.py"))
P = run_path(str(PI / "families/face_returns/bounded_charge/profile.py"))
PHYSICAL = run_path(str(PI / "charge/read.py"))
load = F["load"]


def signed(n):
    return (n + 1) % 3 - 1


def check():
    names, rows, q, forms = P["study"]()
    books = load(HERE.parent / "books.json.gz")["202"]
    meter = load(HERE / "prices.json.gz")
    physical, _ = PHYSICAL["calibrate"](load(PI / "charge/books.json.gz"))
    data = books["cases"]
    visited = {u for row in data.values() for u, _ in row["books"]}
    assert len(visited) == 14
    assert {u for u in visited if forms[u]} == {478, 626}
    assert forms[478] == {i: -x % 3 for i, x in forms[626].items()}
    assert (q[478], q[626], q[2536], q[2537]) == (-1, 1, 1, -1)

    def physical_id(u):
        return 2 * names[u // 2] + u % 2

    occupied = {u // 2 % (4**10) for u in physical}
    assert not {names[u // 2] % (4**10) for u in visited} & occupied
    assert all(not P["LEVELS"]["drains"](202, physical_id(u)) for u in visited)

    def read_quote(u, index):
        quote = meter["quotes"][index]
        cost = len(quote) - 1
        assert 0 <= cost <= 2 and quote[:-1] == [[8, []]] * cost
        status, changes = quote[-1]
        assert status == 0 and len(changes) == 2
        words = dict(changes)
        side = words[u]
        assert 0 <= side < 3
        assert rows[u] == meter["chart"][str(u)][0]
        v = rows[u][side]
        receipt = words[v]
        assert 3 <= receipt < 6 and meter["chart"][str(v)][1][receipt - 3] == u
        # Each assay has at most the one excess. An empty buyer needs two.
        n = 2 - cost
        b = sum(q[u] - q.get(w, 0) for w in rows[u][:side])
        return n, side, signed(n * q[u] + b)

    count = 0
    for u in (2536, 2537):
        before, after = [read_quote(u, i) for i in meter["standards"][str(u)]]
        assert after[0] - before[0] == 1 and before[1] == after[1]
        assert signed(after[2] - before[2]) == q[u]
        count += 2
    results = {}
    for key, row in data.items():
        arm = int(key.split("/")[0])
        path = F["flight"](row, books["sources"][arm], books["chart"])
        sampled = meter["records"][key]
        roster = sampled["roster"]
        assert roster == sorted(set(path))
        assert len(path) == len(sampled["cuts"])
        assert forms[path[0]] == {}
        blank = {
            u: read_quote(u, i)[2]
            for u, i in zip(roster, sampled["blank"], strict=True)
        }
        count += len(roster)
        inventory = Counter()
        for j, (v, sample) in enumerate(zip(path, sampled["cuts"], strict=True)):
            if j:
                u = path[j - 1]
                k = rows[u].index(v)
                assert P["LEVELS"]["door"](202, physical_id(u), k)[0] == physical_id(v)
                inventory[u] -= q[v]
                inventory[v] += q[v]
            observed = {
                u: signed(read_quote(u, i)[2] - blank[u])
                for u, i in zip(roster, sample, strict=True)
            }
            assert observed == {u: signed(inventory[u]) for u in roster}
            assert sum(observed.values()) % 3 == 0
            count += len(roster)
        results[key] = {u: c for u, c in observed.items() if c}
    assert results == {
        "0/0": {411: 1, 478: 1, 551: 1},
        "0/1": {411: 1, 478: 1, 551: 1},
        "0/2": {411: 1, 478: -1, 551: -1, 626: 1},
        "1/0": {},
        "1/1": {478: -1, 626: 1},
        "1/2": {551: -1, 626: 1},
    }
    assert all(not forms[u] for u, _ in data["1/0"]["books"])
    assert set(meter["records"]) == set(data)
    return results, count


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
