"""What can follow the two payments even if we change the additive meter?"""

from collections import Counter
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
reader = runpy.run_path(str(HERE / "verify.py"))
book, inspect, contacts = (reader[k] for k in ("book", "inspect", "contacts"))


def equations(labels, w, tickets, region):
    # One independent symbol per register. Keep integer coefficients, so
    # a row remains meaningful for readings in any abelian group.
    changes = {i: Counter() for i in labels}
    changes[w][w] = 2
    for (i, j), n in tickets.items():
        changes[i][j] -= n
        changes[j][j] += n
    return [[changes[i][j] for j in labels] for i in labels if i not in region]


def check(group, roster, batches):
    w, u, v, z, x, a, b, c, n, y = group
    observed = inspect(group, roster, "pair", batches)
    prefix = observed["transfers"][0][2]
    all_paid = observed["traffic"]
    k, = set(contacts(x)) - {u, y}
    ell, = set(contacts(c)) - {u, b}
    labels = [*group, k, ell]
    assert len(set(labels)) == 12
    assert prefix + Counter([(x, k), (x, u), (u, c), (c, ell)]) == all_paid
    meet = equations(labels, w, prefix, {x, *contacts(x)})
    end = equations(labels, w, all_paid, {k, ell})
    rows = meet + end
    assert all(sum(row) == 0 for row in rows)
    # Keep W and U. Eliminate all other columns using only +1 and -1
    # pivots, so the calculation requires no division in the value group.
    live = rows.copy()
    for _ in range(len(labels) - 2):
        i, j = next((i, j) for i, row in enumerate(live)
                    for j, value in enumerate(row) if j >= 2 and abs(value) == 1)
        pivot = live.pop(i)
        live = [[a - row[j] * pivot[j] * b for a, b in zip(row, pivot)] for row in live]
    residual = {tuple(row) for row in live if any(row)}
    assert residual and all(abs(row[0]) == 4 and row[1] == -row[0]
                            and not any(row[2:]) for row in residual)
    # Conversely every offset d with 4d = 0 satisfies the local equations.
    delta = [0, 1, 1, 2, 2, 1, 1, 1, 2, 2, -1, 1]
    assert all(sum(a * b for a, b in zip(delta, row)) % 4 == 0 for row in rows)
    prices = [reader["Q"].get(i, 0) for i in labels]
    assert not any(sum(a * b for a, b in zip(prices, row)) % 3 for row in meet)
    assert any(sum(a * b for a, b in zip(prices, row)) % 3 for row in end)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = book(HERE / "books.json.gz")
    for idx, group in enumerate(data["guides"]):
        for priority, roster in enumerate(data["rosters"]):
            check(group, roster, data["cases"][f"{idx}/{priority}"]["pair"])
    print(len(data["cases"]), "checks of the fourfold relation")
