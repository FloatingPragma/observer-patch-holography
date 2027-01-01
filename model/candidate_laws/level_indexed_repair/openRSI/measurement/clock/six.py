"""Recover the third pole pair, the six comparisons and the five-dimensional fit."""

from collections import Counter
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

S = run_path(str(Path(__file__).with_name("separate.py")))
D = S["D"]
CELLS = ((1, -1, -1), (1, 1, -1), (-1, 1, -1), (-1, 1, 1), (-1, -1, 1), (1, -1, 1))
POLES = ((0, 1), (2, -1), (1, 1), (0, -1), (2, 1), (1, -1))
R = range(6)


def check_panel(base, after, device):
    rows = D["read"](base, after)
    data = {}
    for key, (answers, _) in rows.items():
        (_, _, z, m), _, h, _ = S["read"](base, key, answers)
        data[key] = (z, m, m * (-1) ** h)
    for turn in (0, 1):
        axes = (0, 1, 2) if turn else (0, 4, 7)
        laws = []
        for i, (axis, sign) in enumerate(POLES):
            keys = Counter(
                f"{v}{x}{turn}" for v, x in device["enroll"](axes[axis], sign < 0)
            )
            counts = Counter(data[k] for k in keys.elements())
            assert keys.total() == 32
            assert counts == {CELLS[i]: 16, CELLS[i - 1]: 8, CELLS[(i + 1) % 6]: 8}
            rebuilt = Counter()
            for (z, m, n), weight in counts.items():
                conditional = S["restore"]((z, m, int(m != n)), turn, device["rotate"])
                for key, p in conditional.items():
                    assert data[key] == (z, m, n)
                    rebuilt[key] += weight * p
            assert keys == rebuilt
            laws.append(keys)
        assert laws[0] + laws[2] + laws[4] == laws[1] + laws[3] + laws[5]
        for i, j in combinations(range(3), 2):
            p, q = laws[i] + laws[i + 3], laws[j] + laws[j + 3]
            assert sum(max(p[k], q[k]) for k in p.keys() | q.keys()) == 80
    print(
        base["mount"],
        "Both orders. All six pole laws recovered. Three pairs at 80/128.",
    )


def mul(a, b):
    return [
        [sum(x * y for x, y in zip(row, col, strict=True)) for col in zip(*b)]
        for row in a
    ]


def fit():
    # Each edge contributes the unnormalized projector on |i>+|i+1>.
    # The integer matrices below are four times the pole densities.
    rho = []
    for i in R:
        a = [[0] * 6 for _ in R]
        for j in (i - 1, i):
            for u, v in product((j % 6, (j + 1) % 6), repeat=2):
                a[u][v] += 1
        assert [a[j][j] for j in R] == [
            2 if i == j else int((i - j) % 6 in (1, 5)) for j in R
        ]
        assert all(sum((-1) ** j * row[j] for j in R) == 0 for row in a)
        rho.append(a)
    assert all(
        sum((-1) ** k * rho[k][i][j] for k in R) == 0 for i, j in product(R, repeat=2)
    )
    for a, b in combinations(range(3), 2):
        # Eight times the difference of the two balanced means.
        d = [
            [
                rho[a][i][j] + rho[a + 3][i][j] - rho[b][i][j] - rho[b + 3][i][j]
                for j in R
            ]
            for i in R
        ]
        d2 = mul(d, d)
        assert sum(d[i][i] for i in R) == 0 and sum(d2[i][i] for i in R) == 12
        assert mul(d, d2) == [[3 * x for x in row] for row in d]
        assert sum(abs(d[i][i]) for i in R) == 4
    print(
        "Eight times each mean difference has eigenvalues 0 and +/-sqrt(3), each twice."
    )


def main():
    path = D["SOURCE"] / "device.py"
    assert sha256(path.read_bytes()).hexdigest() == D["DEVICE_DIGEST"]
    device = run_path(str(path))
    labs = D["archive"](D["SOURCE"], D["SOURCE_DIGEST"])
    delayed = D["archive"](D["SOURCE"] / "after", D["AFTER_DIGEST"])
    assert [b["mount"] for b in labs] == [[4, 1], [5, 1], [6, -1]]
    for base, after in zip(labs, delayed, strict=True):
        check_panel(base, after, device)
    fit()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
