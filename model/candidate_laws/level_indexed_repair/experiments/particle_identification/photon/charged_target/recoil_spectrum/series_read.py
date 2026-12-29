"""Independently decode the same optical incidence and check the held mass prediction."""

from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "read.py"))
PORTS, T = BASE["PORTS"], BASE["T"]
A, B, C = PORTS
sites, ticket, work = BASE["peers"], BASE["ticket"], BASE["work"]


def replay(i, j, kind, setting, row, reference, path):
    opening, payout, reply, books, final = row
    aligned = BASE["work"](reference["opening"])
    assert all(n == 1 for n, _ in aligned.values())
    # Opening prices establish the interventions before either trial arm starts.
    turned = (B if i == A else None) if setting == "held" else setting
    if setting == "mirror":
        turned = A if i == B else None
    expected = {}
    for v in (*PORTS, T):
        n, k = aligned[v]
        expected[v] = (n, (k + int(v == turned and v != i)) % 3)
    assert work(opening) == expected
    out = sites(j)[(sites(j).index(T) + 1) % 3]
    expected[out] = aligned[out]
    assert path[-2:] == [i, T]
    if kind == "direct":
        assert path == [i, T]
    else:
        assert path[0] == 1940
    pre = defaultdict(bytearray)
    if path[0] in expected:
        n, k = expected[path[0]]
        expected[path[0]] = n + 1, k

    def pay(u, v, raw):
        assert raw == ticket(u, v)
        k, receipt = raw
        if u in expected:
            n, h = expected[u]
            assert n >= 2 and h == k
            expected[u] = n - 1, (h + 1) % 3
            pre[u].append(k)
        if v in expected:
            m, h = expected[v]
            expected[v] = m + 1, h
            pre[v].append(receipt)

    for u, v in zip(path, path[1:]):
        pay(u, v, ticket(u, v))
    assert payout == reference["payout"]
    pay(T, j, payout)
    observed = sites(j)[reply[0]]
    assert observed in (T, out)
    pay(j, observed, reply)
    assert books == {str(u): pre[u].hex() for u in (T, j, out)}
    assert work(final) == {T: expected[T], out: expected[out]}
    # No free first payment followed by a genuinely successful single top-up
    # is price one; otherwise a witnessed free payment is price zero.
    price = int(not final[str(T)][0])
    assert price == int(observed == out)
    return price


def det(a, b, c):
    return sum(
        a[i] * (b[(i + 1) % 3] * c[(i + 2) % 3] - b[(i + 2) % 3] * c[(i + 1) % 3])
        for i in range(3)
    )


def mounting_fit(matrix, masses):
    """Symmetric cosine forced by each contrast on a chosen positive mass triple."""

    def gram(i, j):
        d = matrix[i, i] + matrix[j, j] - matrix[i, j] - matrix[j, i]
        return 1 - d / (1 / masses[i] + 1 / masses[j])

    g = [[gram(i, j) for j in PORTS] for i in PORTS]
    res = {
        (i, j): matrix[i, j] - (1 + gram(i, j)) / masses[j]
        for i in PORTS
        for j in PORTS
    }
    # Offsets chosen from the first row and column must reproduce all cells.
    missing = {
        (i, j): v - res[i, A] - res[A, j] + res[A, A] for (i, j), v in res.items()
    }
    return g, missing


def individual_fits(matrices):
    for matrix in matrices[:3]:
        g, missing = mounting_fit(matrix, dict.fromkeys(PORTS, F(1)))
        assert not any(missing.values())
        assert 1 - g[0][1] ** 2 > 0 and det(*g) == F(1, 2)
    swap = {A: B, B: A, C: C}
    assert matrices[4] == {(swap[i], swap[j]): v for (i, j), v in matrices[3].items()}
    # Relabelling the held solution by this same permutation fits the mirror.
    # Held masses (a,1,2)/2, a the positive root of a²−6a−4.
    # After multiplying by the displayed denominators the residuals and Gram
    # identities below are polynomials in a of degrees at most four. Five
    # distinct rational evaluations therefore certify the identities exactly.
    for a in map(F, range(1, 6)):
        g, missing = mounting_fit(matrices[3], {A: a / 2, B: F(1, 2), C: F(1)})
        zero = a * a - 6 * a - 4
        for (i, j), r in missing.items():
            d = int((i, j) == (C, B)) - int((i, j) == (B, C))
            assert 3 * a * (a + 1) * (a + 2) * r == d * a * zero
        assert 4 * (a + 1) ** 2 * (1 - g[0][1] ** 2) == a * (3 * a + 4)
        assert 36 * (a + 1) ** 2 * (a + 2) ** 2 * det(*g) == (
            1728 * a + 1008 + zero * (-25 * a * a + 6 * a + 268)
        )


def main(base_path):
    base = BASE["load"](base_path)
    series = BASE["load"](HERE / "series.json.gz")
    paths = {}
    for i in PORTS:
        for kind in ("flight", "direct"):
            raw = series["prefixes"][f"{i}/{kind}"]
            assert raw == base["prefixes"][f"1/{i}/{kind}"]
            paths[i, kind] = BASE["decode_prefix"](raw, 1940 if kind == "flight" else i)
    assert len(series["prefixes"]) == len(paths) == 6
    ds, loops, seen, matrices = [], [], set(), []
    for setting in (*PORTS, "held", "mirror"):
        matrix = {}
        for i in PORTS:
            for j in PORTS:
                for kind in ("flight", "direct"):
                    key = f"{setting}/{i}/{j}/{kind}"
                    seen.add(key)
                    price = replay(
                        i,
                        j,
                        kind,
                        setting,
                        series["trials"][key],
                        base["trials"][f"1/{i}/{j}/0/{kind}"],
                        paths[i, kind],
                    )
                    assert matrix.setdefault((i, j), price) == price
                preset = (i == A and j == B) if setting == "held" else j == setting
                if setting == "mirror":
                    preset = i == B and j == A
                assert matrix[i, j] == int(i == j or preset)
                flight, direct = (
                    series["trials"][f"{setting}/{i}/{j}/{kind}"]
                    for kind in ("flight", "direct")
                )
                assert flight[3][str(T)] == direct[3][str(T)]
                assert flight[4][str(T)] == direct[4][str(T)]
        pairs = ((A, B), (B, C), (C, A))
        contrasts = [
            matrix[i, i] + matrix[j, j] - matrix[i, j] - matrix[j, i] for i, j in pairs
        ]
        orient = sum(matrix[i, j] - matrix[j, i] for i, j in pairs)
        matrices.append(matrix)
        ds.append(contrasts)
        loops.append(orient)
    assert set(series["trials"]) == seen and len(seen) == 90
    assert ds == [[1, 2, 1], [1, 1, 2], [2, 1, 1], [1, 2, 2], [1, 2, 2]]
    assert loops == [0, 0, 0, 1, -1]

    assert ds[3] == ds[4] and loops[3] - loops[4] == 2
    individual_fits(matrices)
    assert det(*ds[:3]) == 4
    # Cramer's rule for the first three loop constraints, then a held prediction.
    axes = list(zip(*ds[:3], strict=True))
    sol = []
    for i in range(3):
        mod = axes.copy()
        mod[i] = loops[:3]
        sol.append(F(det(*mod), det(*axes)))
    assert sol == [0, 0, 0]
    assert [F(1 + x, 1 - x) for x in sol] == [1, 1, 1]
    assert sum(x * y for x, y in zip(ds[3], sol, strict=True)) == 0 != loops[3]
    print("45 optical releases, 45 local controls, six matched bilateral prefixes.")
    print("Cyclic contrasts", ds, "and loops", loops)
    print(
        "First three rows force ratios (1,1,1); held measured loops +1/−1 on equal contrast rows."
    )


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) > 2:
        raise SystemExit(
            "Run with assertions, optionally passing the base archive path."
        )
    main(Path(sys.argv[1]) if len(sys.argv) == 2 else HERE / "books.json.gz")
