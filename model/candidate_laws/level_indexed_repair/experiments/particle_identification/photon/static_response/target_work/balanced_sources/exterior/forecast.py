"""Forecast first hits of a held ring after admission at one exterior neighbour.

Rows of K are receiving ring stations, columns are exterior starts in the
corresponding order. Eliminating the forwarding exterior block D of the
grounded Laplacian [[A,-B],[-Bᵀ,D]] gives G_ring⁻¹=A−BD⁻¹Bᵀ. At each
exterior start, the individual first-hit probabilities solve the same
Dirichlet equations (one on its target ring station, zero on the others and
on the outlet), so K=BD⁻¹Bᵀ. Their column deficits are escape probabilities.
A deterministic finite-dose error bound below checks the price of using
this balanced-turn limit for the actual three-door process.
"""

from fractions import Fraction as Q
from gzip import decompress
from json import loads
from math import ceil, floor, lcm
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EXPERIMENTS = next(p for p in HERE.parents if p.name == "experiments")
RES = (
    EXPERIMENTS
    / "transverse_survey/reciprocal_beams/boundary_range/free_return/triangle_clock/resistance"
)
RING = (13, 4, 15, 30, 47, 26)
EXTERIOR = (24, 1, 28, 51, 70, 45)


def read(path):
    return loads(decompress(path.read_bytes()))


def inverse(rows):
    n = len(rows)
    a = [
        [Q(x) for x in row] + [Q(i == j) for j in range(n)]
        for i, row in enumerate(rows)
    ]
    for j in range(n):
        k = next(i for i in range(j, n) if a[i][j])
        a[k], a[j] = a[j], a[k]
        col = a[j][j]
        a[j] = [v / col for v in a[j]]
        for i in range(n):
            if i != j:
                c = a[i][j]
                a[i] = [x - c * y for x, y in zip(a[i], a[j], strict=True)]
    assert all(a[i][:n] == [int(i == j) for j in range(n)] for i in range(n))
    return [row[n:] for row in a]


def certified(ids, edges, barrier, beta):
    cols = read(RES / "green-columns.json.gz")["columns"][:6]
    ring_ids = [ids.index(u) for u in RING]
    active = [i for i in range(len(ids)) if i not in ring_ids]
    coeffs = inverse([[col[i] for col in cols] for i in ring_ids])
    fields = []
    for k in range(6):
        # Form a common-denominator rational combination of existing columns.
        # Scale of the published Green approximation cancels on the boundary.
        q = [row[k] for row in coeffs]
        den = lcm(*(a.denominator for a in q))
        coef = [int(x * den) for x in q]
        z = [
            sum(a * x for a, x in zip(coef, row, strict=True))
            for row in zip(*cols, strict=True)
        ] + [0]
        assert [z[i] for i in ring_ids] == [den * (k == j) for j in range(6)]
        e = max(abs(3 * z[i] - sum(z[j] for j in edges[i])) for i in active)
        # Positive barrier, zero boundary error, and the discrete maximum
        # principle bound the error in z[i]/den by e*barrier[i]/(beta*den).
        rad = [e * x for x in barrier] + [0]
        for i in ring_ids:
            rad[i] = 0
        centre = [beta * x for x in z]
        scale = den * beta
        # At each exterior home full turns cancel. A partial turn uses zero,
        # one, or two doors. Two harmonic differences equal minus the third.
        # Bound the residue per site uniformly over its starting door.
        miss = sum(
            max(abs(centre[j] - centre[i]) + rad[i] + rad[j] for j in edges[i])
            for i in active
        )
        values = {
            u: (Q(centre[ids.index(u)], scale), Q(rad[ids.index(u)], scale))
            for u in EXTERIOR
        }
        fields.append((values, Q(miss, scale)))
    return fields


def forecast():
    ids, edges, _, _, w, beta, _ = run_path(
        str(EXPERIMENTS / "local_service/screening/level202/forecast.py")
    )["calibration"]()
    bank = read(RES / "measured-books.json.gz")["1501/0"]
    for j, u in enumerate(RING):
        neighbours = {ids[k] for k in edges[ids.index(u)]}
        assert neighbours == {RING[j - 1], RING[(j + 1) % 6], EXTERIOR[j]}
    dose = 512
    gram = []
    for h in RING:
        row = []
        for s in RING:
            arms = bank[str(s)]
            tape = b"".join(
                bytes.fromhex(arms[str(n)]["words"][str(h)]) for n in (8, 64, 512)
            )
            assert all((b & 7) < 6 for b in tape)
            n = sum((b & 7) < 3 for b in tape)
            assert 2 * n == len(tape) + (h == s) * dose
            row.append(Q(n, 3 * dose))
        gram.append(row)
    inv = inverse(gram)
    measured = [
        [3 * (i == j) - int((i - j) % 6 in (1, 5)) - inv[i][j] for j in range(6)]
        for i in range(6)
    ]
    fields = certified(ids, edges, w, beta)
    return measured, fields


def limits(field, source, dose):
    (middle, error), discrepancy = field[0][source], field[1]
    return max(0, ceil(dose * (middle - error) - discrepancy)), min(
        dose, floor(dose * (middle + error) + discrepancy)
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    measured, fields = forecast()
    for j, u in enumerate(EXTERIOR):
        off_diagonal = [fields[i][0][u] for i in range(6) if i != j]
        assert all(mid > err for mid, err in off_diagonal)
        assert Q(203, 1000) < sum(mid - err for mid, err in off_diagonal)
        assert sum(mid + err for mid, err in off_diagonal) < Q(225, 1000)
        assert (
            sum(limits(f, u, 512)[0] > 0 for i, f in enumerate(fields) if i != j) >= 3
        )
        expected = [fields[i][0][u][0] for i in range(6)]
        print(
            u,
            "to",
            RING,
            "512-grant ring inversion",
            [round(float(row[j]), 6) for row in measured],
            "Dirichlet shares",
            [round(float(v), 6) for v in expected],
            "finite 512 windows",
            [limits(f, u, 512) for f in fields],
        )
    dx = max(
        abs(row[j] - fields[i][0][u][0]) + fields[i][0][u][1]
        for i, row in enumerate(measured)
        for j, u in enumerate(EXTERIOR)
    )
    radius = max(error for field in fields for value, error in field[0].values())
    assert dx < Q(6935, 10**6) and radius < Q(117, 10**9)
    assert max(f[1] for f in fields) < Q(968, 100)
    print(
        "Largest certified 512-block inversion error",
        float(dx),
        "Dirichlet enclosure radius",
        float(radius),
        "maximum deterministic count discrepancy",
        float(max(f[1] for f in fields)),
    )
