"""Rebuild the two repair-band and modular contrasts from the three specified sources."""

from decimal import Decimal as D, localcontext
from hashlib import sha256
from itertools import product, permutations
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
RISK = 0.01 / 4096


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def cross(a, b):
    return [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]


def det(rows):
    (a, b, c), (d, e, f), (g, h, i) = rows
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def ideal(data, precision, commutator=True):
    with localcontext() as ctx:
        ctx.prec = precision
        phi = (1 + D(5).sqrt()) / 2

        def frame(g):
            return [
                [D(x) if abs(x) <= 1 else (g if x > 0 else -g) for x in row]
                for row in data["ports"]
            ]

        primary, conjugate = frame(phi), frame(1 - phi)
        k = [-(D(x) / 48).ln() for x in (10, 1, 1, 30, 3, 3)]
        matrix = []
        for record in data["records"]:
            port = record["port"]
            target = primary[port]
            arms = []
            for t in (-D(1) / 32, D(1) / 32):
                s = D(1) / 4
                if record["family"] == "same_admixture":
                    s += t
                    b = 1 - 10 * (D(1) / 3 - D(31) / 192 / (D(3) / 4 - s / 2))
                    mixes = (b, b)
                elif record["family"] == "opposite_admixtures":
                    mixes = (D(1) / 4 + t, D(1) / 4 - t / 9)
                else:
                    raise ValueError("Unknown source")
                weights = (s, 1 - s)
                spectral = [
                    w * u
                    for w, b in zip(weights, mixes)
                    for u in (1 - 2 * b / 3, b / 3, b / 3)
                ]
                bands = [D(0), D(0)]
                incident = [e for e in data["seams"] if port in e]
                assert len(incident) == 5
                for a, b in incident:
                    for j, coords in enumerate((primary, conjugate)):
                        u, v = coords[a], coords[b]
                        h = [
                            (D(2).sqrt() * (i + k) + (c if commutator else 0)) / 4
                            for i, k, c in zip(u, v, cross(u, v))
                        ]
                        length2 = dot(h, h)
                        assert length2 > 1 if j == 0 else D(".01") < length2 < 1
                        cos2 = dot(h, target) ** 2 / (length2 * dot(target, target))
                        bands[j] += weights[j] * (
                            1 - (1 - mixes[j]) * cos2 - mixes[j] / 3
                        )
                arms.append([*bands, dot(spectral, k)])
            matrix.append([16 * (y - x) for x, y in zip(*arms)])
        return matrix, det(matrix)


def band_box(matrix):
    lower = upper = 0.0
    for cols in permutations(range(3)):
        end = [
            math.prod(v) for v in product(*(matrix[i][j] for i, j in enumerate(cols)))
        ]
        odd = sum(a > b for i, a in enumerate(cols) for b in cols[i + 1 :]) % 2
        lower += -max(end) if odd else min(end)
        upper += -min(end) if odd else max(end)
    return [lower - 1e-10, upper + 1e-10]


def from_counts(data):
    n = data["trials"]
    assert n == 2**45 and sum(data["ordinary"]) == n
    k = [-math.log(x / n) for x in data["ordinary"]]
    eps = math.sqrt(math.log(2 / RISK) / (2 * n))
    ell = math.log(2 / RISK) / n
    log_error = 0.0
    for cnt, price in zip(data["ordinary"], k):
        p = cnt / n
        rad = math.sqrt(2 * ell * min(p, 1 - p)) + 4 * ell
        log_error = max(
            log_error, abs(-math.log(p - rad) - price), abs(-math.log(p + rad) - price)
        )
    widths = [160 * eps, 160 * eps, 32 * ((max(k) - min(k)) * eps + log_error)]
    rows = []
    intervals = []
    for rec in data["records"]:
        arms = []
        for arm in rec["arms"]:
            assert (
                len(arm["labels"]) == 6
                and sum(arm["labels"]) == n
                and min(arm["labels"]) >= 0
            )
            h = m = 0
            assert sorted(tuple(s["edge"]) for s in arm["edges"]) == sorted(
                tuple(e) for e in data["seams"] if rec["port"] in e
            )
            for shot in arm["edges"]:
                counts, bands = shot["counts"], shot["bands"]
                assert (
                    len(counts) == 6
                    and min(counts) >= 0
                    and sum(counts) == n
                    and sorted(bands) == [0, 0, 1, 1, 2, 2]
                )
                h += sum(x for x, c in zip(counts, bands) if c == 2)
                m += sum(x for x, c in zip(counts, bands) if c == 1)
            arms.append([h / n, m / n, dot(k, arm["labels"]) / n])
        slope = [16 * (y - x) for x, y in zip(*arms)]
        rows.append(slope)
        intervals.append([[x - r, x + r] for x, r in zip(slope, widths)])
    return rows, intervals


def run():
    raw = (HERE / "inputs.json").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "d9f8d70a79cc2e8a59ba55eb4f8da53dc00a4ec7ba9164869fe693677fb092f6"
    ), "Input integrity check failed"
    data = json.loads(raw)
    assert [(s["port"], s["family"]) for s in data["records"]] == [
        (1, "opposite_admixtures"),
        (6, "same_admixture"),
        (8, "same_admixture"),
    ]
    exact, d100 = ideal(data, 100)
    _, d60 = ideal(data, 60)
    _, no_commutator = ideal(data, 60, False)
    assert abs(no_commutator) < D("1e-55")
    assert abs(d100 - d60) < D("1e-55")
    sampled, boxes = from_counts(data)
    for j, row in enumerate(exact):
        for v, band in zip(row, boxes[j]):
            assert band[0] < float(v) < band[1]
    ci = band_box(boxes)
    assert ci[0] < float(d100) < ci[1] < 0 and abs(det(sampled) + 0.05710818819) < 1e-9
    # A planted score of exactly two high-band units plus three mid-band
    # units must have zero determinant even with both columns varying.
    planted = det([[x, y, 2 * x + 3 * y] for x, y, _ in sampled])
    assert abs(planted) < 1e-12
    return dict(
        row=26,
        address_order=[1, 6, 8],
        ideal_matrix=[[float(x) for x in r] for r in exact],
        ideal_determinant=float(d100),
        no_commutator_determinant=float(no_commutator),
        draw_determinant=det(sampled),
        joint_99=ci,
        planted_residual=planted,
        seed=data["seed"],
        draws_per_spectral_bank=data["trials"],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled")
    print(json.dumps(run(), sort_keys=True, allow_nan=False))
