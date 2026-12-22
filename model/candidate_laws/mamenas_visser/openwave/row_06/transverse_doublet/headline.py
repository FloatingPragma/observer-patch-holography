"""Independently recalculate the two-axis, angular-mean and positive-leakage tests."""

import gzip
import json
import math
from pathlib import Path


HERE = Path(__file__).resolve().parent


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def cross(a, b):
    return tuple(
        a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3]
        for i in range(3)
    )


def arrow(h, a, b):
    # Independent Rodrigues calculation of the declared active contrast turn.
    v = [
        -math.pi / 5 * (math.sqrt(2) * (x + y) / 4 + z / 4)
        for x, y, z in zip(a, b, cross(a, b), strict=True)
    ]
    angle = math.sqrt(dot(v, v))
    k = [x / angle for x in v]
    return [
        h[i] * math.cos(angle)
        + cross(k, h)[i] * math.sin(angle)
        + k[i] * dot(k, h) * (1 - math.cos(angle))
        for i in range(3)
    ]


def kernel(c, pauli=False):
    if pauli:
        a, b = (1 + c) / 2, (1 - c) / 2
        return [[a, 0, b], [0, 1, 0], [b, 0, a]]
    a, b, z = ((1 + c) / 2) ** 2, ((1 - c) / 2) ** 2, max(0.0, (1 - c * c) / 2)
    return [[a, z, b], [z, c * c, z], [b, z, a]]


def minimum(a, b, c, d=0):
    return (a + b - math.sqrt((a - b) ** 2 + 4 * (c * c + d * d))) / 2


def close_counts(k, n, p, budget=180000):
    if p < 1e-13:
        assert k == 0, (k, n, p)
    else:
        assert (
            abs(k / n - p) <= math.sqrt(math.log(2 * budget / 0.01) / (2 * n)) + 2e-13
        ), (k, n, p)


def check(data, ledger):
    n = data["starts_per_setting"]
    coords = data["coordinates"]
    physical = {}
    for name, s in data["stocks"].items():
        h = s["axis"]
        coord = (
            coords
            if s["sector"] == 0
            else [
                [
                    a if abs(a) < 1.5 else -math.copysign((math.sqrt(5) - 1) / 2, a)
                    for a in q
                ]
                for q in coords
            ]
        )
        edges = data["analytic"][name]["edge_order"]
        assert len(set(map(tuple, edges))) == 10 and all(s["site"] in e for e in edges)
        x = [float(i == min(range(3), key=lambda j: abs(h[j]))) for i in range(3)]
        x = [a - dot(x, h) * b for a, b in zip(x, h, strict=True)]
        norm = math.sqrt(dot(x, x))
        x = [a / norm for a in x]
        y = cross(h, x)
        g = [
            (dot(h, arrow(x, coord[a], coord[b])), dot(h, arrow(y, coord[a], coord[b])))
            for a, b in edges
        ]
        xx = sum(a * a for a, _ in g) / 10
        yy = sum(b * b for _, b in g) / 10
        xy = sum(a * b for a, b in g) / 10
        exact = minimum(xx, yy, xy)
        assert (
            exact > 0.039
            and abs(exact - data["analytic"][name]["eigenvalues"][0]) < 2e-11
        )
        physical[name] = (
            edges,
            {tuple(e): dot(h, arrow(h, coord[e[0]], coord[e[1]])) for e in edges},
            exact,
            (xx + yy) / 2,
        )
    lines = []
    for seed, stocks in ledger.items():
        for name, run in stocks.items():
            s = data["stocks"][name]
            edges, axis, exact, avg = physical[name]
            signed_means = []
            for setting, banks in run["angular"].items():
                direction, device = setting.split("/")
                c = {"parallel": 1, "x": 0, "y": 0, "sixty": 0.5}[direction]
                q = kernel(c, device == "pauli")
                total = 0
                for tag, raw in banks.items():
                    i, p = s["outcomes"][tag]
                    if i is None:
                        total += raw
                        close_counts(raw, n, p)
                        continue
                    count = sum(sum(sum(part) for part in row) for row in raw)
                    total += count
                    close_counts(count, n, p)
                    for j in range(3):
                        for k in range(3):
                            for terminal in range(3):
                                close_counts(
                                    raw[j][k][terminal],
                                    count,
                                    q[i][j] * q[k][terminal] if j == k else 0.0,
                                )
                    if setting == "sixty/material" and i == 0:
                        plus = sum(raw[0][0])
                        zero = sum(raw[1][1])
                        minus = sum(raw[2][2])
                        signed_means.append(
                            ((plus - minus) / count, zero / count, count)
                        )
                assert total == n
            for key, banks in run["seams"].items():
                addr, meter = key.split("/")
                e = tuple(map(int, addr.split("-")))
                total = 0
                for tag, bank in banks.items():
                    i, p = s["outcomes"][tag]
                    if i is None:
                        total += bank
                        close_counts(bank, n, p)
                        continue
                    count = sum(sum(v) for v in bank.values())
                    total += count
                    close_counts(count, n, p)
                    for sign, bins in bank.items():
                        freq = sum(bins)
                        close_counts(freq, count, 0.5)
                        kernel_c = (
                            axis[e] if sign == "active" and meter == "fixed" else 1
                        )
                        for ix, actual in enumerate(bins):
                            close_counts(actual, freq, kernel(kernel_c)[i][ix])
                assert total == n
            est = {}
            err = 0.0
            for label, appointments in run["calibrators"].items():
                assert len(appointments) == 10
                on = zeros = all_count = 0
                for idle, active in appointments:
                    all_count += sum(idle) + sum(active)
                    on += sum(active)
                    zeros += active[1]
                    assert idle[1] == 0
                assert all_count == n
                close_counts(on, n, 0.5)
                est[label] = zeros / on
                err = max(err, math.sqrt(math.log(2 * 24 / 0.01) / (2 * on)))
            # Six measured expectation values yield the complex Hermitian tomography,
            # independent even if actual calibration has a small imaginary component.
            empir = minimum(
                est["x"],
                est["y"],
                (est["dplus"] - est["dminus"]) / 2,
                (est["cminus"] - est["cplus"]) / 2,
            )
            lower = empir - (1 + math.sqrt(2)) * err
            assert lower > 0 and lower <= exact <= empir + (1 + math.sqrt(2)) * err
            assert abs((est["cminus"] + est["cplus"]) / 2 - avg) <= err
            lines.append(
                (
                    seed,
                    name,
                    round(exact, 9),
                    round(lower, 9),
                    round(avg, 9),
                    round(
                        sum(m * c for m, z, c in signed_means)
                        / sum(c for m, z, c in signed_means),
                        9,
                    ),
                    round(
                        sum(z * c for m, z, c in signed_means)
                        / sum(c for m, z, c in signed_means),
                        9,
                    ),
                )
            )
    return lines


if __name__ == "__main__":
    result = json.loads((HERE / "results.json").read_bytes())
    counts = json.loads(gzip.decompress((HERE / "counts.json.gz").read_bytes()))
    print(
        "Lab, stock, exact and 99% lower native leakage, circular leakage, 60° signed mean and zero fraction"
    )
    for row in check(result, counts):
        print(*row)
