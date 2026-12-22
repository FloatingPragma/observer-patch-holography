"""Enclose all one-stock-per-endpoint detector contrasts under the actual native rotations."""

import argparse
import math

import mpmath as mp
import numpy as np

from experiment import candidate, paths, save

iv = mp.iv


def vector_table():
    # candidate.port_vectors supplies just the integer labels of the icosahedral
    # coordinates; every coefficient is rebuilt from exact 0, ±1 and ±φ.
    coords = candidate.port_vectors()[0]
    phi = (1 + iv.sqrt(5)) / 2
    return [
        [
            iv.mpf(0)
            if x == 0
            else (1 if x > 0 else -1) * (iv.mpf(1) if abs(x) == 1 else phi)
            for x in row
        ]
        for row in coords
    ]


def rotation(v, w):
    cross = [
        v[(i + 1) % 3] * w[(i + 2) % 3] - v[(i + 2) % 3] * w[(i + 1) % 3]
        for i in range(3)
    ]
    s = iv.sqrt(2)
    k = [
        -(iv.pi / 5) * (s * (a + b) / 4 + cross[i] / 4)
        for i, (a, b) in enumerate(zip(v, w))
    ]
    h = iv.matrix([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    theta = iv.sqrt(sum(x**2 for x in k))
    return (
        iv.eye(3) + iv.sin(theta) / theta * h + (1 - iv.cos(theta)) / theta**2 * (h * h)
    )


def bounds(x):
    low = math.nextafter(float(x.a), -math.inf)
    high = math.nextafter(float(x.b), math.inf)
    # Outward decimal rounding survives the portable nine-digit JSON writer.
    unit = 10.0 ** (math.floor(math.log10(max(abs(low), abs(high)))) - 6)
    return [math.floor(low / unit) * unit, math.ceil(high / unit) * unit]


def run():
    iv.dps = 55
    vectors = vector_table()
    dep = iv.matrix(9, 9)
    for i in (0, 4, 8):
        for j in (0, 4, 8):
            dep[i, j] = iv.mpf(1) / 3
    channels = []
    agreement = 0.0
    for sequence in paths():
        round_channel = iv.eye(9)
        for a, b in sequence:
            r = rotation(vectors[a], vectors[b])
            physical = candidate.seam_kraus((a, b), math.sqrt(2))[0][:3, :3]
            center = np.array(
                [[float(r[i, j].mid) for j in range(3)] for i in range(3)]
            )
            agreement = max(agreement, float(np.max(abs(center - physical))))
            conjugation = iv.matrix(9, 9)
            for i in range(9):
                for j in range(9):
                    conjugation[i, j] = r[i // 3, j // 3] * r[i % 3, j % 3]
            round_channel = ((iv.eye(9) + conjugation) / 2) * round_channel
        channels.append(round_channel)
    assert agreement < 1e-13
    results = {}
    for k in (0, 1, 4, 16, 32):
        norms = []
        for chan in channels:
            delta = chan**k - dep
            norms.append(
                iv.sqrt(sum(delta[i, j] ** 2 for i in range(9) for j in range(9)))
            )
        tv = norms[0] * norms[1] / 4
        results[str(k)] = dict(
            frobenius=[bounds(x) for x in norms], tv_upper=min(0.1666667, bounds(tv)[1])
        )
    assert results["32"]["tv_upper"] < 0.001
    return dict(
        interval_decimal_places=iv.dps,
        native_double_residual=agreement,
        transfer_difference="(P_lower-P_middle) ⊗ (P_middle-P_upper)/12",
        fixed_measurement_contrast_bounds=results,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    x = run()
    save("one-copy-bound.json", x, cli.parse_args().write)
    for k, r in x["fixed_measurement_contrast_bounds"].items():
        print(k, r["tv_upper"])
