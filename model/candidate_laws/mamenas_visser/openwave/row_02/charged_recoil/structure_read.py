"""Independent bounded reader for the selective native histories and two-time spectrum."""

import cmath
import gzip
import json
import math
from pathlib import Path
import runpy


HERE = Path(__file__).resolve().parent
base = runpy.run_path(str(HERE / "headline.py"))
check = base["close_count"]
radius = base["radius"]
angle = 2 * math.pi / 5


def report(data, initial):
    assert data["sources"].keys() == initial["panels"].keys()
    n = data["starts"]
    assert n == 2**21 and data["ages"] == [0, 1, 2, 4, 8, 16]
    original = refused = compared = 0
    max_two_clock = max_two_im = max_motion = max_width = 0.0
    selected = 0
    selective_ratio = 0.0
    first_bounds = []
    for key, source in data["sources"].items():
        stocks = base["stocks_for"](initial, initial["panels"][key])
        signs = [base["first_sign"](stocks, r) for r in range(5)]
        for station in range(2):
            for label, rows in source.items():
                h = rows[station]
                assert sum(h) == n and all(type(x) is int and x >= 0 for x in h)
                assert len(h) == 1 + 5 * {"words": 320, "velocity": 45}.get(label, 25)
                check(h[0], n, 0.6)
                original += n
                refused += h[0]
                width = (len(h) - 1) // 5
                banks = [h[1 + r * width : 1 + (r + 1) * width] for r in range(5)]
                for r, panel in enumerate(banks):
                    prior = 0.4 * (9 if r == 0 else 4) / 25
                    received = sum(panel)
                    check(received, n, prior)
                    if label == "words":
                        # Independent marginals of every first sign/sector
                        # read from a different experiment (edge here is fixed).
                        for s in (0, 1):
                            before = signs[r][5 * s : 5 * s + 5]
                            for code, sites in (
                                (0, (2, 3, 4)),
                                (1, (1,)),
                                (2, (0,)),
                                (3, ()),
                            ):
                                got = sum(
                                    sum(
                                        panel[
                                            ((a * 2 + s) * 4 + code) * 10 : (
                                                (a * 2 + s) * 4 + code + 1
                                            )
                                            * 10
                                        ]
                                    )
                                    for a in range(4)
                                )
                                check(got, n, prior * 5 * sum(before[i] for i in sites))
                        continue
                    if label == "velocity":
                        products = variance = 0
                        for x in range(5):
                            px = (1 + math.cos(x * angle)) / 5
                            for i, di in enumerate((-1, 0, 1)):
                                for j, dj in enumerate((-1, 0, 1)):
                                    z = panel[(3 * x + i) * 3 + j]
                                    check(
                                        z,
                                        n,
                                        prior
                                        * px
                                        * (0.8 if i == 1 else 0.1)
                                        * (0.8 if j == 1 else 0.1),
                                    )
                                    products += di * dj * z
                                    variance += di**2 * z
                        assert abs(products / received) <= radius(received, 2)
                        assert abs(variance / received - 0.2) <= radius(received, 1)
                        max_motion = max(max_motion, abs(products) / received)
                        continue
                    t = int(label)
                    for m in (1, 2):
                        mean = (
                            sum(
                                k * cmath.exp(1j * m * angle * (i % 5 - i // 5))
                                for i, k in enumerate(panel)
                            )
                            / received
                        )
                        eigen = 0.8 + 0.2 * math.cos(m * angle)
                        er = radius(received, 2)
                        assert abs(mean.real - eigen**t) <= er and abs(mean.imag) <= er
                        max_two_clock = max(max_two_clock, abs(mean.real - eigen**t))
                        max_two_im = max(max_two_im, abs(mean.imag))
                        max_width = max(max_width, er)
                    for x in range(5):
                        for y in range(5):
                            e1 = (0.8 + 0.2 * math.cos(angle)) ** t
                            e2 = (0.8 + 0.2 * math.cos(2 * angle)) ** t
                            mass = (
                                1
                                + 2 * e1 * math.cos((y - x) * angle)
                                + 2 * e2 * math.cos(2 * (y - x) * angle)
                            ) / 5
                            check(
                                panel[5 * x + y],
                                n,
                                prior * (1 + math.cos(x * angle)) / 5 * mass,
                            )
                if label != "words":
                    continue
                for r, s in ((0, 1), (2, 4)):
                    a, b = banks[r], banks[s]
                    na, nb = sum(a), sum(b)
                    for x, y in zip(a, b):
                        assert abs(x / na - y / nb) <= radius(na, 1) + radius(nb, 1)
                        compared += 1
                    # First pilots, first sign and sharp outcomes, second
                    # sign, then the terminal-address sine on each history.
                    for start in range(0, 320, 5):
                        left = a[start : start + 5]
                        right = b[start : start + 5]
                        nl, nr = sum(left), sum(right)
                        if min(nl, nr) < 1000:
                            continue
                        selected += 1
                        d = abs(
                            sum(
                                math.sin(j * angle) * (left[j] / nl - right[j] / nr)
                                for j in range(5)
                            )
                        )
                        ep = radius(nl, 2) + radius(nr, 2)
                        assert d <= ep
                        selective_ratio = max(selective_ratio, d / ep)
                        first_bounds.append(ep)
    return {
        "original_starts": original,
        "aperture_refusals": refused,
        "first_and_second_sign_bin_comparisons": compared,
        "selected_histories_of_at_least_1000": selected,
        "largest_selected_direction_difference_over_its_bound": selective_ratio,
        "smallest_selected_direction_halfwidth": min(first_bounds),
        "largest_density_correlation_cosine_error": max_two_clock,
        "largest_density_correlation_sine": max_two_im,
        "largest_density_correlation_halfwidth": max_width,
        "largest_two_increment_correlation": max_motion,
        "transfer_eigenvalues": [0.8 + 0.2 * math.cos(m * angle) for m in (1, 2)],
    }


if __name__ == "__main__":
    data = json.loads(gzip.decompress((HERE / "structure.json.gz").read_bytes()))
    initial = json.loads(gzip.decompress((HERE / "counts.json.gz").read_bytes()))
    result = report(data, initial)
    if result != json.loads((HERE / "structure_results.json").read_bytes()):
        raise ValueError("Two-time comparison changed")
    print(result)
