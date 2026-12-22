"""Can one price per resolved native-generator magnitude supply the modular score?"""

import argparse
from fractions import Fraction
from itertools import permutations, product
import json
import math

import numpy as np

from count_bounds import interval
from relay import ALL_LINES, HERE, NATIVE_EDGES, law, stock_at

TRIALS = 2**45
RISK = 0.01 / 4096
HALF_STEP = Fraction(1, 32)
SEED = 202611297729
SOURCES = ((1, "opposite_admixtures"), (6, "same_admixture"), (8, "same_admixture"))


def material_prob(stock, port):
    return np.array([law.probability(stock, line) for line in ALL_LINES[port]])


def observed_generators(rng, stock, port):
    rows = []
    for edge in NATIVE_EDGES:
        if port not in edge:
            continue
        gamma, delta = law.cell_seam_terms(edge)
        h = 1j * math.sqrt(2) * gamma + 2 * delta
        eig, axes = np.linalg.eigh(h)
        p = np.diag(axes.conj().T @ stock @ axes).real
        counts = rng.multinomial(TRIALS, p / p.sum())
        bins = np.digitize(np.abs(eig), (0.1, 1.0))
        assert np.array_equal(np.bincount(bins), [2, 2, 2])
        rows.append(
            dict(
                edge=list(edge),
                eigenvalues=eig.tolist(),
                band=bins.tolist(),
                counts=counts.tolist(),
            )
        )
    return rows


def rectangle_product(bounds):
    values = [math.prod(v) for v in product(*bounds)]
    return min(values), max(values)


def determinant_box(matrix):
    lo = hi = 0.0
    for cols in permutations(range(3)):
        b = rectangle_product([matrix[i][c] for i, c in enumerate(cols)])
        inversions = sum(cols[i] > cols[j] for i in range(3) for j in range(i + 1, 3))
        if inversions % 2:
            lo -= b[1]
            hi -= b[0]
        else:
            lo += b[0]
            hi += b[1]
    # Absolute allowance for binary64 interval endpoint products at this scale.
    return [lo - 1e-10, hi + 1e-10]


def slope_boxes(ordinary, rows):
    k = -np.log(np.array(ordinary) / TRIALS)
    # Ordinary pilot uncertainty on each -log(r_j).
    kb = np.array(
        [[-math.log(x) for x in reversed(interval(n, TRIALS, RISK))] for n in ordinary]
    )
    pilot_error = float(np.max(np.abs(kb - k[:, None])))
    span = float(2 * HALF_STEP)
    eps = math.sqrt(math.log(2 / RISK) / (2 * TRIALS))
    bands = []
    score = []
    for r in rows:
        by_band = np.zeros(2)
        for shot in r["energy"]:
            counts = np.array(shot["counts"])
            assert counts.sum() == TRIALS
            for index, band_id in enumerate((2, 1)):
                by_band[index] += (
                    counts[np.array(shot["band"]) == band_id].sum() / TRIALS
                )
        bands.append(by_band)
        labels = np.array(r["label_counts"])
        assert labels.sum() == TRIALS
        score.append(float(labels @ k / TRIALS))
    slopes = np.r_[(bands[1] - bands[0]) / span, (score[1] - score[0]) / span]
    # The unconditional difference of two source probabilities has l1 norm <=2.
    widths = np.array(
        [
            10 * eps / span,
            10 * eps / span,
            (2 * np.ptp(k) * eps + 2 * pilot_error) / span,
        ]
    )
    return slopes.tolist(), np.c_[slopes - widths, slopes + widths].tolist()


def acquire():
    rng = np.random.default_rng(SEED)
    p0 = material_prob(stock_at(0, {}), 0)
    ordinary = rng.multinomial(TRIALS, p0 / p0.sum()).tolist()
    out = []
    for port, family in SOURCES:
        rows = []
        for t in (-HALF_STEP, HALF_STEP):
            stock = stock_at(port, {port: (family, t)})
            probs = material_prob(stock, port)
            rows.append(
                dict(
                    label_counts=rng.multinomial(TRIALS, probs / probs.sum()).tolist(),
                    energy=observed_generators(rng, stock, port),
                )
            )
        slopes, boxes = slope_boxes(ordinary, rows)
        out.append(
            dict(
                port=port,
                family=family,
                arms=rows,
                high_mid_modular_secants=slopes,
                joint_99=boxes,
            )
        )
    det = determinant_box([x["joint_99"] for x in out])
    assert det[1] < 0 or det[0] > 0
    return dict(
        seed=SEED,
        trials_per_bank=TRIALS,
        ordinary_label_counts=ordinary,
        sources=out,
        determinant=np.linalg.det([x["high_mid_modular_secants"] for x in out]),
        determinant_99=det,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    data = acquire()
    path = HERE / "spectral-stress.json"
    if cli.parse_args().write:
        path.write_text(json.dumps(data, indent=2) + "\n")
    else:
        assert json.loads(path.read_bytes()) == data
    print(
        "Measured high, intermediate and modular determinant and simultaneous interval:",
        data["determinant"],
        data["determinant_99"],
    )
