"""Independent tag rejection and ordinary-price transfer for held interior sources."""

import argparse
from fractions import Fraction
from itertools import product
import json
import math
import numpy as np
from relay import ALL_LINES, HERE, histories, stock_at
from measure import ci

EPS = Fraction(1, 32)
TARGET_PULSES = 2**23


def tagged_rates(path, owner, line_id):
    line = ALL_LINES[owner][line_id]
    probs = []
    margins = []
    for port in path[1:]:
        stock = stock_at(port, {})
        # The sharp-line subtraction is positive iff r <= 1/<v,sigma^-1 v>.
        maximum = 1 / float(np.trace(np.linalg.solve(stock, line)).real)
        r = Fraction(2) ** math.floor(math.log2(0.92 * maximum))
        residual = (stock - float(r) * line) / float(1 - r)
        minimum = float(np.linalg.eigvalsh(residual).min())
        assert minimum > 0
        np.testing.assert_allclose(
            stock, float(r) * line + float(1 - r) * residual, atol=2e-15, rtol=0
        )
        probs.append(r)
        margins.append(minimum)
    return probs, margins


def receive(rng, offered, tags, chance):
    # Buffer independent binomial subgroups so every integer supplied to numpy
    # fits its signed 64-bit input. The rejected totals are retained exactly.
    full, tail = divmod(offered, 2**60)
    batches = np.full(full + (tail > 0), 2**60, dtype=np.int64)
    if tail:
        batches[-1] = tail
    by_stage = []
    for tag in tags:
        batches = rng.binomial(batches, float(tag**4))
        by_stage.append(int(sum(map(int, batches))))
    accepted = int(sum(map(int, batches)))
    hits = int(rng.binomial(accepted, chance))
    return dict(
        offered=str(offered),
        passed_stages=[str(v) for v in by_stage],
        enrolled=accepted,
        rejected=str(offered - accepted),
        pulses=hits,
        conditional_interval=ci(hits, accepted),
    )


def main():
    frozen = json.loads((HERE / "bulk-pulses.json").read_text())
    old = json.loads(
        (HERE.parent / "boundary_transmission" / "weighted-pulses.json").read_text()
    )["experiments"]["ordinary_modular"]
    rng = np.random.default_rng(202611297071)
    ref = np.array(frozen["spectral_reference_counts"])
    n = frozen["pilot_trials"]
    score = -np.log(ref / n)
    score_bounds = [[-math.log(q) for q in reversed(ci(int(k), n))] for k in ref]
    rows = []
    for owner, family, multiple in (
        (1, "same_admixture", 1),
        (4, "same_admixture", 1),
        (4, "opposite_admixtures", 1),
        (4, "opposite_admixtures", 32),
    ):
        path = frozen["chosen_paths"][owner]
        lines = []
        parts = []
        est = 0
        for j, datum in enumerate(frozen["archive"]["ordinary_lines"][owner]):
            ghat = datum["estimate"]
            glo, ghi = datum["bounds"]
            ratios, margins = tagged_rates(path, owner, j)
            joint = math.prod(r**4 for r in ratios)
            offered = math.ceil(
                Fraction(math.ceil(TARGET_PULSES * multiple / ghat), 1) / joint
            )
            arms = []
            for t in (-EPS, EPS):
                stock = stock_at(owner, {owner: (family, t)})
                conditional = histories(path, stock, ALL_LINES[owner][j])[1::2].sum()
                arms.append(receive(rng, offered, ratios, conditional))
            y0, y1 = [r["pulses"] / r["enrolled"] for r in arms]
            est += score[j] * (y0 - y1) / (ghat * float(2 * EPS))
            delta = [
                (a - b) * k / g / float(2 * EPS)
                for a, b, k, g in product(
                    arms[0]["conditional_interval"],
                    arms[1]["conditional_interval"],
                    score_bounds[j],
                    (glo, ghi),
                )
            ]
            parts.append([min(delta), max(delta)])
            lines.append(
                dict(
                    line=j,
                    tag_probabilities=[str(x) for x in ratios],
                    residual_min_eigenvalues=margins,
                    conditional_99=datum["bounds"],
                    ordinary_gain=ghat,
                    arms=arms,
                )
            )
        limits = np.sum(parts, axis=0)
        expected = frozen["held_tests"][f"port_{owner}_{family}"][
            "expected_modular_secant"
        ]
        assert limits[0] < expected < limits[1] and limits[0] < est < limits[1]
        rows.append(
            dict(
                owner=owner,
                family=family,
                exposure_multiplier=multiple,
                path=path,
                lines=lines,
                score=est,
                joint_99=limits.tolist(),
                expected=expected,
            )
        )
    # Apply the already fixed positive gateway price and match the reference
    # area with an intercept. A secant needs only the independently measured pulse difference.
    eta = old["reference_only_price_nats_per_area"]
    affine = {}
    for key in (
        "port_0_same_admixture",
        "port_1_same_admixture",
        "port_4_opposite_admixtures",
    ):
        m = frozen["held_tests"][key]
        affine[key] = dict(
            fixed_price=eta,
            area_secant=-m["measured_modular_secant"] / eta,
            fixed_price_99=[
                -v / eta for v in reversed(m["count_and_ordinary_calibration_99"])
            ],
            through_origin_secant=m["area_secant"],
        )
    return dict(ordinary_gain_target_pulses=TARGET_PULSES, held=rows, affine=affine)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    result = main()
    filename = HERE / "held-tags.json"
    if parser.parse_args().write:
        filename.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert json.loads(filename.read_text()) == result
    print(
        "Verified native held tagged transmissions and the earlier ordinary price applied to the full-cell instrument."
    )
