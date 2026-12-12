"""Paired electric work on the complete Level 1 enrolment, exact arithmetic."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path

from sympy import Matrix, zeros
from sympy.polys.matrices import DomainMatrix

HERE = Path(__file__).resolve().parent
ROW13 = HERE.parents[1] / "row_13"
MANIFEST = "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def receipt(path):
    raw = path.read_bytes()
    data = json.loads(raw)
    require(data["level1_manifest_sha256"] == MANIFEST, "Wrong Level 1 release")
    return data, sha256(raw).hexdigest()


def meter(edges):
    incidence = zeros(80, len(edges))
    for column, (a, b) in enumerate(edges):
        incidence[a, column], incidence[b, column] = 1, -1
    free = incidence[:-1, :]
    num, den = DomainMatrix.from_Matrix(free * free.T).inv_den()
    transform = free.T * num.to_Matrix()
    transform = transform.row_join(zeros(len(edges), 1))
    green = num.to_Matrix().row_join(zeros(79, 1)).col_join(zeros(1, 80)) / int(den)
    resistance = Matrix(80, 80, lambda i, j: green[i, i] + green[j, j] - 2 * green[i, j])
    require(all(resistance[i, j] > 0 for i, j in combinations(range(80), 2)), "Short")
    return incidence, transform, resistance, int(den)


def assignments(sector, fixed=False):
    places = [(0, 0, 0)] if fixed else product(range(3), repeat=3)
    for pos in places:
        for minority in range(3):
            q = [1] * 9 + [-3 * sector]
            for group in range(3):
                lower = (group == minority) == bool(sector)
                q[3 * group + pos[group]] = -3 * int(lower)
            yield q


def read(layout, sector, apparatus, fixed=False):
    D, transfer, _, den = apparatus
    Q = Matrix(list(assignments(sector, fixed))).T
    n = Q.cols
    require(all(sum(Q[:, j]) == 0 for j in range(n)), "Total cut")
    active = list(layout)
    E = transfer[:, active] * Q
    require(D * E == den * Matrix(80, n, lambda i, j: Q[active.index(i), j] if i in active else 0),
            "All local Gauss readings")
    gradient = F(sum(t*t for t in E)) / (18 * n * den**2)
    mean = E * Matrix.ones(n, 1) / n
    background = F(mean.dot(mean)) / (18 * den**2)
    if not fixed:
        mean_charge = Q * Matrix.ones(n, 1) / n
        require(list(map(F, mean_charge)) == [F(sector, 3)] * 9 + [-3 * sector], "Means")
        cov = Q * Q.T / n - mean_charge * mean_charge.T
        for i, j in combinations(range(10), 2):
            target = (0 if j == 9 else F(-1, 9) if i // 3 != j // 3
                      else F(-4, 9) if sector else -1)
            require(F(cov[i, j]) == target, "Covariance")
        # Evaluate the actual two-copy comparison on 6,561 ordered pairs.
        gram = E.T * E
        paired = sum(gram[i, i] + gram[j, j] - 2 * gram[i, j]
                     for i, j in product(range(n), repeat=2))
        require(F(paired) / (36 * n**2 * den**2) == gradient - background, "Two-copy reading")
    return gradient, background


def compare(layout, releases, apparatus):
    R = apparatus[2]
    sites = layout[:9]
    within, between = [
        sum(F(R[sites[i], sites[j]]) for i, j in combinations(range(9), 2)
            if (i // 3 == j // 3) == same)
        for same in (True, False)]
    def probe(p):
        return sum(F(R[i, p]) for i in sites)
    def total(p):
        return (2 * within / 3 + between / 9 - probe(p)) / 18
    raw = [total(p) for p in range(80) if p not in sites]
    gap = 5 * within / 162
    work, fixed, errors, delivery = [], [], [], []
    for sector in (0, 1):
        gradient, background = read(layout, sector, apparatus)
        g, b = read(layout, sector, apparatus, fixed=True)
        fixed.append(g - b)
        saved = releases[sector]
        require(F(saved["minimum_gradient"]) == gradient and
                saved["native_words_per_collar"] == 48 * 81, "Release identity")
        excess = F(saved["released_work"]) - gradient
        require(excess >= 0, "Negative excess")
        errors.append(excess)
        work.append({"gradient": gradient, "mean_field": background,
                     "centered": gradient - background, "excess": excess})
        delivery.append(F(saved["released_work"]))
    require(work[0]["gradient"] - work[1]["gradient"] == total(layout[9]), "Total")
    require(work[0]["centered"] - work[1]["centered"] == gap > errors[1], "Sign")
    require(fixed[0] == fixed[1], "Fixed-position null")
    require(work[1]["centered"] - work[0]["centered"] == -gap, "Inverted reader")
    # Independent worst-case absolute errors on all 45 covariances per class.
    sensitivity = (within + between + probe(layout[9])) / 9
    margin = gap - errors[1] - sensitivity / 1000
    require(margin > 0, "Covariance tolerance")
    return {"sites_then_probe": layout, "within": within, "between": between,
            "neutral_then_positive": work, "gap": gap,
            "released_centered_gap": [gap - errors[1], gap + errors[0]],
            "released_total_gap": delivery[0] - delivery[1],
            "gradient_total_gap_probe_sweep": [min(raw), max(raw)],
            "positive_count": sum(x > 0 for x in raw),
            "fixed_position_gap": fixed[0] - fixed[1], "margin_at_0.001": margin}


def run():
    survey, a = receipt(HERE.parent / "partner_profile/readings.json")
    released, b = receipt(ROW13 / "uniform_release/readings.json")
    source, c = receipt(ROW13 / "uniform_source/readings.json")
    require(survey["release"] == source["release"] == released["release"] and
            survey["wasm_sha256"] == source["wasm_sha256"] == released["wasm_sha256"],
            "Mixed releases or kernels")
    layouts = [source[key]["sites"] for key in ("neutral", "positive")]
    records = {(tuple(x["layout"]), x["charge"]): x for x in released["outcomes"]}
    meter_data = meter(survey["surveys"]["level1"])
    results = [compare(layout, [records[tuple(layout), k] for k in (0, 1)], meter_data)
               for layout in layouts]
    require(results[0]["released_total_gap"] < 0 < results[1]["released_total_gap"],
            "Both total signs")
    return {"release": survey["release"], "level1_manifest_sha256": MANIFEST,
            "survey_sha256": a, "release_receipt_sha256": b, "source_receipt_sha256": c,
            "layouts": results}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--create", action="store_true")
    args = parser.parse_args()
    results = run()
    payload = json.dumps(results, indent=2, default=str) + "\n"
    path = HERE / "work.json"
    if args.create:
        with path.open("x") as output:
            output.write(payload)
    else:
        require(payload == path.read_text(), "Receipt drift")
    for result in results["layouts"]:
        print(result["sites_then_probe"][-1], float(result["gap"]),
              float(result["released_total_gap"]), result["positive_count"],
              float(result["margin_at_0.001"]))
