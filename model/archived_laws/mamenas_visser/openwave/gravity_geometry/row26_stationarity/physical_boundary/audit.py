"""Independently reduce native events to trace, entropy, cut and flight bounds."""

import argparse
import json
import math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ELL = math.log(2 * 65536 / 0.01)
PAULI = [
    np.eye(2),
    np.array([[0, 1], [1, 0]]),
    np.array([[0, -1j], [1j, 0]]),
    np.diag([1, -1]),
]
POL = [1 - 2 / 512, 1 / 512, 1 / 512]
KAPPA = sum(x * x for x in POL)


def read(n):
    return json.loads((HERE / n).read_bytes())


def ent(q):
    return -sum(x * math.log(x) for x in q if x > 0)


def bin_h(q):
    return ent([q, 1 - q])


def corr(row):
    return (row[0] + row[3] - row[1] - row[2]) / sum(row)


def full_tomo(table):
    n = sum(table[0])
    w = 2 * math.sqrt(ELL / (2 * n))
    coeff = np.zeros((4, 4))
    coeff[0, 0] = 1
    for i in range(1, 4):
        for j in range(1, 4):
            nums = table[3 * (i - 1) + j - 1]
            coeff[i, j] = corr(nums)
            if j == 1:
                coeff[i, 0] = (nums[0] + nums[1] - nums[2] - nums[3]) / n
            if i == 1:
                coeff[0, j] = (nums[0] + nums[2] - nums[1] - nums[3]) / n
    estimate = sum(
        coeff[i, j] * np.kron(PAULI[i], PAULI[j]) / 4
        for i in range(4)
        for j in range(4)
    )
    eigen = np.linalg.eigvalsh(estimate)
    assert min(eigen) > 0 and abs(sum(eigen) - 1) < 1e-12
    delta = math.sqrt(15) * w / 2
    error = bin_h(delta) + delta * math.log(3)
    return dict(
        eigen=eigen.tolist(),
        entropy=ent(eigen),
        width=error,
        coeff=coeff.tolist(),
        corr_margin=w,
    )


def correct_scoped_purity(x):
    # Only the enrolled two-pole family has spectrum determined by one purity.
    c = math.sqrt(max(0, (x / KAPPA**2 - 5 / 16) * 32 / 9))
    assert c < 1
    return ent([3 * (1 + c) / 8, 3 * (1 - c) / 8, 1 / 8, 1 / 8])


def mutual(tab):
    a = np.array(tab)
    n = a[0].sum()
    return ent(a.sum(axis=0) / a.sum()) - sum(ent(v / n) for v in a) / len(a)


def info_width(tab):
    a = np.array(tab)

    def tv(row):
        n = sum(row)
        return (
            sum(
                math.sqrt(2 * min(v / n, 1 - v / n) * ELL / n) + 4 * ELL / n
                for v in row
            )
            / 2
        )

    r = [min(0.5, tv(row)) for row in a]

    def f(delta):
        return bin_h(delta) + delta * math.log(3)

    return float(f(sum(r) / len(r)) + sum(f(x) for x in r) / len(r))


def collect():
    c = read("coherence.json")
    s = read("stationary.json")
    f = read("flight.json")
    p = read("paired.json")
    out = []
    for panel in c["panels"]:
        rows = []
        for arm in panel["readings"]:
            vals = full_tomo(arm["pauli_counts"])
            a = arm["swaps"]
            v = corr(a["counts"])
            w = vals["corr_margin"]
            assert abs(v - a["model_joint"]) < w
            e = correct_scoped_purity(v)
            lo = correct_scoped_purity(min(v + w, 0.5))
            hi = correct_scoped_purity(v - w)
            assert lo - 1e-12 <= e <= hi + 1e-12
            rows.append(
                dict(
                    arm=arm["arm"],
                    full_tomography=vals,
                    swap_product=v,
                    shuffled=corr(a["shuffled"]),
                    purity_entropy=e,
                    purity_99=[lo, hi],
                )
            )
        out.append(dict(c=panel["c"], data=rows))
    sa = []
    for r in s["panels"]:
        b = r["exterior"]["paired_core"]
        n = sum(b)
        value = (b[0] + b[3]) / n
        radius = math.sqrt(ELL / (2 * n))
        values = [
            math.log(2) + bin_h(min(1, max(0, value + x * radius))) for x in (-1, 1)
        ]
        if abs(value - 0.5) < radius:
            values.append(math.log(4))
        maximum = max(values)
        minimum = min(values)
        illuminated = r["illuminated"]
        q = illuminated["matches"] / sum(illuminated["decoded"])
        qw = math.sqrt(ELL / (2 * sum(illuminated["decoded"])))
        check = r["exterior"]["observed"]
        probs = [
            0.5 * (5 / 12 if j & 2 else 7 / 12) * (5 / 12 if j & 1 else 7 / 12)
            for j in range(8)
        ]
        assert all(abs(b / n - t) < radius for b, t in zip(check, probs))
        assert abs(value - r["r"]) < radius and abs(q - r["r"]) < qw + 1e-6
        sa.append(
            dict(
                r=r["r"],
                material_fraction=value,
                material_entropy=math.log(2) + bin_h(value),
                entropy_99=[minimum, maximum],
                illuminated_fraction=q,
                illuminated_99=[q - qw, q + qw],
            )
        )
    flight = []
    for j in (8, 10):
        for cohort in ("all", "all_second"):
            for cc in (0.375, 0.625):
                arms = [
                    next(
                        z
                        for z in row["flight"]
                        if z["receiver"] == j and z["stratum"] == cohort
                    )
                    for row in f["runs"]
                    if row["c"] == cc
                ]
                rates = [sum(z["sweep_first"][1:5]) / z["n"] for z in arms]
                delta = rates[1] - rates[0]
                width = math.sqrt(ELL / 2 * sum(1 / z["n"] for z in arms))
                flight.append(
                    dict(
                        c=cc,
                        receiver=j,
                        stratum=cohort,
                        by_four=rates,
                        delta=delta,
                        simultaneous_99=[delta - width, delta + width],
                    )
                )
    pair = []
    for arm in p["panels"]:
        val = mutual(arm["table"])
        width = info_width(arm["table"])
        assert abs(val - arm["prediction"]) < width + 1e-5
        pair.append(
            dict(
                r=arm["r"],
                information=val,
                width=width,
                shuffled=mutual(arm["shuffled"]),
            )
        )
    return dict(coherence=out, stationary=sa, flight=flight, pairs=pair)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    d = collect()
    dst = HERE / "audit.json"
    text = json.dumps(d, separators=(",", ":"), allow_nan=False) + "\n"
    if cli.parse_args().write:
        dst.write_text(text)
    else:
        assert json.loads(text) == json.loads(dst.read_bytes())
    for a in d["coherence"]:
        x = a["data"][0]
        print(
            a["c"],
            x["full_tomography"]["entropy"],
            x["full_tomography"]["width"],
            x["purity_99"],
        )
