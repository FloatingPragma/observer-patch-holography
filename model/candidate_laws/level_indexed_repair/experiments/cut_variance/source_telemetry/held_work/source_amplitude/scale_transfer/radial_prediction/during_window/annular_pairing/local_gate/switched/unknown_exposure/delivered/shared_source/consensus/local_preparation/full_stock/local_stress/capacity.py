"""Eliminate every constant area gain and first-order volume correction on the measured gate menu."""

from argparse import ArgumentParser
from fractions import Fraction as Q
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SURVEY = HERE.parents[2] / "boundary_survey"
roots = run_path(str(SURVEY / "read.py"))["root_interval"]


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def sub(a, b):
    return a[0] - b[1], a[1] - b[0]


def mul(a, b):
    corners = [x * y for x in a for y in b]
    return min(corners), max(corners)


def divide(a, b):
    assert not b[0] <= 0 <= b[1]
    return mul(a, (1 / b[1], 1 / b[0]))


def det(a, b):
    """Determinant with column coordinates (measured area, measured volume)."""
    return sub(mul(a[0], b[1]), mul(a[1], b[0]))


def project(bounds, delta):
    total = (Q(), Q())
    for val, weight in zip(bounds, delta, strict=True):
        total = add(total, mul(val, (weight, weight)))
    return total


def show(x, scale=10**12):
    return [
        int((x[0] * scale).__floor__()) / scale,
        int((x[1] * scale).__ceil__()) / scale,
    ]


def log_enclosure(z, terms=32):
    """Positive atanh series for ln(z) with a geometric upper bound on its tail."""
    u = (z - 1) / (z + 1)
    assert 0 < u < 1
    lo = 2 * sum(u ** (2 * j + 1) / (2 * j + 1) for j in range(terms))
    return lo, lo + 2 * u ** (2 * terms + 1) / ((2 * terms + 1) * (1 - u * u))


def evaluate():
    data = json.loads((SURVEY / "readings.json").read_text())["doses"]
    source = run_path(str(HERE / "read.py"))["slopes"]()
    result = {}
    matched = {}
    for tier in (48, 96):
        for arm in ("baseline", "annulus"):
            row = data[str(tier)]["arms"][arm]
            area, volume = [], []
            for m in range(16):
                face, tetra = row["radicands"][str(m)]
                a = (Q(), Q())
                for rad in face:
                    a = add(a, roots(rad, 2 * tier**2))
                area.append(a)
                volume.append(roots(tetra, 6 * tier**3))
            direction = source[arm]["directions"]
            support = {}
            for label, entry in direction.items():
                delta = entry["weights"]
                support[label] = project(area, delta), project(volume, delta)
            # The first two contrasts have zero entropy slope. Combine them
            # with F so that the precise (unrounded) A and V slopes both cancel.
            a, b, f, n = (
                support[k] for k in ("sibling", "equal_score", "compensated", "null")
            )
            den = det(a, b)
            coef1 = divide(det(b, f), den)
            coef2 = divide(det(f, a), den)
            max_norm = 1 + max(map(abs, coef1)) + max(map(abs, coef2))
            fraction = 1 / max_norm
            abs_s = mul((4, 4), log_enclosure(Q(3) if arm == "baseline" else Q(3, 2)))
            result[f"{arm}/{tier}"] = {
                "determinant": show(den, 10**16),
                "coefficients": [show(coef1), show(coef2)],
                "relativeResidualLowerBound": float(int(fraction * 10**6) / 10**6),
                "slopes": {k: [show(z) for z in pair] for k, pair in support.items()},
            }
            if tier == 48:
                # The null check cancels exact radicands, not just rounded slopes.
                rad = row["radicands"]
                assert rad["2"] == rad["10"] and rad["3"] == rad["11"]
            else:
                # Restrict BOTH variations to the matched funding marginals.
                # A separate volume coefficient is permitted on each timing arm.
                factor = divide(n[1], det(f, n))
                eta = mul(abs_s, factor)
                assert eta[0] > 0
                matched[arm] = eta
                result[f"{arm}/{tier}"]["requiredMatchedGain"] = show(eta, 10**3)
    assert matched["annulus"][1] < matched["baseline"][0]
    return result


if __name__ == "__main__":
    cmd = ArgumentParser(description=__doc__)
    cmd.add_argument("--record", action="store_true")
    args = cmd.parse_args()
    if not __debug__:
        cmd.error("Assertions required")
    report = evaluate()
    text = json.dumps(report, indent=2, sort_keys=True) + "\n"
    dst = HERE / "capacity.json"
    if args.record:
        dst.write_text(text)
    assert dst.read_text() == text
    for case, row in report.items():
        print(
            case, row["relativeResidualLowerBound"], row.get("requiredMatchedGain", "")
        )
