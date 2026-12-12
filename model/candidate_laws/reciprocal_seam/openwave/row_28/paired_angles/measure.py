"""Check the oblique triangles of the protected electric comparison."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations
import json
from pathlib import Path

from ..sky_angles import measure as sky

HERE = Path(__file__).resolve().parent


def pair(readings, i, j, k):
    """Return dot and absolute cross / sqrt(3) between two bearings."""
    x, y = readings[i, j]["moment"]
    a, b = readings[i, k]["moment"]
    return x * a + 3 * y * b, abs(x * b - y * a)


def defect(alpha, phi, beta):
    """Sign of sin(alpha - phi - beta) for three acute angles."""
    a, b = alpha
    c, d = phi
    e, f = beta
    if min(a, b, c, d, e, f) <= 0:
        raise ValueError("Need acute launch, opening and incidence")
    return b * (c * e - 3 * d * f) - a * (c * f + d * e)


def squared(angle):
    a, b = angle
    return F(a**2, a**2 + 3 * b**2)


def compare_q(alpha, phi, beta, q2):
    """Compare q² exactly by clearing the sole square root."""
    a, c, e = map(squared, (alpha, phi, beta))
    z = e + c * a - (1 - a) * (1 - c) / q2
    if z < 0:
        return 1
    diff = 4 * e * c * a - z**2
    return (diff > 0) - (diff < 0)


def perturbed(angles, sign):
    """Extremal q over errors up to atan(sqrt(3)/99) per angle."""

    def rotate(angle, d):
        x, y = angle
        return 99 * x - 3 * d * y, 99 * y + d * x

    alpha, phi, beta = angles
    result = rotate(alpha, -sign), rotate(phi, sign), rotate(beta, sign)
    assert defect(*result) > 0
    return result


def thousandths(angles):
    lo, hi = 0, 1000
    while hi - lo > 1:
        m = (lo + hi) // 2
        if compare_q(*angles, F(m, 1000)) > 0:
            lo = m
        else:
            hi = m
    return [lo, hi]


def compare():
    _, _, scale, digest, rims, first = sky.detector()
    central = [i for i in rims if sky.ring.survey.START in set().union(*rims[i])]
    readings = {(i, j): first(i, j, 0) for i, j in permutations(rims, 2)}
    tally = Counter(unit_loop_match=0, at_least_992_thousandths=0)
    angles = {}
    examples = {}
    W = 10 * 4**202
    trial = F(W - 1, W)
    for tri in combinations(rims, 3):
        if not all(readings[p] for p in permutations(tri, 2)):
            continue
        tally["mutual_triples"] += 1
        for o, a, b in permutations(tri):
            r, s = pair(readings, a, o, b)
            alpha = -r, s  # launch is relative to the outward axis
            phi = pair(readings, o, a, b)
            beta = pair(readings, b, o, a)
            if min(*alpha, *phi, *beta) <= 0:
                continue
            diff = defect(alpha, phi, beta)
            kind = "flat" if not diff else "positive" if diff > 0 else "excess"
            tally[kind] += 1
            if o in central:
                tally["owner0_" + kind] += 1
            if diff > 0 and compare_q(alpha, phi, beta, trial) == 0:
                tally["unit_loop_match"] += 1
            if diff > 0 and compare_q(alpha, phi, beta, F(992, 1000)) >= 0:
                tally["at_least_992_thousandths"] += 1
            if (o, a, b) in ((2, 47, 50), (2, 47, 89)):
                assert diff > 0 and o in central
                assert all(readings[p]["t"] > 0 for p in permutations(tri, 2))
                angles[b] = alpha, phi, beta
                examples[f"outer_{b}"] = dict(
                    centre=o,
                    inner=a,
                    outer=b,
                    alpha=list(alpha),
                    phi=list(phi),
                    beta=list(beta),
                    readings={
                        f"{i} sees {j}": readings[i, j]
                        for i, j in permutations((o, a, b), 2)
                    },
                )
    for i in [0, 1]:
        assert squared(angles[50][i]) == squared(angles[89][i])
    assert squared(angles[50][2]) != squared(angles[89][2])
    for b, values in angles.items():
        examples[f"outer_{b}"].update(
            q2_thousandths=thousandths(values),
            expanded_thousandths=[
                thousandths(perturbed(values, s))[i] for i, s in enumerate([-1, 1])
            ],
        )
    ref = json.loads((sky.HERE / "readings.json").read_bytes())
    assert digest == ref["engine_sha256"]
    return dict(
        release=ref["release"],
        manifests=ref["manifests"],
        engine_sha256=digest,
        survey_sha256=ref["survey_sha256"],
        scale=scale,
        stations=len(rims),
        faces_containing_owner0=central,
        counts=dict(tally),
        examples=examples,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(compare(), indent=2))
