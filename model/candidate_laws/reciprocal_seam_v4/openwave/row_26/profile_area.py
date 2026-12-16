"""Same-holder source and range test for a proposed area response."""

from fractions import Fraction as Fr
import json
from math import log, sqrt
from pathlib import Path

from ..row_23.neutral_stress import frame
from ..row_23.neutral_balance import B, ID, P, pull
from . import crossing_bit as bit
from . import offset_balls as offset

OUT = Path(__file__).with_suffix(".json")
GUIDE = OUT.parents[1] / "row_27" / "guide_scale.json"


def check_profile():
    c, b = bit.exact_rows([P[2]]), bit.exact_rows([P[1]])
    for parity, layer in ((1, ID), (0, B)):
        q, j, h = frame(parity)
        for e, expected in zip(q, [0 * b, b, c + b, c + b, b, 0 * b], strict=True):
            assert bit.exact_rows([pull(layer, e)]) == expected
        assert bit.exact_rows([pull(layer, e) for e in (*j, *h)]).is_zero()


def kernels(fourths, radius):
    """Scores in units pi times the unknown source conversion and C times h."""
    r = Fr(radius)
    if r <= 0:
        raise ValueError("A positive radius is required")
    weights = [max(0, r * r - Fr(z, 4)) / r for z in fourths]
    f = weights[2] + weights[3]
    crossing = (weights[1] + weights[4] + f) / 2
    return dict(F=f, R=crossing, W=f + crossing, Z=f + Fr(64, 21) * crossing)


def angle_test(group):
    """One tap selected by the other two comparisons. No metric inputs."""
    owners = group["owners"]
    raw = {(x, y): [row[i : i + 3] for i in (0, 3, 6)] for x, y, *row in group["taps"]}

    def block(i, j):
        return raw[owners[i - 1], owners[j - 1]]

    def central(matrix):
        (i,) = [i for i, row in enumerate(matrix) if all(row)]
        (j,) = [j for j, x in enumerate(matrix[i]) if x < 0]
        return i, j

    _, j = central(block(3, 2))
    k, _ = central(block(5, 4))
    middle = block(3, 4)
    a, b = central(middle)
    assert a != k and b != j
    sign = Fr(middle[k][j], group["denominator"])
    assert sign <= 0
    return dict(
        slots=[j, k],
        response=str(sign),
        predicted_sum="zero" if sign == 0 else "positive",
    )


def by_entry(source, guide):
    assert source["manifest"] == guide["manifest"]
    cases = {}
    for registration in source["sources"]:
        e = registration["entry"]
        g = guide["entries"][e]
        assert registration["owners"] == g["owners"]
        d = g["squares"]

        def sq(i, j):
            return 0 if i == j else d["".join(map(str, sorted([i, j])))]

        nums = [2 * (sq(i, 3) + sq(i, 4)) - sq(3, 4) for i in range(1, 7)]
        assert nums == g["midpoint_fourths"]
        # Norm squared of midpoint(2,5) relative to midpoint(3,4).
        off = Fr(nums[1] + nums[4] - 2 * sq(2, 5), 8)
        # The shifted comparison never needs a reconstructed middle point.
        shifted = {}
        for a, b in ((2, 3), (5, 4)):
            left, right = [
                kernels([4 * sq(i, j) for j in range(1, 7)], 3) for i in (a, b)
            ]
            delta = {k: right[k] - left[k] for k in left}
            shifted[str(a) + str(b)] = {
                "outer": {k: str(t) for k, t in left.items()},
                "inner": {k: str(t) for k, t in right.items()},
                "R_over_F_shift": str(delta["R"] / delta["F"]),
            }
        cases[e] = dict(
            shifted_at_three=shifted,
            centre_offset_square=str(off),
            two_sided=angle_test(g),
            midpoint_fourths=nums,
            predictions={
                str(r): {k: str(v) for k, v in kernels(nums, r).items()}
                for r in (1, 2, 3)
            },
        )
    return cases


def aperture_limits(source):
    groups, _ = offset.intervals(source, offset.verify_scores(source))
    result = {}
    for tag in offset.CUTS:
        # If systematic errors on each of F and R are at most eps, the
        # violation can shrink by at most 3 eps. Keep the worst setting.
        gaps = [a["F"][tag][0] - 2 * a["R"][tag][1] for a in groups.values()]
        result[tag] = min(gaps) / 3
    return result


def trial_comparison():
    """The ratio of two *expectation* changes cancels a common score multiplier."""
    d = json.loads(bit.OUT.read_text())
    values = {}
    for arm in ("F", "R"):
        rows = [a for a in d["samples"] if a["arm"] == arm]
        assert {(r["phase"], r["link"]) for r in rows} == {
            (i, j) for i in range(2) for j in ("23", "45")
        }
        values[arm] = sum(a["bit"] for a in rows) / len(rows)
    # Four independent panels for each of two arms in each comparison.
    n = 4 * d["copies_per_panel"]
    # Hoeffding on each signed difference uses 2n ranges of size 1/n.
    eps = sqrt(log(4 / 0.01) / n) + 2e-12
    assert values["F"] > eps and values["R"] > eps
    lo = (values["R"] - eps) / (values["F"] + eps)
    hi = (values["R"] + eps) / (values["F"] - eps)
    assert lo < 1 < hi
    return dict(
        mean=values,
        simultaneous_error=eps,
        ratio=[lo, hi],
        minimum_radius_if_identified=sqrt((1 + 3 / (1 - lo)) / 4),
    )


def receipt():
    check_profile()
    data = json.loads(bit.INPUTS.read_text())
    return dict(
        scope="Same names, different copies. Motion of a physical metric is not a supplied measurement.",
        cases=by_entry(data, json.loads(GUIDE.read_text())),
        required_extra_error_per_arm=aperture_limits(data),
        energy_only_control=trial_comparison(),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
