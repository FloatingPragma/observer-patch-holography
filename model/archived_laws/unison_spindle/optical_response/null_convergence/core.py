"""Opposite volume changes with an exactly flat central ball."""

from fractions import Fraction as F
import json

from flint import ctx

from . import bounds


def certificate(h=F(1, 2)):
    """Use a fixed central radius h L, a compressed outer interval and exact arithmetic."""
    if not 0 <= h < 1:
        raise ValueError("the shell needs positive width")
    scale = 1 / (1 - F(h))
    a, b = bounds.A, bounds.B
    assert (a, b) == (13, 3072)
    # Multiply the constant, single and double radial derivative
    # terms by 1, scale and scale squared respectively.
    d, D, M, N, g = F(1, 8), 6, F(5, 24), F(8, 9), 4
    slow = (
        scale**2 * a * (a - 2) / 12
        - 2
        - 2 * scale * a * d
        - 9 * d * (2 + scale * a * M)
    )
    fast = (
        scale**2 * b * (b - 2) / 12
        - 70
        - 2 * scale * b * D
        - 9 * (D * (2 + scale * a * M) + (d + D) * scale * b * N)
        - 9 * 32
        - 3 * g * (18 + scale * b)
        - 27 * g * (2 + d + D + scale * (a * M + b * N))
    )
    original = bounds.certificate()
    for value, base in zip((slow, fast), original["null_coefficients"], strict=True):
        assert value >= scale**2 * F(base) > 0
    delta = F(1, 72)
    volume = 3 * (delta / (a + 2) - (F(4, 9) + delta) / b) / scale
    assert volume == F(original["volume_change_floor"]) / scale
    return dict(
        core_fraction=str(h),
        null_coefficients=[str(slow), str(fast)],
        volume_change_floor=str(volume),
        protected_duration_over_L=str(2 * h),
    )


def run():
    archive = bounds.HERE.parent
    L = json.loads((archive / "radar.json").read_text())["L"]
    assert 0 < L < 50
    data = json.loads((archive / "sampling.json").read_text())["cases"]
    counts = {}
    with ctx.workprec(128):
        grid = bounds.grid()
        for key, record in data.items():
            if not key.startswith("L3-"):
                continue
            last = 64 + sum(record["65+"]["parity"][i] for i in ("train", "test"))
            assert (65 + last) / 2 - 44.5 >= 11.5
            for label in bounds.CUTS:
                bounds.angular_bounds(grid, record[label]["parity"]["coeff"])
            counts[key] = len(bounds.CUTS)
    return dict(wall_cuts_checked=counts, one_way_input=L, **certificate())


if __name__ == "__main__":
    (bounds.HERE / "core.json").write_text(json.dumps(run(), indent=1) + "\n")
