"""Compare whole optical windows with the raw counted-work alternative."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LAB = HERE.parents[6] / "openwave/chamber/line_weights"


def run():
    optical = run_path(str(LAB / "read.py"))
    centre, scores = optical["scores"]()
    assert centre == F(853, 16384)
    bands = {
        n: (f, interval) for n, arm, f, interval, _, _ in scores if arm == "fillable"
    }
    half_width = F(24, 65536)
    red = bands[3][0]
    blue = bands[4][0]
    assert blue == red * F(27, 20) and bands[3][1][0] > 0 and bands[4][1][0] > 0

    # Energies share one positive action times one frequency unit. No spectral
    # profile is supplied inside either band, so use both extreme endpoints.
    def margin(n_blue, n_red):
        return n_blue * (blue - half_width) - n_red * (red + half_width)

    assert margin(3, 4) == F(13, 327680)
    assert margin(4, 5) > 0
    # Least total count with fewer blue events and strictly greater energy
    # over the entire closed pair of windows.
    assert [
        (b, n - b)
        for n in range(2, 8)
        for b in range(1, (n + 1) // 2)
        if margin(b, n - b) > 0
    ] == [(3, 4)]
    assert 2 * (blue + half_width) < 3 * (red - half_width)
    for b, r in [(3, 4), (4, 5)]:
        ratio = b * (blue - half_width) / (r * (red + half_width))
        symmetric = (ratio - 1) / (ratio + 1)
        print(
            f"{b} higher-band versus {r} red: worst difference {margin(b, r)}, minimum ratio {ratio}, independent relative-gain budget {float(100 * symmetric):.5f}%."
        )
    print(
        "Recomputed the positive optical windows on the original Ada/Bea pages. No colour labels are present in the work calibration."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
