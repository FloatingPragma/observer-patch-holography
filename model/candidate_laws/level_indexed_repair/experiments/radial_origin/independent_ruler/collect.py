"""Mount the independently calibrated ruler and localized interaction on fresh copies."""

import argparse
import cmath
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
OUTER = HERE.parents[1] / "outer_binding"
sys.path.insert(0, str(OUTER))
from acquire import CHAMBER, GAIN, capture, decode, localized_words, response_words  # noqa: E402

WIDE = (16, 36, 64, 144)
NARROW = (16, 24, 32, 48)


def quadrature(first, second, profile):
    """Apply inverse grating, swap, grating, swap to the first localized mode."""
    k = (1.5 if profile == "rescaled" else 1) / 256
    offset = 0.37 if profile == "rescaled" else 0.125
    positions = np.array([first, second], dtype=float) / 16
    if profile == "warped":
        positions **= 2
    grating = np.array([cmath.exp(1j * (offset + k * x)) for x in positions])
    state = np.array([1, 0]) * grating.conjugate()
    state = (state[::-1] * grating)[::-1]
    return round(float(state[0].imag) * GAIN)


def acquire():
    prefix = json.loads((CHAMBER / "books.json").read_bytes())
    profiles = {}
    arms = []
    r = np.arange(1, 4096, dtype=float) / 16
    steep = response_words(256 + 1 / 256 - 1 / r**2, -128, NARROW)
    for old in (a for a in prefix["arms"] if a["label"] == "original"):
        level = old["level"]

        def paid(codes):
            result = capture(level, codes, old["books"])
            assert all(decode(book) == codes for book in result["books"].values())
            return result

        for profile in ("linear", "warped", "rescaled"):
            words = [quadrature(i, i + 1, profile) for i in range(1, 161)]
            profiles[f"{level}/{profile}"] = paid(words)
        for label, sites, profile, energies in (
            ("original", WIDE, "linear", localized_words(1, 0, WIDE)),
            ("steeper", NARROW, "linear", steep),
            ("warped", NARROW, "warped", steep),
            ("shifted", WIDE, "rescaled", localized_words(1, 3, WIDE)),
        ):
            gaps = [quadrature(sites[0], x, profile) for x in sites[1:]]
            arms.append(
                dict(
                    label=label,
                    calibration=f"{level}/{profile}",
                    **paid(gaps + energies),
                )
            )
    return dict(calibrations=profiles, arms=arms)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    result = acquire()
    dest = HERE / "books.json"
    if args.write:
        dest.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads(dest.read_bytes())
    print("Verified all eight work acquisitions and six independent calibration books.")
