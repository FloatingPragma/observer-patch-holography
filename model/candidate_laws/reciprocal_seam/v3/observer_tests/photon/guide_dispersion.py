"""Do the first three standing modes of the added radial guide have equal frequency spacing?"""
import argparse
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from ...spacetime.radial_acquisition import HERE as SPACETIME, SHOTS, TAPS, detector, propagate

HERE = Path(__file__).resolve().parent
TAP_IDS = np.r_[np.arange(8), np.arange(17, TAPS, 17)]
BRIGHTNESS = 0.75
SEED = 2026120229


def frequency_interval(click_differences, error):
    """Cover all single cosine tones in [0, pi] consistent with the tap measurements."""
    readings = np.asarray(click_differences) / SHOTS
    amplitude = readings[0]
    grid = np.linspace(0, pi, 32_769)
    half_cell = (grid[1] - grid[0]) / 2
    possible = grid
    for t, y in zip(TAP_IDS[1:], readings[1:], strict=True):
        # Each measurement and the tap-zero amplitude have error <= error.
        # At the nearest grid point the extra cosine error is <= |A0| * t * half_cell,
        # using the measured A0 in the prediction and bounding its uncertainty separately.
        bound = 2 * error + abs(amplitude) * t * half_cell
        possible = possible[np.abs(y - amplitude * np.cos(t * possible)) <= bound]
    if len(possible) == 0:
        raise ValueError("No measured single-tone frequency within the registered bound")
    return [max(0.0, possible[0] - half_cell), min(pi, possible[-1] + half_cell)]


def measure():
    radial = json.loads((SPACETIME / "radial-acquisition.json").read_text())
    route = radial["selected_shared_receipt_path"]
    n = len(route)
    site = np.arange(1, n + 1)
    modes = np.arange(1, 4)
    profiles = np.sqrt(2 / (n + 1)) * np.sin(np.outer(site, modes) * pi / (n + 1))
    # The added guide implements the same clock dwell and boundaries as the range experiment.
    # Excite one normalized standing profile per preparation and sample only its endpoints.
    endpoint_response = propagate([(i, i + 1) for i in range(n - 1)], n, range(n))
    guide = endpoint_response[TAP_IDS][:, [0, -1], :] @ profiles
    # An ideal equal-spacing control has the same spatial profiles, brightness and detector.
    linear = np.cos(TAP_IDS[:, None] * modes * 0.3)[:, None, :] * profiles[[0, -1]]
    rng = np.random.default_rng(SEED)
    error = sqrt(log(2 * 2 * 2 * len(modes) * len(TAP_IDS) / 0.01) / SHOTS)
    results = {}
    for instrument, signals in (("added_range_guide", guide), ("equal_spacing_control", linear)):
        endpoints = []
        for side, receiver in enumerate((route[0], route[-1])):
            counts, bands = [], []
            for k in range(len(modes)):
                contrast, _ = detector(signals[:, side, k], BRIGHTNESS, rng)
                differences = np.rint(SHOTS * contrast).astype(int).tolist()
                counts.append(differences)
                bands.append(frequency_interval(differences, error))
            first, second, third = bands
            curvature = [third[0] - 2 * second[1] + first[0], third[1] - 2 * second[0] + first[1]]
            if (curvature[0] <= 0 <= curvature[1]) != (instrument == "equal_spacing_control"):
                raise ValueError("Measured spectrum failed its prespecified discriminating check")
            endpoints.append({"receiver": receiver, "mode_click_differences": counts,
                              "frequency_intervals_radians_per_tap": bands,
                              "second_frequency_difference_interval_radians_per_tap": curvature})
        results[instrument] = endpoints
    return {"route": route, "modes": modes.tolist(), "tap_ids": TAP_IDS.tolist(),
            "independent_copies_per_reference_sign_per_sample": SHOTS,
            "seed": SEED, "simultaneous_99_contrast_halfwidth": error,
            "test": "The three spatial harmonics of a homogeneous nondispersive one-dimensional "
                    "branch have zero second frequency difference, allowing a common frequency "
                    "offset and uniform time-unit rescaling.",
            "domain": "Separate standing-mode calibrations at both ends of the added nine-site "
                      "guide used in the range measurement. Each declared standing preparation "
                      "is a single cosine with a common launch phase in the sampled Nyquist band. "
                      "The readouts are independent balanced click contrasts. The equal-spacing "
                      "control tests the same inference. Native v3 radiation and electromagnetic "
                      "polarization require their own measurements.",
            "results": results}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    results = measure()
    if args.verify:
        if results != json.loads((HERE / "guide-dispersion.json").read_text()):
            raise ValueError("Recorded endpoint spectrum differs")
    else:
        print(json.dumps(results, indent=2))
