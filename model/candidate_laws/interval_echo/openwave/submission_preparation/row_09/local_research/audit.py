"""Independent small-clock and phase-origin checks for the local experiment."""

import argparse
from math import pi, sqrt
from pathlib import Path
import sys

import numpy as np

import clock as window


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "confirmation"))
import run as confirmation


def explicit_clock(instrument):
    """Form all 625 outcomes of four five-period registers directly from paths."""
    labels, origin = 5, 0.417
    guide = instrument.apparatus.Guide(3, "native")
    ticks = np.indices((labels,)*4)
    powers = np.array([
        np.linalg.matrix_power(guide.r, t)[-1]
        for t in range(4 * (labels - 1) + 1)
    ])
    total_tick = ticks.sum(axis=0)
    history = powers[total_tick] * np.exp(2j * pi * origin * total_tick[..., None] / labels)
    calculated = np.fft.ifftn(history, axes=(0, 1, 2, 3))
    accounted = float(np.sum(abs(calculated)**2))
    assert abs(accounted - 1.0) < 4e-15
    discrepancies = []
    for j in range(labels):
        phase = 2 * pi * (j + origin) / labels
        count = np.arange(labels)
        f = lambda angle: np.mean(np.exp(1j * count * angle))**4
        ann = guide.receiver * np.array([f(phase - p) for p in guide.phi])
        cre = guide.receiver.conj() * np.array([f(phase + p) for p in guide.phi])
        expected = (guide.modes.conj() @ ann + guide.modes @ cre) / 2
        discrepancies.append(float(np.linalg.norm(expected - calculated[j, j, j, j])))
    error = max(discrepancies)
    assert error < 4e-15
    return len(calculated.reshape(-1, 6)), error


def sampled_origin_guards(instrument):
    maxima = {}
    for n in (21, 23, 45):
        guide = instrument.apparatus.Guide(n, "native")
        bounds = {
            "independent_phase_centers": guide.phi,
            "light_count": int(sum(guide.phi < 0.0125)),
            "lower_and_upper_parent_cutoff_phase": [0.0125, 0.0125],
        }
        chosen = window.plan(bounds)["labels"]
        for labels in (chosen, 2 * chosen):
            ideal = window.uniform_band(bounds, guide, labels)
            light = bounds["light_count"]
            for origin in np.linspace(0, 1, 65)[:-1]:
                rows = window.fixed_readout(labels, origin, 0.0125)
                ann = guide.receiver * instrument.apparatus.aperture(
                    rows[:, None] - guide.phi, labels
                )
                bright = float(np.linalg.norm(ann[:, light:]))
                singular = float(np.linalg.svd(ann[:, :light], compute_uv=False)[-1])
                assert bright <= ideal["all_offsets_off_band_amplitude_bound"]
                assert singular >= ideal["all_offsets_light_amplitude_lower"] - 1.0e-14
            maxima[n] = chosen
    return maxima


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rer", type=Path, default=confirmation.default_checkout())
    args = parser.parse_args()
    sys.path.insert(0, str(args.rer.resolve()))
    import instrument

    count, error = explicit_clock(instrument)
    print(f"{count} literal Fourier-path outcomes summed, maximum diagonal discrepancy {error:.8g}")
    print(f"Independent sampled-origin guards on 64 shifts and two resolutions {sampled_origin_guards(instrument)}")


if __name__ == "__main__":
    main()
