"""Constructive native-clock/cosmic-epoch identifiability controls."""

import argparse
from fractions import Fraction as Q
import json
import math

import numpy as np
from scipy.integrate import quad

from . import measure as model


def age(z):
    # An explicitly supplied dimensionless illustration, not astronomical data.
    return quad(
        lambda a: a**0.5 / math.sqrt(0.3 + 0.7 * a**3),
        0,
        1 / (1 + z),
        epsabs=1e-12,
        epsrel=1e-12,
    )[0]


def targets(clock):
    phase = clock["settings"]["8"]["phase_per_appointment_interval_rad"]
    rows = []
    for name, eta, birth in [
        ("slow_slots", 0.01, 1.0),
        ("fast_slots", 0.0001, 1.0),
        ("changed_epoch", 0.01, 3.0),
    ]:
        for z in [1.0, 0.75, 0.5, 0.25, 0.0]:
            elapsed = max(0.0, age(z) - age(birth))
            lo = max(0, math.floor(elapsed / (3 * phase[1] * eta)))
            hi = max(0, math.floor(elapsed / (3 * phase[0] * eta)))
            central = max(0, math.floor(elapsed / (3 * math.pi / 2 * eta)))
            assert hi <= max(model.LEVELS)
            rows.append(
                dict(
                    embedding=name,
                    supplied_H0_over_native_gap=eta,
                    supplied_birth_redshift=birth,
                    redshift=z,
                    elapsed_H0_time=elapsed,
                    central_completed_sweeps=central,
                    clock_calibration_sweep_interval=[lo, hi],
                )
            )
    return rows


def forward(data, levels):
    words, _, _, operators, _, original, repaired, relay, _, _ = data
    delta = np.array([round(x * model.GRID) for x in repaired - original], np.int64)
    values = {}
    for sweep in range(max(levels) + 1):
        if sweep in levels:
            error = Q((1 + 3 * sweep) * len(words), 2 * model.GRID)
            d = model.exact_dot(delta, relay[:, 4], model.GRID)
            values[sweep] = [d - error, d + error]
        if sweep < max(levels):
            for w, v in operators:
                delta = ((w + v) @ delta + 64) // 128
    return values


def run():
    data = model.setup()
    history = json.loads((model.HERE / "results.json").read_text())
    rows = targets(history["clock"])
    levels = {
        i
        for r in rows
        for i in range(
            r["clock_calibration_sweep_interval"][0],
            r["clock_calibration_sweep_interval"][1] + 1,
        )
    }
    values = forward(data, levels)
    for row in rows:
        lo, hi = row["clock_calibration_sweep_interval"]
        low = min(values[n][0] for n in range(lo, hi + 1))
        high = max(values[n][1] for n in range(lo, hi + 1))
        row["third_contact_relay_contrast_interval"] = [str(low), str(high)]
        row["third_contact_relay_contrast_interval_float"] = [float(low), float(high)]
    at_zero = {row["embedding"]: row for row in rows if row["redshift"] == 0}
    assert (
        at_zero["slow_slots"]["third_contact_relay_contrast_interval_float"][0]
        > at_zero["fast_slots"]["third_contact_relay_contrast_interval_float"][1]
    )
    return dict(
        scope="Different cosmic embeddings of the identical native shared-record law. No ACT input, fit, or native stress conversion.",
        supplied_background=dict(
            Omega_m=0.3,
            Omega_Lambda=0.7,
            curvature=0,
            use="Dimensionless illustration only",
        ),
        clock_observable="Ordinary seam return probability (1+cos phase)/2, with native gap one.",
        local_likelihood_ratio_between_embeddings=1,
        cosmic_ratio_measured_by_this_protocol=None,
        first_unsupported_population_statement="The observed cosmic epoch fixes the number of native source appointments, through H(z)/native_clock_gap and the preparation epoch. Neither is read by this finite protocol.",
        source_observable="Third-contact relay probability, repaired minus original, on fresh endpoint copies; dimensionless.",
        rows=rows,
        ACT_ten_band_prediction=[None] * 10,
        ACT_prediction_boundary="The protocol supplies no cosmic appointment map or regional stress map for this relay reader. Its stationary flag equal-time power multiplier is one; the measured lag covariance cannot be substituted for cosmological growth.",
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    out = run()
    path = model.HERE / "embeddings.json"
    if args.write:
        path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    else:
        assert json.loads(path.read_text()) == out
    print(
        "Native identifiability: three cosmic embeddings, identical local likelihood; disjoint present relay forecasts."
    )


if __name__ == "__main__":
    main()
