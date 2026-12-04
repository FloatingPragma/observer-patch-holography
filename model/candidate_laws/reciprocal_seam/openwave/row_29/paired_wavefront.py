"""Resolve the transverse translation of two waves with equal frequency and axial group velocity."""

import argparse
from copy import deepcopy
from fractions import Fraction
import json
from pathlib import Path

from ..receipts import matches
from ..row_04.phase_domain import APERTURE_SHA256, require
from .finite_pulse import STEP
from .spatial_carrier import camera_charts, magnetic_records, prepare_wave, source


OUT = Path(__file__).with_name("paired-wavefront.json")
# Twice the real part and 2/sqrt(3) times the imaginary part of exp(i*j*pi/3).
SIXTH = ((2, 0), (1, 1), (-1, 1), (-2, 0), (-1, -1), (1, -1))
OFFSETS = {"source_phase": (0, 0), "axial": (1, 0), "oblique": (0, 1),
           "perpendicular": (1, -2), "six_rows_back": (0, -6)}
# These integer loop counts set the real part of B1/B0 exactly to cos(omega).
# 13^2 / 168 bounds the opposite-frequency leakage before any receiver is read.
PROMPT = 27
DELAYED = (-15, 13)


def product(a, b):
    """Complex multiplication in the basis (1, i sqrt(3))."""
    return a[0]*b[0] - 3*a[1]*b[1], a[0]*b[1] + a[1]*b[0]


def character(offset, mode):
    u, v = offset
    a, b = SIXTH[(3*u + mode*v) % 6]
    return Fraction(a, 2), Fraction(b, 2)


def response(waits, direction):
    """Magnetic contrast after the prompt and delayed signed current bookings."""
    earlier = (Fraction(0), Fraction(0))
    present = (Fraction(-16*PROMPT), Fraction(0))
    yield present
    for t in range(1, waits):
        later = tuple(Fraction(10, 9)*x - y for x, y in zip(present, earlier, strict=True))
        if t == 1:
            later = (later[0] - 16*DELAYED[0], later[1] - direction*16*DELAYED[1])
        earlier, present = present, later
        yield present


def acquire(chart, prep, blank, receivers, origin, mode, direction):
    """Repeat each quadrature with one charged stock and subtract its measured parked reference."""
    parked, stocks, routes, _ = prep
    waits = len(blank)
    weights = {uv: SIXTH[(3*(uv[0]-origin[0]) + mode*(uv[1]-origin[1])) % 6] for uv in chart.faces}
    indices = {uv: i for i, uv in enumerate(chart.faces)}
    by_quadrature = []
    for q in (0, 1):
        field = prepare_wave(chart, parked, stocks, routes, {uv: PROMPT*w[q] for uv, w in weights.items()})
        first = next(magnetic_records(field, chart, 1))
        delayed = {uv: product(w, (DELAYED[0], direction*DELAYED[1]))[q] for uv, w in weights.items()}
        field = prepare_wave(chart, field, stocks, routes, delayed)
        readings = [first, *magnetic_records(field, chart, waits-1, initial=first)]
        by_quadrature.append({key: [on[indices[uv]] - off[indices[uv]]
                                   for on, off in zip(readings, blank, strict=True)]
                              for key, uv in receivers.items()})
    return {key: list(zip(by_quadrature[0][key], by_quadrature[1][key], strict=True)) for key in receivers}


def serialized(words):
    return [[str(a), str(b)] for a, b in words]


def temporal_readout(traces, depths):
    """Resolve the two temporal branches from measured samples at the reference face."""
    if min(depths[k] for k in ("source_phase", "axial", "oblique")) < 3:
        return None
    initial, following, third = traces["source_phase"][:3]
    require(initial[1] == 0 and initial[0] and following[0], "The phase reference is singular")
    c = (third[0] + initial[0])/(2*following[0])
    require(c == following[0]/initial[0] == Fraction(5, 9), "The two receiver estimates of frequency differ")
    relative = following[1]/initial[0]
    ratio2 = 3*relative**2/(1-c*c)
    held = 0
    for key, words in traces.items():
        length = min(len(words), depths[key])
        for t in range(2, length):
            forecast = tuple(2*c*x-y for x, y in zip(words[t-1], words[t-2], strict=True))
            require(forecast == words[t], "The measured temporal branches fail a held seam comparison")
            if key != "source_phase" or t > 2:
                held += 1
    return {"cosine_from_local_samples": str(c), "squared_ratio_of_quadrature_to_sine": str(ratio2),
            "dominant_temporal_sign": 1 if relative > 0 else -1, "held_complex_reports": held}


def observe(chart, origin):
    levels = chart.interiors()
    stations = {key: (origin[0]+u, origin[1]+v) for key, (u, v) in OFFSETS.items()}
    receivers = {key: uv for key, uv in stations.items() if uv in chart.faces}
    depths = {key: max(i for i, s in enumerate(levels) if uv in s) for key, uv in receivers.items()}
    # One sample past the common interior tests extension across the finite boundary.
    waits = min(depths[k] for k in ("source_phase", "axial", "oblique")) + 1
    prep = source(chart)
    blank = list(magnetic_records(deepcopy(prep[0]), chart, waits))
    records = []
    for mode in (1, 2):
        for direction in (1, -1):
            traces = acquire(chart, prep, blank, receivers, origin, mode, direction)
            expected = list(response(waits, direction))
            for key, measured in traces.items():
                phase = character(OFFSETS[key], mode)
                for t in range(min(waits, depths[key])):
                    require(measured[t] == product(phase, expected[t]), "Held native phase contradicts the wave")
            records.append({"phase_sixths": [3, mode], "delayed_turn": direction,
                            "resolved_time_branches": temporal_readout(traces, depths),
                            "measured": {key: serialized(trace) for key, trace in traces.items()}})
    return {"stations": {key: {"uv": list(uv), "rim": list(chart.faces[uv]) if key in receivers else None,
                                "full_neighborhood_updates": depths.get(key, 0)} for key, uv in stations.items()},
            "last_free_wait_after_delayed_booking": waits-1, "trials": records}


def folded_spectrum():
    """The squared curl frequency at zero and half a longitudinal turn on a six-row instrument."""
    spectra = {}
    for axial in (0, 3):
        spectra[axial] = [6 - SIXTH[axial][0] - SIXTH[k][0] - SIXTH[(axial-k) % 6][0] for k in range(6)]
    # The imaginary parts of the three bond phases give the two exact symbol derivatives,
    # in units of sqrt(3). At (pi, beta) they coincide for beta=pi/3 and 2*pi/3.
    slopes = [[SIXTH[3][1] + SIXTH[(3-k) % 6][1], SIXTH[k][1] - SIXTH[(3-k) % 6][1]] for k in (1, 2)]
    require(spectra[0] == [0, 2, 6, 8, 6, 2] and spectra[3] == [8]*6, "Invalid six-row spectrum")
    require(slopes == [[1, 0], [1, 0]], "The two carriers have different signed group velocity")
    cos_omega = 1 - spectra[3][1]*STEP**2/2
    require(2*cos_omega + Fraction(DELAYED[0], PROMPT) == cos_omega, "Residual in-phase mismatch")
    ratio2 = 3*Fraction(DELAYED[1], PROMPT)**2/(1-cos_omega**2)
    # For B1/B0 = cos(omega) + i r sin(omega), the two modal amplitudes
    # are proportional to 1+r and 1-r. Compare the squared rational quantities.
    require(1 < ratio2 < Fraction(671, 669)**2, "Opposite signed frequency exceeds 1/670 in amplitude")
    return {"curl_eigenvalues_at_zero_axial_phase": spectra[0], "curl_eigenvalues_at_half_turn": spectra[3],
            "gradient_at_the_two_carriers_in_sqrt3_units": slopes, "cosine_per_field_step": "5/9",
            "prompt_loop_multiplier": PROMPT, "delayed_loop_multiplier_in_quadrature_basis": list(DELAYED),
            "squared_ratio_of_quadrature_to_sine": str(ratio2), "opposite_to_dominant_amplitude_below": "1/670",
            "positive_frequency_axial_group_speed_squared_in_chart_units":
                str(3*STEP**4 / (4*(1-cos_omega**2)))}


def result():
    camera, charts = camera_charts()
    # Choose the lexicographically first held triangle with complete one-step neighborhoods
    # using the archived wiring alone. Use precisely its addresses on both preparations.
    interior = charts["archived_enrollment"].interiors()[1]
    origin = min((u, v) for u, v in interior if (u+1, v) in interior and (u, v+1) in interior)
    observed = {name: observe(chart, origin) for name, chart in charts.items()}
    for chart in observed.values():
        a, b = [trial["measured"] for trial in chart["trials"] if trial["delayed_turn"] == 1]
        require(all(a[key][0] == b[key][0] for key in ("source_phase", "axial")),
                "The two inputs disagree on the initial axial calibration")
        x, y = a["oblique"][0], b["oblique"][0]
        require(x[1] == y[1] and x[0] != y[0], "The held station cannot discriminate the two inputs")
        chart["strict_real_contrast_error_per_prompt_loop_for_one_held_sample"] = str(
            abs(Fraction(x[0])-Fraction(y[0]))/(2*PROMPT))
    return {"aperture_sha256": APERTURE_SHA256, "manifest_sha256": camera["manifest_sha256"],
            "complex_readout": "real bank + i sqrt(3) times imaginary bank, on matched charged preparations",
            "first_sample": "after one field step, before the delayed bank; subsequent samples are free",
            "spectrum": folded_spectrum(), "charts": observed}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    record = result()
    if args.verify:
        require(matches(OUT, record), "Different paired wavefront records")
        print("Verified both transverse phases of the frequency- and velocity-matched waves.")
    else:
        print(json.dumps(record, indent=2))
