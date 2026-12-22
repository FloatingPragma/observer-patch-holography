"""Test intrinsic and record-conditioned charged spectra using an identical native service."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from . import detector as d

HERE = Path(__file__).resolve().parent
SEEDS = (9248753, 9248754)


def frequencies(circuit, cadence, rng):
    short, long = max(cadence, 64), 4096
    samples = []
    for j in range(3):
        reads = []
        for t in (short, long):
            a = circuit.transfer(t, cadence)[j, j]
            h = circuit.transfer(t, cadence, "host")[j, j]
            reads.append(d.quadratures(h, a, rng, d.PILOTS))
        phases = np.array([np.angle(d.amp(row)) for row in reads])
        radii = []
        for row in reads:
            value = abs(d.amp(row))
            if value <= np.sqrt(2) * d.radius(d.PILOTS):
                break
            radii.append(np.arcsin(np.sqrt(2) * d.radius(d.PILOTS) / value))
        result = {"tag": j, "short_long_XY": reads, "resolved": False}
        if len(radii) == 2:
            lo, hi = (phases[0] - radii[0]) / short, (phases[0] + radii[0]) / short
            first = np.ceil((long * lo - phases[1] - radii[1]) / (2 * np.pi))
            last = np.floor((long * hi - phases[1] + radii[1]) / (2 * np.pi))
            if first == last:
                measured = 64 * (phases[1] + 2 * np.pi * first) / long
                half = 64 * radii[1] / long
                result.update(
                    {
                        "resolved": True,
                        "chart_frequency": measured,
                        "interval": [measured - half, measured + half],
                        "winding": int(first),
                        "principal_block_domain": [
                            -np.pi * 64 / short,
                            np.pi * 64 / short,
                        ],
                    }
                )
        samples.append(result)
    return samples


def rank_control(rng):
    trace, records = [], []
    for n in d.TURNS:
        readings = [
            d.quadratures(np.exp(2j * np.pi * k * n / 3), 1, rng) for k in range(3)
        ]
        trace.append(sum(d.amp(v) for v in readings) / 3)
        records.append(readings)
    s = np.linalg.svd(
        np.array([[trace[i + j] for j in range(3)] for i in range(3)]), compute_uv=False
    )
    return {
        "trace_inputs": records,
        "singular_values": s.tolist(),
        "resolved_trace_frequencies": int(
            np.sum(s > 3 * np.sqrt(2) * d.radius(d.SHOTS))
        ),
    }


def setting_controls(circuit, shifted, rechart, a, rng):
    output = {}
    v = np.linalg.eigh(np.outer(a, a.conjugate()))[1][:, 0]
    for name, setting in (
        ("fixed", circuit),
        ("passive_rechart", rechart),
        ("active_path_delay", shifted),
    ):
        r = {
            "direct_orthogonal_pilot": d.quadratures(
                np.vdot(v, setting.transfer(1024, 0) @ v), 1, rng
            ),
            "axial_active_path_pilot_64": d.quadratures(
                np.vdot(a, setting.transfer(64, 0, "host") @ a), 1, rng
            ),
            "host_frequencies_cadence_64": frequencies(setting, 64, rng),
        }
        # A recoded station reads in the same physical coordinates after changing its frame.
        r["coherent_64"] = [
            d.quadratures(z, 1, rng) for z in setting.transfer(64, 0).ravel()
        ]
        output[name] = r
    return output


def opportunities(bits, t):
    if t == 0:
        return 0
    n, last = divmod(t - 1, sum(bits))
    return n * len(bits) + int(np.flatnonzero(np.cumsum(bits) == last + 1)[0]) + 1


def coincident_loops(route, circ, axis, rng):
    from model.experiments.mamenas_visser_family_measurements.electron_prediction.identity import (
        __main__ as identity,
    )
    from model.experiments.mamenas_visser_family_measurements.gauge_symmetry.__main__ import (
        actions,
    )

    basis = np.column_stack([circ, axis, circ.conjugate()])
    loop = identity.spatial_controls(0, 0, actions(), basis)["turn_2pi"]
    settings = {
        "material_2pi_X": np.vdot(circ, loop["canonical_vector"] @ circ).real,
        "spin_lift_2pi_X": np.vdot(circ, loop["geometric_spinor"] @ circ).real,
        "charge_minus_flux_positive_Y": np.exp(-1j * np.pi / 3).imag,
        "charge_minus_flux_negative_Y": np.exp(1j * np.pi / 3).imag,
        "zero_flux_Y": 0.0,
    }
    result = {}
    for b in (0, 1):
        row = {}
        for i, j in d.PAIRS:
            out = (
                d.pulse(i, j, np.pi / 2).conj().T
                @ route.transfer(d.SPACING, b)
                @ d.pulse(i, j, 0)[:, i]
            )
            probs = abs(out) ** 2
            banks = {}
            for setting, mean in settings.items():
                pointer = np.clip([(1 + mean) / 2, (1 - mean) / 2], 0, 1)
                raw = d.draw(
                    rng, d.SHOTS, [*(probs[:, None] * pointer).ravel(), 1 - probs.sum()]
                )
                plus, minus = raw[2 * j : 2 * j + 2]
                n = int(plus + minus)
                if n:
                    value = (plus - minus) / n
                    e = d.radius(n)
                    interval = [max(-1, value - e), min(1, value + e)]
                else:
                    interval = None
                banks[setting] = {
                    "tag0_to2_each_plus_minus_then_refused": raw.tolist(),
                    "converted_cohort_interval": interval,
                }
            row[f"{i},{j}"] = banks
        result[str(b) if b else "deferred"] = row
    return result


def run():
    inputs = d.enrolled()
    source = json.loads((d.prior.HERE / "results.json").read_bytes())
    clocks = d.prior.appointments()
    if (
        clocks != source["clock_words"]
        or source["census_sha256"]
        != hashlib.sha256(d.prior.CENSUS.read_bytes()).hexdigest()
    ):
        raise ValueError("source census or accepted clock changed")
    rngs = [np.random.default_rng(s) for s in SEEDS]
    loop_rngs = [np.random.default_rng(s + 40) for s in SEEDS]
    data = {}
    for key in ("L13", "L12"):
        a, service, circ, axis, pilot = inputs[key]
        if (
            pilot["minus_aa_bb_ab"]
            != source["runs"][key]["selector_stock"]["minus_aa_bb_ab"]
        ):
            raise ValueError("source selector differs")
        u = np.vdot(circ, service @ circ)
        route = d.Circuit(a, service, circ, axis)
        shifted = d.Circuit(a, service, circ, axis, delay=d.DELAY)
        rechart = d.Circuit(a, service, circ, axis, frame=d.RECHART)
        stations = []
        for rng, bits, loop_rng in zip(rngs, clocks, loop_rngs, strict=True):
            p, angle, error, book = d.calibrate(a, u, rng)
            measures = {}
            for b in d.CADENCES:
                label = str(b) if b else "deferred"
                measures[label] = d.spectrometer(route, p, angle, error, b, rng)
                if b:
                    measures[label]["conditional_frequencies"] = frequencies(
                        route, b, rng
                    )
            phase_current = {}
            for b in (0, 1, 64):
                matrix = route.transfer(d.SPACING, b)
                phase_current[str(b) if b else "deferred"] = {
                    "coherent": d.current(matrix, rng, False),
                    "intermediate_tag_record": d.current(matrix, rng, True),
                }
            stations.append(
                {
                    "calibration": book,
                    "regimes": measures,
                    "current": phase_current,
                    "coincident_loops": coincident_loops(route, circ, axis, loop_rng),
                    "clock_opportunities": {
                        str(n * d.SPACING): opportunities(bits, n * d.SPACING)
                        for n in d.TURNS
                    },
                    "controls": setting_controls(route, shifted, rechart, a, rng),
                    "three_independent_line_control": rank_control(rng),
                }
            )
        data[key] = {"selector_stock": pilot, "stations": stations}
    return {
        "schema": "oph.mv.charged.record_cadence.v1",
        "protocol_sha256": hashlib.sha256(
            (HERE / "PROTOCOL.md").read_bytes()
        ).hexdigest(),
        "coincidence_protocol_sha256": hashlib.sha256(
            (HERE / "COINCIDENCE_PROTOCOL.md").read_bytes()
        ).hexdigest(),
        "census_sha256": source["census_sha256"],
        "common_service_stock": source["stock_bookings"]["64"],
        "station_seeds": list(SEEDS),
        "clock_words": clocks,
        "quadrature_shots": d.SHOTS,
        "calibration_shots": d.PILOTS,
        "signed_mean_radius": d.radius(d.SHOTS),
        "calibration_radius": d.radius(d.PILOTS),
        "data": data,
    }


def clean(obj):
    if isinstance(obj, dict):
        return {k: clean(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [clean(x) for x in obj]
    if isinstance(obj, (float, np.floating)):
        return round(float(obj), 12)
    return obj


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    text = json.dumps(clean(run()), separators=(",", ":"), allow_nan=False) + "\n"
    path = HERE / "results.json"
    if args.check:
        if path.read_text() != text:
            raise SystemExit("Charged spectral and current histories differ.")
        print("Both stations reproduced all spectral, current and calibration records.")
    else:
        path.write_text(text)
        print(path)


if __name__ == "__main__":
    main()
