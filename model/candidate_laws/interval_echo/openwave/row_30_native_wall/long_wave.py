"""Clock and wavelength records for the first three low lines of two native prefixes."""

import argparse
from hashlib import sha256
import json
from math import acos, asin, cos, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks

from . import long_wave_operator as native
from . import measure as meter


HERE = Path(__file__).resolve().parent
LENGTHS = (18, 20)
SEED = 832040
SCOUT_STEPS = 16384
SCOUT_STEP = 1 / 16
FILTER_TICK = 2**-10
FILTER_WAITS = 2**22
FILTER_PASSES = 4
FILTER_DURATION = FILTER_WAITS * FILTER_TICK
ROUNDING = 1e-11


def select_scout_lines(banks):
    if banks.shape != (SCOUT_STEPS, 3) or not np.all(banks >= 0):
        raise ValueError("An incomplete scout tape cannot assign lines")
    np.testing.assert_array_equal(banks.sum(axis=1), meter.SCAN_SHOTS)
    z = (banks[:, 0] - banks[:, 1]) / meter.SCAN_SHOTS
    fft = abs(np.fft.rfft(np.hanning(SCOUT_STEPS) * z, 2**19))
    freq = 2 * pi * np.fft.rfftfreq(2**19, SCOUT_STEP)
    peaks, _ = find_peaks(fft)
    peaks = peaks[(freq[peaks] > 31) & (freq[peaks] < 34) & (fft[peaks] > 20)]
    logs = np.log(fft[np.array([peaks - 1, peaks, peaks + 1])])
    correction = (logs[0] - logs[2]) / (2 * (logs[0] - 2 * logs[1] + logs[2]))
    return (peaks + correction) * freq[1]


def scout(rng, differences, weight):
    time = SCOUT_STEP * np.arange(SCOUT_STEPS)
    total = float(weight.sum())
    real = np.cos(np.outer(time, differences)) @ weight
    return np.array([
        meter.count(rng, [(total + x) / 2, (total - x) / 2, 1 - total], meter.SCAN_SHOTS)
        for x in real
    ])


def phase_filter(frequency, centre):
    # The zero-output arm of a uniform, coherent local delay counter, repeated
    # without a destructive position read. The geometric sum is exact.
    z = (frequency - centre) * FILTER_TICK / (2 * pi)
    z = (
        np.exp(1j * pi * (FILTER_WAITS - 1) * z)
        * np.sinc(FILTER_WAITS * z)
        / np.sinc(z)
    )
    return z**FILTER_PASSES


def conditional_filter_tail(separation, detuning, source_floor):
    if separation <= 0:
        raise ValueError("An adjacent native line was not resolved")
    target_amplitude = 1 - (detuning * FILTER_DURATION / 2)**2 / 2
    if target_amplitude <= 0:
        raise ValueError("The clock-derived centre cannot admit the intended line")
    outside_amplitude = min(1, pi / (FILTER_DURATION * separation))
    signal = source_floor * target_amplitude**(2 * FILTER_PASSES)
    return min(1.0, outside_amplitude**(2 * FILTER_PASSES) / signal), signal


def clock_counts(rng, gaps, diagonal, host_gate):
    pairs = []
    accepted = float(diagonal.sum())
    for time in (2.0**j for j in range(-4, 5)):
        z = np.exp(1j * time * gaps) @ diagonal
        rows = [
            meter.count(
                rng,
                [
                    host_gate * (accepted + value) / 2,
                    host_gate * (accepted - value) / 2,
                    host_gate * (1 - accepted),
                    1 - host_gate,
                ],
            ).tolist()
            for value in (float(z.real), float(z.imag))
        ]
        pairs.append({"t": time, "counts": rows})
    return pairs


def spatial_counts(rng, density, accepted, host_gate):
    # The two contact parities are read on independent fresh copies.
    bank = []
    wall = float(np.trace(density).real)
    for parity in (0, 1):
        j = np.arange(parity, len(density) - 1, 2)
        total = float(np.sum((density[j, j] + density[j + 1, j + 1]).real))
        cross = float(np.sum(density[j, j + 1].real))
        plus, minus = total / 2 + cross, total / 2 - cross
        bank.append(meter.count(
            rng,
            [
                host_gate * plus,
                host_gate * minus,
                host_gate * (wall - total),
                host_gate * (accepted - wall),
                host_gate * (1 - accepted),
                1 - host_gate,
            ],
        ).tolist())
    # A fresh sharp-address check includes the complete complement.
    held = meter.count(
        rng,
        [
            *(host_gate * density.diagonal().real),
            host_gate * (accepted - wall),
            host_gate * (1 - accepted),
            1 - host_gate,
        ],
    ).tolist()
    return bank, held


def read_phase(banks, pad, originals=meter.SHOTS):
    past = None
    for hold in banks:
        x, y = hold["counts"]
        assert sum(x) == sum(y) == originals and min((*x, *y)) >= 0
        time = hold["t"]
        low, high = meter.phase(x, y, pad(time))
        if past is None:
            this = (low / time, high / time)
        else:
            if (past[1] - past[0]) * time >= pi:
                raise ValueError("Unresolved phase winding")
            multiple = round(((past[0] + past[1]) * time - low - high) / (4 * pi))
            this = (
                max(past[0], (low + multiple * 2 * pi) / time),
                min(past[1], (high + multiple * 2 * pi) / time),
            )
        if this[0] >= this[1]:
            raise ValueError("Clock intervals have no common line")
        past = this
    return list(past)


def read_wave(banks, pad):
    lo = hi = 0.0
    for row in banks:
        assert len(row) == 6 and sum(row) == meter.SHOTS and min(row) >= 0
        n = sum(row[:3])
        pos = meter.interval(row[0], n, pad)
        neg = meter.interval(row[1], n, pad)
        lo += (pos[0] - neg[1]) / 2
        hi += (pos[1] - neg[0]) / 2
    if not -1 < lo < hi < 1:
        raise ValueError("The signed wavelength is unresolved")
    return [pi - acos(lo) - ROUNDING, pi - acos(hi) + ROUNDING]


def check_contact_bench(bench):
    clock = read_phase(bench["clock"]["count_banks"], lambda _: 4 * meter.DRAW_PAD)
    clock = np.asarray(clock) + np.array([-1, 1]) * meter.SIGNED_PHASE_ENERGY_ERROR
    transfer = bench["isolated_transfer_counts"]
    unlike = bench["isolated_unlike_xy"]
    assert len(transfer) == 2 and min(transfer) >= 0 and sum(transfer) == meter.SHOTS
    assert all(len(row) == 3 and min(row) >= 0 and sum(row) == meter.SHOTS for row in unlike)
    assert clock[0] > 0
    hop = [asin(sqrt(v)) for v in meter.interval(transfer[0], meter.SHOTS, meter.DRAW_PAD)]
    cost = [32 * q for q in meter.phase(*unlike, 4 * meter.DRAW_PAD)]
    np.testing.assert_allclose(clock, bench["clock"]["phase_frequency_interval"], atol=ROUNDING, rtol=0)
    np.testing.assert_allclose(meter.divide(hop, clock), bench["exchange_interval"], atol=ROUNDING, rtol=0)
    np.testing.assert_allclose(meter.divide(cost, clock), bench["unlike_interval"], atol=ROUNDING, rtol=0)


def compare_cosine(wave, frequency, bench):
    jlo, jhi = bench["exchange_interval"]
    clo, chi = bench["unlike_interval"]
    klo, khi = wave
    expected = [clo - 2 * jhi * cos(klo), chi - 2 * jlo * cos(khi)]
    correction = [
        frequency[0] - expected[1] - ROUNDING,
        frequency[1] - expected[0] + ROUNDING,
    ]
    # |2J(1-cos k)-J k²| ≤ J k⁴/12. Rationalize the difference between
    # m+J k² and sqrt(m²+2mJ k²) for the second Taylor bound.
    mass_floor = clo - 2 * jhi
    taylor_error = khi**4 * (jhi / 12 + jhi**2 / (2 * mass_floor))
    continuum_allowance = max(map(abs, correction)) + taylor_error + ROUNDING
    return {"bare_cosine_residual": correction, "bare_continuum_allowance": continuum_allowance}


def read_line(line, bench):
    padding = line["proof_allowances"]
    temporal = read_phase(
        line["clock_counts"],
        lambda t: padding["clock_probability"] + t * padding["frequency"] / 2,
    )
    frequency = meter.divide(temporal, bench["clock"]["phase_frequency_interval"])
    wave = read_wave(line["spatial_counts"], padding["spatial_probability"])
    held = line["held_sharp_addresses"]
    assert sum(held) == meter.SHOTS and min(held) >= 0
    left, right = [
        meter.interval(held[i], sum(held[:-3]), padding["spatial_probability"]) for i in (0, -4)
    ]
    return {
        "wave_number": wave,
        "frequency_clock_units": frequency,
        "endpoint_wall_probabilities": [left, right],
        **compare_cosine(wave, frequency, bench),
    }


def require_resolved(lines):
    values = [line["decoded"] for line in lines]
    if (
        len(values) != 3 or not 0 < values[0]["wave_number"][0]
        or values[-1]["wave_number"][1] > 0.5
        or any(
            a["wave_number"][1] >= b["wave_number"][0]
            or a["frequency_clock_units"][1] >= b["frequency_clock_units"][0]
            for a, b in zip(values[:-1], values[1:], strict=True)
        )
    ):
        raise ValueError("Three separated long wavelengths were not resolved")


def panel(n, rng, bench):
    from .length_bound import certify_frame

    host = native.build_sector(n, 0, 4)
    he, hv = native.frame(host, 1)
    hb = certify_frame(host, he, hv, dimers=n, endpoint=0)
    host_value = float(he[0] + host.diagonal_reference)
    # The matched reference herald is a separate opposite-boundary preparation.
    host_prob = float(hv[0, 0] ** 2)
    host_error = float(hb.lines[0].vector_error)
    host_line = tuple(map(float, hb.lines[0].energy))
    host_clock = meter.register(host_value, rng, host_prob, first_power=-10)
    host_pad = max(abs(e - host_value) for e in host_line) + ROUNDING
    host_clock["enclosed_native_interval"] = [
        host_clock["phase_frequency_interval"][0] - host_pad,
        host_clock["phase_frequency_interval"][1] + host_pad,
    ]
    del host, hv

    d = n + 1
    wall = native.build_sector(n, 2, 5)
    values, vectors = native.frame(wall, d)
    wb = certify_frame(wall, values, vectors, dimers=n, endpoint=2)
    projected = vectors[:d]
    initial = projected.T @ projected / d
    gaps = host_value - (values + wall.diagonal_reference)
    bounds = [(host_line[0] - float(hi) - ROUNDING, host_line[1] - float(lo) + ROUNDING)
              for lo, hi in (x.energy for x in wb.lines)]
    # All physical eigenenergies are within a no-alias half period under
    # the specified dyadic counter tick. Positivity and the absolute
    # row-sum bound follow from the native unlike and reference costs.
    world_max = (2 * n + 1) * 33 + n * 32
    assert FILTER_TICK * (world_max + 34) < pi
    scout_tape = scout(rng, gaps, initial.diagonal() * host_prob)
    peaks = select_scout_lines(scout_tape)
    if len(peaks) != d or np.max(abs(peaks - gaps)) >= 0.001:
        raise ValueError("The independent scout did not identify the full separated band")
    off_band_floor = host_line[0] - (wall.diagonal_reference + float(wb.complement_upper))
    output = []
    for i, peak in enumerate(peaks[:3]):
        amplitude = phase_filter(gaps, peak)
        filtered = (amplitude[:, None] * initial) * amplitude.conj()[None, :]
        diagonal = filtered.diagonal().real
        accepted = float(diagonal.sum())
        density = projected @ filtered @ projected.T
        ct = clock_counts(rng, gaps, diagonal, host_prob)
        spatial, held = spatial_counts(rng, density, accepted, host_prob)
        vec_error = float(wb.lines[i].vector_error) + ROUNDING
        overlap_floor = max(0.0, np.linalg.norm(projected[:, i]) - vec_error)**2 / d
        separated = [
            max(0.0, lo - peak, peak - hi)
            for j, (lo, hi) in enumerate(bounds) if j != i
        ]
        separated.append(off_band_floor - peak)
        physical_tail, signal = conditional_filter_tail(
            min(separated), max(abs(peak - e) for e in bounds[i]), overlap_floor
        )
        model_tail = (float(diagonal[:i].sum()) + float(diagonal[i + 1 :].sum())) / accepted
        # Conditional trace distance to the line controls all spatial bins.
        # The temporal meter is diagonal in frequency and uses leakage
        # probability. Two physical leakage allowances cover both the
        # simulated-to-physical comparison and extraction of the line.
        spatial_bias = vec_error + sqrt(model_tail) + 2 * sqrt(physical_tail)
        wall_floor = float(np.trace(density).real) / accepted - spatial_bias
        if wall_floor <= 0:
            raise ValueError("The physical one-wall acceptance is unresolved")
        line = {
            "coarse_clock_frequency": float(peak),
            "clock_counts": ct,
            "spatial_counts": spatial,
            "held_sharp_addresses": held,
            "charge_stock": n,
            "audit_native_frequency_interval": bounds[i],
            "audit_model_omitted_vector_error": vec_error,
            "filter_contamination_upper": physical_tail,
            "filter_acceptance_lower_before_host": signal,
            "proof_allowances": {
                "frequency": max(abs(gaps[i] - e) for e in bounds[i]) + ROUNDING,
                "clock_probability": model_tail + 2 * physical_tail
                    + 4 * meter.DRAW_PAD / (host_prob * accepted),
                "spatial_probability": spatial_bias / wall_floor
                    + 4 * meter.DRAW_PAD / (host_prob * accepted * wall_floor),
            },
        }
        line["decoded"] = read_line(line, bench)
        output.append(line)
    require_resolved(output)
    return {
        "dimers": n,
        "physical_route": list(native.geometry(n)[0]),
        "independently_read_host": host_clock,
        "host_acceptance_lower": (max(0, sqrt(host_prob) - host_error))**2,
        "admitted_wall_configurations": len(wall.walls),
        "excluded_native_line_count_checked": d - len(output),
        "ritz_frame_energy_error": float(wb.ritz_error),
        "lines": output,
    }, scout_tape


def acquire():
    native.check_native_blocks()
    rng = np.random.default_rng(SEED)
    bench = meter.calibrate(rng)
    check_contact_bench(bench)
    rows, arrays = [], {}
    for n in LENGTHS:
        summary, raw = panel(n, rng, bench)
        rows.append(summary)
        arrays[f"wall_{n}"] = raw
    return {
        "protocol_sha256": sha256((HERE / "LONG_WAVE_PROTOCOL.md").read_bytes()).hexdigest(),
        "simulation": "Finite-delay clock and spatial probabilities with a native model-error allowance",
        "bank_originals": meter.SHOTS,
        "scout_originals": meter.SCAN_SHOTS,
        "seed": SEED,
        "bench": bench,
        "prefilter": {"tick": FILTER_TICK, "delays": FILTER_WAITS, "passes": FILTER_PASSES},
        "runs": rows,
    }, arrays


def replay(receipt, scouts, certificate):
    assert receipt["protocol_sha256"] == sha256((HERE / "LONG_WAVE_PROTOCOL.md").read_bytes()).hexdigest()
    assert receipt["bank_originals"] == meter.SHOTS and receipt["scout_originals"] == meter.SCAN_SHOTS
    assert receipt["prefilter"] == {"tick": FILTER_TICK, "delays": FILTER_WAITS, "passes": FILTER_PASSES}
    assert tuple(row["dimers"] for row in receipt["runs"]) == LENGTHS
    assert set(scouts) == {f"wall_{n}" for n in LENGTHS}
    check_contact_bench(receipt["bench"])
    clock = receipt["bench"]["clock"]["phase_frequency_interval"]
    for row, proof in zip(receipt["runs"], certificate["runs"], strict=True):
        n = row["dimers"]
        structure = proof["physical_structure"]
        assert n == structure["dimers"]
        assert row["physical_route"] == structure["ports_with_parked_endpoints"]
        peaks = select_scout_lines(scouts[f"wall_{n}"])
        assert len(peaks) == n + 1
        require_resolved(row["lines"])
        for line, peak, bound in zip(row["lines"], peaks[:3], proof["low_lines"], strict=True):
            assert len(line["held_sharp_addresses"]) == n + 4
            assert abs(line["coarse_clock_frequency"] - peak) < 2e-12
            decoded = read_line(line, receipt["bench"])
            for name, actual in decoded.items():
                np.testing.assert_allclose(actual, line["decoded"][name], atol=2e-11, rtol=0)
            k_lo, k_hi = map(float, bound["wave_number"])
            w_lo, w_hi = meter.divide(list(map(float, bound["frequency"])), clock)
            assert decoded["wave_number"][0] <= k_lo <= k_hi <= decoded["wave_number"][1]
            assert decoded["frequency_clock_units"][0] <= w_lo <= w_hi <= decoded["frequency_clock_units"][1]
            end = float(bound["boundary_correction"][1]) / clock[0]
            remainder = max(map(abs, map(float, bound["beyond_second_order"]))) / clock[0]
            kg = float(bound["frequency_squared_error_upper"]) / clock[0]**2
            assert end + remainder < 7.38e-4 and kg < 0.170
            print(
                n, "dimers", "k", decoded["wave_number"], "omega", decoded["frequency_clock_units"],
                "end shift at most", end, "squared KG error at most", kg, flush=True,
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="Fresh directory for an exploratory acquisition")
    args = parser.parse_args()
    if args.output:
        args.output.mkdir()
        receipt, arrays = acquire()
        (args.output / "long_wave.json").write_text(json.dumps(receipt, indent=2) + "\n")
        np.savez_compressed(args.output / "long_wave_scout.npz", **arrays)
    else:
        receipt = json.loads((HERE / "long_wave.json").read_text())
        certificate = json.loads((HERE / "length_bound.json").read_text())
        with np.load(HERE / "long_wave_scout.npz", allow_pickle=False) as arrays:
            replay(receipt, arrays, certificate)
