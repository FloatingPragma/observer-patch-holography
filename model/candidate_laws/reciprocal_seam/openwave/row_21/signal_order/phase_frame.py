"""Recover a moving optical frame from free Reciprocal Seam face readings."""

import argparse
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
import json
from math import acos, ceil, log, sqrt, tau
from pathlib import Path

import numpy as np

from ...receipts import matches
from ...row_29.finite_pulse import STEP
from ...row_29.screen_field import local_transfer
from ...row_29.spatial_carrier import camera_charts
from ...row_29.wave_clock import circulation_field, magnetic_step, neutral_range, tangent


OUT = Path(__file__).with_name("phase-frame.json")
PERIODS = (64, 128, 256, 512)
FRAMES = ((4, 1, 2), (9, 4, 6), (9, 1, 3), (1, 9, 3))
PROBES = ((2, 1), (-2, -1), (1, 2), (3, -1))
STATIONS = (0, 1, -3, -2, -1, 2, 3)  # signed sixteenths of the longitudinal period
H = float(STEP)
MIN_CIRCUITS = 2**24
C = H * sqrt(2)  # primitive longitudinal face translations per update


@cache
def calibration():
    camera, charts = camera_charts()
    transfer = local_transfer(charts["archived_enrollment"])
    offsets = np.array(transfer["source_offsets"], dtype=int)
    stencil = np.array(transfer["signed_transfer_rows"][-1], dtype=int)
    _, covariance, _ = neutral_range()
    q = np.asarray(covariance.tolist(), dtype=float)*4.5
    recovered = (offsets.T * stencil) @ offsets / 2
    if not np.array_equal(recovered, q) or not np.array_equal(q, [[2, -1], [-1, 2]]):
        raise ValueError("The material range and signed field impulse give different metrics")
    return camera["manifest_sha256"], transfer["origin_rim"], offsets, stencil


@dataclass(frozen=True)
class Train:
    winding: tuple
    rate: float
    projected: np.ndarray
    local: np.ndarray


def face_records(size, winding, last):
    """Magnetic outputs for two integer circulation preparations, reduced by translation."""
    _, _, offsets, stencil = calibration()
    steps = offsets @ winding
    phases = tau*np.arange(size)/size
    # One unit is a booked circuit of the prepared charge; the second run shifts the pattern.
    gain = max(MIN_CIRCUITS, 2*size**2)
    circuits = np.rint(gain*np.array([np.cos(phases), np.sin(phases)])).astype(np.int64)
    def impulse(profile):
        return sum(weight*np.roll(profile, -step, axis=-1)
                   for step, weight in zip(steps, stencil, strict=True))
    before = np.zeros_like(circuits)
    current = impulse(circuits)  # 3h = 1 for the initial electric circulation
    yield before
    yield current
    for _ in range(1, last):
        after = 2*current-before + H**2*impulse(current)
        yield after
        before, current = current, after


def read_winding(values):
    amplitudes = np.abs(np.fft.fft(values))
    peak = int(np.argmax(amplitudes))
    if not np.isfinite(amplitudes[peak]) or amplitudes[peak] == 0:
        raise ValueError("The stations measured no finite phase amplitude")
    if amplitudes[peak] < 4*np.partition(amplitudes, -2)[-2]:
        raise ValueError("The stations cannot identify a unique signed translation")
    return (peak+len(values)//2) % len(values)-len(values)//2


@cache
def read_train(size, u, v):
    """Read both winding indices and a directional time phasor from released fluxes."""
    z = np.arange(size)
    waits = (0, 1, 2, size//4, size//4+1)
    saved = {t: row[0]+1j*row[1] for t, row in enumerate(face_records(size, (u, v), waits[-1]))
             if t in waits}
    measured = []
    for component in (u, v):
        # A station at (m,n) sees q[(u*m+v*n) mod N] on the two launcher copies.
        measured.append(read_winding(saved[1][component*z % size]))
    # Sum the measured Fourier weights over all physical stations. Equal profile
    # addresses share a reading, even when a single axial scan aliases other modes.
    stride = int(np.gcd.reduce([u, v, size]))
    harmonics = z[:size//stride]
    compatible = harmonics[((harmonics*u-measured[0]) % size == 0) &
                           ((harmonics*v-measured[1]) % size == 0)]
    if len(compatible) != 1:
        raise ValueError("Measured Fourier character is absent from the source profile")
    weights = np.zeros(size, dtype=complex)
    weights[::stride] = np.exp(-1j*tau*compatible[0]*z[::stride]/size)/(size//stride)
    signals = {t: weights @ row for t, row in saved.items()}
    twice_cos = signals[2]/signals[1]
    if abs(twice_cos.imag) > 1e-8 or not -2 < twice_cos.real < 2:
        raise ValueError("No freely oscillating field line on these readings")
    theta = acos(twice_cos.real/2)
    # This two-sample analyzer cancels the opposite temporal branch. Use the first
    # pair to calibrate unit amplitude; the later pair has not entered the decoder.
    last = waits[-2]
    projected, local = [], []
    for location in STATIONS:
        m = location*size//16
        n = -m//2
        at_receiver = (z+u*m+v*n) % size
        phase = weights @ (saved[last+1][at_receiver]-np.exp(1j*theta)*saved[last][at_receiver])/signals[1]
        predicted = np.exp(1j*(tau*(measured[0]*m+measured[1]*n)/size-theta*last))
        if abs(phase-predicted) > 2e-8:
            raise ValueError("Held directional phase disagrees with the local calibration")
        projected.append(phase)
        i = (u*m+v*n) % size
        local.append((saved[last+1][i]-np.exp(1j*theta)*saved[last][i])/signals[1])
    return Train(tuple(measured), theta, np.array(projected), np.array(local))


def frame(size, modes):
    right, left, standard = modes
    a = tau/size
    trains = [read_train(size, i, 0) for i in (right, -left, standard)]
    r, l, s = (wave.winding[0] for wave in trains)
    wr, wl, w0 = (wave.rate for wave in trains)
    pr, pl = (wave.projected for wave in trains[:2])
    if not (r > 0 > l and s > 0 and -r*l == s*s):
        raise ValueError("The geometric-mean rest standard disagrees with the measured windings")
    gamma, shear = (r-l)/(2*s), (r+l)/(2*s)
    lorentz = np.array([[gamma, -shear], [-shear, gamma]])
    measured = np.array([[(wr+wl)/(2*w0), -C*a*(r+l)/(2*w0)],
                         [-(wr-wl)/(2*C*a*s), gamma]])
    # Fixed positive k at the right and negative k at the left. The two measured
    # phase differences define the ruler and clock coordinates for any common event.
    m, t = size//16, size//4
    clock, ruler = measured @ [C*t, m]
    observed = [pr[1], pl[1]]
    rebuilt = [np.exp(1j*(a*s*ruler-w0*clock/C)), np.exp(1j*(-a*s*ruler-w0*clock/C))]
    if max(abs(x-y) for x, y in zip(observed, rebuilt, strict=True)) > 2e-8:
        raise ValueError("The held station phases do not reproduce the moving frame")
    velocity = -measured[1, 0]/measured[1, 1]
    clock_rate = measured[0, 0] + velocity*measured[0, 1]
    error = float(np.linalg.norm(measured-lorentz, ord=2))
    largest_phase = a*max(r, -l, s)
    if largest_phase >= tau/2:
        raise ValueError("An axial frame winding aliases across the zone edge")
    eps = largest_phase**2/24
    bound = 2*gamma*eps/(1-eps)
    if error > bound + 1e-9:
        raise ValueError("Measured optical boost exceeds its uniform field bound")
    metric = np.diag([1., -1.])
    clock_product = (pr[1]*pl[1])/(pr[0]*pl[0])
    loc_r, loc_l = (wave.local for wave in trains[:2])
    local_clock = loc_r[1]*loc_l[1]/(loc_r[0]*loc_l[0])
    return measured, {
        "right_left_rest_windings": [r, l, s], "rapidity_limit": round(log(r/s), 8),
        "frame_matrix": measured.round(8).tolist(), "speed_fraction": round(velocity, 8),
        "equal_time_spacing_ratio": round(1/gamma, 8), "moving_origin_tick_rate": round(clock_rate, 8),
        "held_station_m_n_and_update": [m, -m//2, t],
        "held_right_left_quadratures": [[round(float(z.real), 8), round(float(z.imag), 8)] for z in observed],
        "equal_lab_time_clock_product_real": round(float(clock_product.real), 8),
        "two_local_clock_product": [round(float(local_clock.real), 7), round(float(local_clock.imag), 7)],
        "lorentz_matrix_error": round(error, 8),
        "uniform_matrix_error_ceiling": ceil(bound*1e8)/1e8,
        "metric_defect": round(float(np.linalg.norm(measured.T @ metric @ measured-metric, ord=2)), 8),
    }


def held_probes(size, matrix):
    a = tau/size
    results = []
    for u, v in PROBES:
        wave = read_train(size, u, v)
        p, q = wave.winding
        theta = wave.rate
        kx, ky = p-q/2, sqrt(3)*q/2
        # Phase is a covector: solve for its components in the already measured
        # chart. The separately launched oblique wave never enters the calibration.
        minus_energy, kx_prime = np.linalg.solve(matrix.T, [-theta/(C*a), kx])
        measured = -minus_energy
        prediction = sqrt(kx*kx + ky*ky)*5/3 - 4*kx/3
        results.append({"measured_windings": [p, q], "frequency_in_measured_frame": round(measured, 8),
                        "continuum_doppler_forecast": round(prediction, 8),
                        "fractional_null_residual": round((measured**2-kx_prime**2-ky**2)/measured**2, 8)})
    return results


def held_waveform(size, measured_frame):
    """Compare held signals in the limiting boost and the calibrated finite frame."""
    a = tau/size
    r = read_train(size, 9, 0).winding[0]
    l = -read_train(size, -1, 0).winding[0]
    s = read_train(size, 3, 0).winding[0]
    gamma, shear = (r+l)/(2*s), (r-l)/(2*s)
    observed, local, boosted, shared_time = np.zeros((4, len(STATIONS)))
    x = np.asarray(STATIONS)*size//16
    t = size//4
    moving_x = gamma*x - shear*C*t
    moving_t = gamma*t - shear*x/C
    phase_s, phase_x = measured_frame @ [np.full(x.shape, C*t), x]
    phase_t = phase_s/C
    # The common-time control runs at the actual finite clock's rate along x'=0.
    origin_x = -measured_frame[1, 0]*C*t/measured_frame[1, 1]
    origin_t = measured_frame[0, 0]*t + measured_frame[0, 1]*origin_x/C
    phase_forecast = np.zeros(len(x))
    phase_common = np.zeros(len(x))
    coordinate_error = 0.
    max_error = 0.
    for n, weight, phase in ((2, 2/3, .31), (3, 1/3, .91)):
        right, left, reference = (read_train(size, n*i, 0) for i in (r, -l, s))
        rest, rest_rate = reference.winding[0], reference.rate
        observed += weight*np.real(np.exp(1j*phase)*(right.projected+left.projected)/2)
        local += weight*np.real(np.exp(1j*phase)*(right.local+left.local)/2)
        spatial = weight*np.cos(a*rest*moving_x)
        boosted += spatial*np.cos(rest_rate*moving_t-phase)
        shared_time += spatial*np.cos(rest_rate*t/gamma-phase)
        phase_spatial = weight*np.cos(a*rest*phase_x)
        phase_forecast += phase_spatial*np.cos(rest_rate*phase_t-phase)
        phase_common += phase_spatial*np.cos(rest_rate*origin_t-phase)
        coordinate_error += weight*max(a*rest*abs(phase_x-moving_x) + rest_rate*abs(phase_t-moving_t))
        if a*n*max(r, l, s) >= tau/2:
            raise ValueError("A held axial wave exceeds the positive frequency zone")
        # A phasor changes by at most its phase error. The two target arms
        # carry equal weights, and the rest waveform is evaluated at moving_t.
        max_error += weight*C/24*((t/2)*((a*n*r)**3+(a*n*l)**3) +
                                  max(abs(moving_t))*(a*rest)**3)
    if max(abs(boosted-observed)) > max_error+2e-8:
        raise ValueError("Held waveform exceeds the finite propagation error bound")
    phase_error = max(abs(phase_forecast-observed))
    if phase_error > max_error+coordinate_error+2e-8:
        raise ValueError("Held waveform exceeds the calibrated chart error bound")
    return {"update": t, "receiver_columns": x.tolist(), "measured": observed.round(7).tolist(),
            "lorentz_forecast": boosted.round(7).tolist(), "common_slice_forecast": shared_time.round(7).tolist(),
            "two_sample_local_readings": local.round(7).tolist(),
            "max_local_projection_difference": round(float(max(abs(local-observed))), 7),
            "max_lorentz_error": round(float(max(abs(boosted-observed))), 7),
            "uniform_error_ceiling": ceil(max_error*1e7)/1e7,
            "max_common_slice_error": round(float(max(abs(shared_time-observed))), 7),
            "measured_phase_frame": {
                "origin_column_at_read": round(float(origin_x), 8),
                "origin_elapsed_updates": round(float(origin_t), 8),
                "forecast": phase_forecast.round(7).tolist(),
                "common_time_forecast": phase_common.round(7).tolist(),
                "max_error": round(float(phase_error), 7),
                "uniform_error_ceiling": ceil((max_error+coordinate_error)*1e7)/1e7,
                "max_common_time_error": round(float(max(abs(phase_common-observed))), 7)}}


def sharp_front():
    """Send one circulation or leave the face vacant; read signed terminal fluxes."""
    _, faces, edges = tangent(13)
    rims = list(faces.values())
    field = circulation_field(edges, rims, faces[0, 0])
    words = dict.fromkeys(faces, Fraction(0))
    records = [[] for _ in range(6)]
    for tick in range(1, 7):
        magnetic_step(field, faces, words)
        for distance in range(1, 7):
            records[distance-1].append(words[distance, 0])
    rows = []
    for distance, trace in enumerate(records, 1):
        if any(trace[:distance-1]) or trace[distance-1] != STEP**(2*(distance-1)):
            raise ValueError("The exact first changed flux misses its directed path")
        rows.append({"face_offset": [distance, 0], "first_update": distance,
                     "first_magnetic_contrast": str(trace[distance-1])})
    return rows


def result():
    digest, rim, _, _ = calibration()
    panels = []
    for size in PERIODS:
        frames = [frame(size, choice) for choice in FRAMES]
        two, three_halves, three, reverse = [pair[0] for pair in frames]
        panels.append({"period": size, "frames": [pair[1] for pair in frames],
                       "composition_error": round(float(np.linalg.norm(three_halves @ two-three, 2)), 8),
                       "inverse_error": round(float(np.linalg.norm(reverse @ three-np.eye(2), 2)), 8),
                       "held_probes_in_three_to_one_frame": held_probes(size, three),
                       "held_waveform": held_waveform(size, three)})
    return {"field_step": str(STEP), "source_manifest_sha256": digest, "calibration_rim": rim,
            "integer_circulation_scale": "max(2^24, 2*N^2)",
            "sharp_circuit_front": sharp_front(), "panels": panels}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    record = result()
    if args.verify:
        if not matches(OUT, record):
            raise SystemExit("Different field-frame readings")
        print("Verified the moving field clocks, rulers and held oblique phases.")
    else:
        print(json.dumps(record, indent=2))
