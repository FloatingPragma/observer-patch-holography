"""Read a held matter wave's momentum and quasifrequency in separate interferometers."""
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser.__main__ import overlap_records
from model.experiments.mamenas_visser.defect_field import EDGE, rest_gate, sheet_step
from ..clock_readout import angle_read, material_hand, run_cli, signed, signed_error
from ..row_02.acquisition import histogram, mode_frame, projector
from .live_contact import live_comparison

SIZES = (32, 64, 128)
SEEDS = (49301, 49302)
BOOK_SHOTS = 2**30
SHOTS = 2**28
COMPARISONS = 4096


def read_sign(rng, moment):
    return histogram(rng, [(1 + moment) / 2, (1 - moment) / 2], SHOTS)


def packet(size, winding, rail):
    sheet = np.zeros((1, 1, size, 4), complex)
    sheet[0, 0, :, rail] = np.exp(2j * np.pi * winding * np.arange(size) / size) / math.sqrt(size)
    return sheet


def spatial_bank(rng, source):
    shifted = np.roll(source, -1, axis=2)
    z = np.vdot(source, shifted)
    records = {"X": read_sign(rng, z.real), "Y": read_sign(rng, z.imag)}
    return {"banks": records, "phase_per_site_99": angle_read(records, COMPARISONS)}


def actual_coin(contrast):
    axial, circular = mode_frame(EDGE, 0, contrast)
    modes = np.stack([circular.conj(), circular], axis=1)
    ops = law.seam_kraus(EDGE, contrast)
    if np.linalg.norm(ops[0] @ axial - axial) > 1e-12 or np.linalg.norm(ops[1] @ modes) > 1e-12:
        raise ArithmeticError("local preparation left the enrolled sector or moved the vacuum")
    return np.kron(np.eye(2), modes.conj().T @ ops[0] @ modes)


def speed_bank(rng, size):
    """Calibrate a guide traversal by position on the same axial chart at zero rest turn."""
    records, intervals = [], []
    offsets = np.rint(np.fft.fftfreq(size) * size).astype(int)
    for direction in (-1, 1):
        wave = np.zeros((1, 1, size, 4), complex)
        wave[0, 0, 0, :2] = np.array([1, direction]) / math.sqrt(2)
        for reverse in (False, True):
            wave = sheet_step(wave, np.eye(4), routed=True, reverse_order=reverse)
        p = np.sum(abs(wave[0, 0])**2, axis=1)
        counts = np.array(histogram(rng, p, SHOTS)["draws"])
        records.append(counts.tolist())
        x = direction * np.dot(counts, offsets) / (2 * SHOTS)
        # The modal site is selected from the data; cover every possible site by the union bound.
        if counts.max() == SHOTS:
            tail = -math.expm1(math.log(0.01 / COMPARISONS) / SHOTS)
            error = size * tail / 2
        else:
            error = size * signed_error(SHOTS, COMPARISONS) / 4
        intervals.append([x - error, x + error])
    return {"position_counts_minus_plus": records, "sites_per_visit_99": [
        max(i[0] for i in intervals), min(i[1] for i in intervals)]}


def unwrapped_clock(rng, contrast, size):
    stops = (1, size // 2)
    banks = [material_hand(EDGE, 1, contrast, n, rng, SHOTS) for n in stops]
    first, last = [angle_read(b, COMPARISONS) for b in banks]
    n = stops[-1]
    lo = math.ceil((n * first[0] - last[1]) / math.tau)
    hi = math.floor((n * first[1] - last[0]) / math.tau)
    if lo != hi:
        raise ArithmeticError("home reference hand did not resolve the winding")
    duration = [max(first[0], (last[0] + lo * math.tau) / n),
                min(first[1], (last[1] + lo * math.tau) / n)]
    if not 0 < duration[0] <= duration[1]:
        raise ArithmeticError("inconsistent clock calibration")
    return {"stops": stops, "quadratures": banks, "winding": lo, "radians_per_visit_99": duration}


def cosine_bands(records):
    """All frequencies per visit on the principal two-visit band compatible with the counts."""
    allowed = [(0.0, math.pi / 2)]
    error = signed_error(SHOTS, COMPARISONS)
    for n, bank in records.items():
        moment = signed(bank)
        low = math.acos(np.clip(moment + error, -1, 1))
        high = math.acos(np.clip(moment - error, -1, 1))
        pieces = []
        for turn in range(n // 4 + 2):
            for a, b in ((low, high), (-high, -low)):
                a, b = (a + math.tau * turn) / n, (b + math.tau * turn) / n
                for left, right in allowed:
                    if max(a, left) <= min(b, right):
                        pieces.append((max(a, left), min(b, right)))
        allowed = []
        for left, right in sorted(pieces):
            if allowed and left <= allowed[-1][1]:
                allowed[-1] = (allowed[-1][0], max(right, allowed[-1][1]))
            else:
                allowed.append((left, right))
    return allowed


def temporal_bank(rng, launches, coin, medium):
    size = launches[0].shape[2]
    records = {}
    waves = [x.copy() for x in launches]
    rotation = (coin + coin.conj().T) / 2 if medium == "fair_turn" else coin
    for n in range(1, size // 2 + 1):
        waves = [sheet_step(w, rotation, routed=medium != "onsite", reverse_order=n % 2 == 0)
                 for w in waves]
        if n >= 2 and n & (n - 1) == 0:
            # Controlled identity reference, equally mixed over the two launch rails.
            overlap = sum(np.vdot(x, y) for x, y in zip(launches, waves, strict=True)) / 2
            records[n] = read_sign(rng, overlap.real)
    return {"time_banks": records, "principal_phase_bands_99": cosine_bands(records)}


def absolute(interval):
    a, b = interval
    return [0 if a <= 0 <= b else min(abs(a), abs(b)), max(abs(a), abs(b))]


def per_time(phase, duration):
    return [phase[0] / duration[1], phase[1] / duration[0]]


def intersects(a, b):
    return bool(max(a[0], b[0]) <= min(a[1], b[1]))


def compare(rest, spatial, measured, speed, duration):
    q = absolute(spatial)
    if rest[0] <= 0 or max(rest[1], q[1]) >= math.pi / 2:
        raise ValueError("calibration outside the declared positive principal band")
    products = [math.cos(2 * g) * math.cos(2 * k) for g in rest for k in q]
    exact = [math.acos(max(products)) / 2, math.acos(min(products)) / 2]
    continuum = [math.hypot(rest[i], speed[i] * q[i]) for i in (0, 1)]
    parabola = [rest[0] + (speed[0] * q[0]) ** 2 / (2 * rest[1]),
                rest[1] + (speed[1] * q[1]) ** 2 / (2 * rest[0])]
    # The centered second difference of F(x)=cos(sqrt(x)) is nonnegative,
    # with F'' <= 1/12 on this band. The proof and units are in the row README.
    a, b = 2 * rest[1], 2 * q[1]
    if a + b >= math.pi:
        raise ValueError("phase outside the certified finite-spacing bound")
    r = math.hypot(a, b)
    remainder = (a * b)**2 * r / (12 * math.sin(r))
    speed_error = max(abs(v*v - 1) for v in speed) * q[1]**2
    residual = [measured[0]**2 - continuum[1]**2, measured[1]**2 - continuum[0]**2]
    scaled = [v / t**2 for v in residual for t in duration]
    return {"omega_99": per_time(measured, duration), "finite_prediction_99": per_time(exact, duration),
            "KG_prediction_99": per_time(continuum, duration), "parabolic_prediction_99": per_time(parabola, duration),
            "squared_KG_residual_99": [min(scaled), max(scaled)],
            "finite_spacing_range_on_squared_KG_residual": [
                -(remainder + speed_error) / duration[0]**2, speed_error / duration[0]**2],
            "matches_finite": intersects(measured, exact),
            "matches_KG_with_bound": intersects(residual, [-remainder - speed_error, speed_error]),
            "matches_parabolic": intersects(measured, parabola)}


def experiment(size, rng):
    nominal, _ = rest_gate(size)
    a, b = np.eye(6)[:2]
    stock = math.sqrt(1 - nominal**2 / 2) * a + nominal / math.sqrt(2) * b
    booking = overlap_records(projector(a), projector(stock), rng, BOOK_SHOTS)
    contrast = math.sqrt(booking["phi_estimate"])
    clock = unwrapped_clock(rng, contrast, size)
    dt = clock["radians_per_visit_99"]
    speed = speed_bank(rng, size)
    v = speed["sites_per_visit_99"]
    if not v[0] <= 1 <= v[1]:
        raise ArithmeticError("the guide speed standard missed one site per visit")
    coin = actual_coin(contrast)
    rows = {}
    for winding in (0, -1, 1, 2, 3, size // 8):
        launches = [packet(size, winding, rail) for rail in (0, 1)]
        rows[winding] = {"space": spatial_bank(rng, launches[0])}
        for medium in ("onsite", "guide", "fair_turn"):
            rows[winding][medium] = temporal_bank(rng, launches, coin, medium)
    rest, = rows[0]["guide"]["principal_phase_bands_99"]
    for winding, row in rows.items():
        q = row["space"]["phase_per_site_99"]
        row["inferred_wave_number_99"] = [x * size for x in q]
        for medium in ("onsite", "guide", "fair_turn"):
            bands = row[medium]["principal_phase_bands_99"]
            if len(bands) == 1:
                row[medium]["comparison"] = compare(rest, q, bands[0], v, dt)
            elif medium != "fair_turn":
                raise ArithmeticError("unresolved principal frequency on held records")
        if winding:
            guided = row["guide"]["comparison"]
            if not guided["matches_finite"] or not guided["matches_KG_with_bound"]:
                raise ArithmeticError("held guided wave rejects the finite prediction")
            if row["onsite"]["comparison"]["matches_finite"]:
                raise ArithmeticError("onsite arm did not separate the spatial prediction")
    return {"sites": size, "booking": booking, "reference_hand": clock, "speed_reference": speed,
            "speed_in_circumferences_per_hand_radian_99": per_time([t / size for t in v], dt),
            "rest_angular_frequency_99": per_time(rest, dt), "windings": rows}


def run():
    """Replay the traveling-reference calibration and the temporal and spatial phase comparisons."""
    labs = []
    summary = {}
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        rings = [experiment(size, rng) for size in SIZES]
        labs.append({"seed": seed, "rings": rings, "live_contact": live_comparison(seed + 1000)})
        summary[seed] = [{
            "sites": ring["sites"], "rest_frequency": ring["rest_angular_frequency_99"],
            "measured_speed": ring["speed_in_circumferences_per_hand_radian_99"],
            "held_guided_finite_matches": sum(r["guide"]["comparison"]["matches_finite"]
                                              for k, r in ring["windings"].items() if k),
            "held_onsite_finite_matches": sum(r["onsite"]["comparison"]["matches_finite"]
                                              for k, r in ring["windings"].items() if k),
            "held_parabolic_matches": sum(r["guide"]["comparison"]["matches_parabolic"]
                                          for k, r in ring["windings"].items() if k),
            "fair_turn_without_single_frequency": sum(len(r["fair_turn"]["principal_phase_bands_99"]) != 1
                                                      for r in ring["windings"].values()),
        } for ring in rings]
    return {"schema": "mv.openwave.30.two_interferometers.v1", "law": law.NAME, "edge": EDGE,
            "swap_shots": BOOK_SHOTS, "shots": SHOTS, "seeds": SEEDS, "summary": summary, "labs": labs}


if __name__ == "__main__":
    run_cli(__file__, run)
