"""Read the motion of localized packets after an independently booked seam service."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.interval_echo.clock import material_replay
from model.candidate_laws.mamenas_visser import candidate as mv
from model.executable_model import federation
from model.experiments.interval_echo_clock.publication import SCHEDULE
from model.experiments.mamenas_visser.__main__ import overlap_records
from model.experiments.mamenas_visser.clock_bridge import SEEDS, projector
from model.experiments.mamenas_visser_family_measurements.charged_leptons.__main__ import (
    coin_at,
)
from model.experiments.mamenas_visser_family_measurements.sphere_effort.seam_spectrum import (
    EDGE,
)

HERE = Path(__file__).resolve().parent
STOCKS = HERE.parent / "sphere_effort/seam_spectrum.json"
SIZES = (2048, 4096)
CENTRE = 8
OFFSETS = np.arange(-6, 7)
ENVELOPE = np.exp(-((OFFSETS / 2.0) ** 2) / 4)
ENVELOPE /= np.linalg.norm(ENVELOPE)
TICKS = 240
SHOTS = 2**34
BANK_LIMIT = 1024  # coordinate means, kinetic experiment only, both readers
MOMENT_RADIUS = np.sqrt(2 * np.log(2 * BANK_LIMIT / 0.01) / SHOTS)
X = np.array([[0, 1], [1, 0]])
IDENTITY = np.eye(2)
PLUS = (IDENTITY + X) / 2
MINUS = IDENTITY - PLUS


def material_coin(phi, sector, commutator):
    if commutator:
        full, _ = coin_at(np.sqrt(phi), sector)
        return full[:2, :2]
    gamma, _ = mv.cell_seam_terms(EDGE)
    block = slice(3 * sector, 3 * sector + 3)
    _, modes = np.linalg.eigh((1j * np.sqrt(phi) * gamma)[block, block])
    frame = modes[:, [0, 2]]
    service = mv.seam_kraus(EDGE, np.sqrt(phi), commutator=False)[sector][block, block]
    return frame.conj().T @ service @ frame


def launch(size, sign, coin, *, massless):
    """Filter the positive-quasienergy axial band for a finite set of momenta."""
    modes = sign * CENTRE + OFFSETS
    coefficients = np.zeros((size, 2), dtype=complex)
    for n, weight in zip(modes, ENVELOPE, strict=True):
        if massless:
            spin = np.array([1, sign]) / np.sqrt(2)
        else:
            q = 2 * np.pi * n / size
            shift_pair = np.cos(2 * q) * IDENTITY - 1j * np.sin(2 * q) * X
            phases, axes = np.linalg.eig(coin @ shift_pair @ coin)
            spin = axes[:, np.argmin(np.angle(phases))]
            spin *= np.exp(-1j * np.angle(spin[0]))
        coefficients[n % size] = weight * spin
    return np.fft.ifft(coefficients, axis=0, norm="ortho")


def trace_flight(wave, coin, ticks, routed):
    # The transverse waves are uniform with spin +x. Their recorded x marginal
    # equals this two-component axial section of the four-component cubic walk.
    for t in range(ticks):
        if t % 2 == 0:
            wave = wave @ coin.T
        if routed:
            wave = np.roll(wave @ PLUS, 1, axis=0) + np.roll(wave @ MINUS, -1, axis=0)
        if t % 2 == 1:
            wave = wave @ coin.T
    return wave


def phase_of_position(counts):
    size = len(counts)
    moment = counts @ np.exp(2j * np.pi * np.arange(size) / size) / sum(counts)
    radius = np.sqrt(2) * MOMENT_RADIUS
    if abs(moment) <= radius:
        raise ArithmeticError("the packet centre is unresolved")
    return np.angle(moment), np.arcsin(radius / abs(moment))


def read_drift(initial, final, ticks):
    a, da = phase_of_position(initial)
    b, db = phase_of_position(final)
    scale = len(initial) / (2 * np.pi * ticks)
    speed = np.angle(np.exp(1j * (b - a))) * scale
    err = (da + db) * scale
    return speed, err


def bank(wave, rng):
    p = (abs(wave) ** 2).sum(axis=1)
    if abs(sum(p) - 1) > 2e-11:
        raise ArithmeticError("position detector lost an outcome")
    return rng.multinomial(SHOTS, p / p.sum())


def velocity_forecast(size, gap, ticks):
    """Exact positive-k packet centre from adjacent Fourier coefficients."""
    if gap == 0:
        return 1.0
    d = 2 * np.pi / size
    q = (CENTRE + OFFSETS) * d
    omega = np.arccos(np.cos(2 * gap) * np.cos(2 * q)) / 2
    axis = np.arctan2(np.sin(2 * q), np.sin(2 * gap) * np.cos(2 * q))
    weights = ENVELOPE[1:] * ENVELOPE[:-1] * np.cos(np.diff(axis) / 2)
    return np.angle(weights @ np.exp(1j * ticks * np.diff(omega))) / (d * ticks)


def reader_row(raw, ticks, *, massive_band):
    positive, dp = read_drift(*raw[1], ticks)
    negative, dn = read_drift(*raw[-1], ticks)
    q = CENTRE * 2 * np.pi / len(raw[1][0])
    slope = (positive - negative) / (2 * q)
    ds = (dp + dn) / (2 * q)
    lo, hi = slope - ds, slope + ds
    return {
        "velocity_minus_plus": [negative, positive],
        "velocity_halfwidths": [dn, dp],
        "finite_curvature": slope,
        "curvature_joint_interval": [lo, hi],
        "finite_mass": 1 / slope if massive_band and lo * hi > 0 else None,
        "mass_joint_interval": [1 / hi, 1 / lo]
        if massive_band and lo * hi > 0
        else None,
    }


def budgets():
    rng = np.random.default_rng(293174)
    basis = np.eye(6)
    pure = [
        (basis[0], basis[1]),
        ((basis[0] + basis[3]) / np.sqrt(2), (basis[0] - basis[3]) / np.sqrt(2)),
    ]
    out = []
    for name, (a, b) in zip(
        ("within_one_sector", "opposite_relative_phase"), pure, strict=True
    ):
        pair = [projector(s) for s in (a, b)]
        banks = []
        for _ in SEEDS:
            before = overlap_records(*pair, rng, 2**24, alpha=0.01 / 8)
            service = mv.seam_kraus(EDGE, np.sqrt(before["phi_estimate"]))
            after = overlap_records(
                *(mv.channel(service, s) for s in pair), rng, 2**24, alpha=0.01 / 8
            )
            ci = [
                before["phi_interval"][0] - after["phi_interval"][1],
                before["phi_interval"][1] - after["phi_interval"][0],
            ]
            banks.append(
                {"before": before, "after": after, "removed_joint_interval": ci}
            )
        out.append({"preparation": name, "labs": banks})
    return out


def run():
    stocks = json.loads(STOCKS.read_bytes())
    clocks = []
    for seed in SEEDS:
        record = material_replay(federation(0), 24 * SCHEDULE, seed=seed)
        bits = [int(e["tick"]) for e in record["local_events"]]
        if sum(bits) != record["reunion"]["traveller"] or sum(bits) < TICKS:
            raise ArithmeticError("interval clock failed to reach the detector")
        stop = int(np.flatnonzero(np.cumsum(bits) == TICKS)[0]) + 1
        clocks.append(
            {
                "seed": seed,
                "booked_bits_to_read": bits[:stop],
                "reunion": record["reunion"],
            }
        )
    panels, raw_counts = [], {}
    moment_count, least_localized = 0, 1.0
    for stock in stocks["results"]:
        nominal = stock["source_squared_mismatch"]
        phi = stock["stock_booking"]["phi_estimate"]
        for panel in stock["panels"]:
            sector, comm = panel["sector"], panel["commutator"]
            if not comm and (nominal != 1.9 or sector != 0):
                continue
            if nominal == 0 and sector != 0:
                continue
            gap = panel["forecast"]
            coin = material_coin(phi, sector, comm)
            routes = [True, False] if nominal == 1.44 and sector == 0 else [True]
            for routed in routes:
                label = (
                    f"{nominal:g}/sector{sector}/"
                    + ("full" if comm else "linear")
                    + ("" if routed else "/onsite")
                )
                result = {
                    "arm": label,
                    "booked_phi": phi,
                    "sector": sector,
                    "commutator": comm,
                    "routed": routed,
                    "gap_from_booked_stock": gap,
                    "gap_from_three_axis_counts": [
                        r["radians_per_service"] for r in panel["readers"]
                    ],
                    "curvature_at_zero": (
                        2 / np.tan(2 * gap) if routed and gap else None
                    ),
                    "band_mass_at_zero": (
                        np.tan(2 * gap) / 2 if routed and gap else None
                    ),
                    "meshes": {},
                }
                for size in SIZES:
                    raw = [{}, {}]
                    for sign in (-1, 1):
                        source = launch(size, sign, coin, massless=not gap)
                        finish = trace_flight(source, coin, TICKS, routed)
                        for i, clock in enumerate(clocks):
                            rng = np.random.default_rng(
                                [
                                    319816,
                                    clock["seed"],
                                    round(100 * nominal),
                                    sector,
                                    int(comm),
                                    int(routed),
                                    size,
                                    sign + 1,
                                ]
                            )
                            initial, final = bank(source, rng), bank(finish, rng)
                            raw[i][sign] = (initial, final)
                            near = (
                                np.minimum(np.arange(size), size - np.arange(size))
                                <= size // 8
                            )
                            least_localized = min(
                                least_localized, initial[near].sum() / SHOTS
                            )
                            raw_counts[f"{label}/{size}/lab{i}/{sign}"] = [
                                x.tolist() for x in (initial, final)
                            ]
                            moment_count += 4
                    labs = [
                        reader_row(banks, TICKS, massive_band=bool(gap) and routed)
                        for banks in raw
                    ]
                    q = CENTRE * 2 * np.pi / size
                    v = velocity_forecast(size, gap, TICKS) if routed else 0.0
                    forecast = v / q
                    result["meshes"][str(size)] = {
                        "impulse_q": q,
                        "predicted_positive_velocity": v,
                        "finite_mass_forecast": 1 / forecast
                        if routed and gap
                        else None,
                        "prediction_in_both_curvature_intervals": all(
                            r["curvature_joint_interval"][0]
                            <= forecast
                            <= r["curvature_joint_interval"][1]
                            for r in labs
                        ),
                        "labs": labs,
                    }
                panels.append(result)
    if moment_count > BANK_LIMIT:
        raise ArithmeticError("increase the declared joint confidence budget")
    output = {
        "schema": "oph.mv.repair_inertia.v1",
        "bookings_sha256": hashlib.sha256(STOCKS.read_bytes()).hexdigest(),
        "ticks": TICKS,
        "shots_per_position_bank": SHOTS,
        "bounded_coordinate_means": moment_count,
        "joint_alpha_for_motion": 0.01,
        "independent_clock_replays": clocks,
        "minimum_launch_fraction_within_one_eighth_ring": least_localized,
        "momentum_impulse": "8 integer windings, Gaussian momentum envelope over 13 winding bins",
        "units": "site=1, accepted tick=1, hbar=1",
        "panels": panels,
        "mismatch_removed": budgets(),
    }
    return output, raw_counts


def stable(o):
    if isinstance(o, float):
        return round(float(o), 10)
    if isinstance(o, dict):
        return {k: stable(v) for k, v in o.items()}
    if isinstance(o, list):
        return [stable(v) for v in o]
    return o


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result, positions = run()
    arrays = (json.dumps(positions, separators=(",", ":")) + "\n").encode()
    result["position_counts_sha256"] = hashlib.sha256(arrays).hexdigest()
    report = json.dumps(stable(result), indent=2, allow_nan=False) + "\n"
    path = HERE / "positions.json.gz"
    if args.check:
        if report != (HERE / "results.json").read_text() or arrays != gzip.decompress(
            path.read_bytes()
        ):
            raise SystemExit("Position or stock receipt differs")
        print("Reproduced the stock, clock and localized-packet position receipts.")
    else:
        (HERE / "results.json").write_text(report)
        path.write_bytes(gzip.compress(arrays, compresslevel=7, mtime=0))


if __name__ == "__main__":
    main()
