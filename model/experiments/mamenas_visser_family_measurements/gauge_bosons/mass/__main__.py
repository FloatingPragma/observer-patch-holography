"""Calibrate the finite transverse mass form from two measured M–V seam rates."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.stats import beta

from model.candidate_laws.interval_echo.clock import material_replay
from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import federation
from model.experiments.interval_echo_clock.publication import SCHEDULE
from model.experiments.mamenas_visser.clock_bridge import SEEDS
from model.experiments.mamenas_visser_defect_catalogue.particle_search.colour_and_nucleons import pair_modes

HERE = Path(__file__).resolve().parent
SEAM = HERE.parents[1] / "sphere_effort" / "seam_spectrum.json"
TRANSFER = HERE.parent / "results.json"
RESULT = HERE / "results.json"
PDG = {"source": "https://pdg.lbl.gov/2026/tables/rpp2026-sum-gauge-higgs-bosons.pdf",
       "Z_GeV": 91.1879, "Z_one_sigma_GeV": .0020,
       "held_W_GeV": 80.3625, "held_W_one_sigma_GeV": .0077}
SEED = 1819407
SHOTS = 2**28
MESHES = (64, 128)
LENGTH = 16
LIGHT = .5
ARMS = ("routed", "onsite", "lifted", "omitted_commutator")
# Two labs, two meshes, four arms, 13 channels, four windings and two pulse analyzers.
FIELD_BANKS = len(SEEDS)*len(MESHES)*len(ARMS)*13*6
COLOUR_BANKS = len(SEEDS)*4*3
BANKS = FIELD_BANKS + COLOUR_BANKS
BASIS = np.eye(12)
POL = (np.array([1, 1j])/np.sqrt(2), np.array([1, -1j])/np.sqrt(2))


def measured_coefficients(scan, commutator):
    rows = sorted((p for p in scan["panels"] if p["commutator"] == commutator),
                  key=lambda p: p["sector"])
    readings = [[r["radians_per_service"] for r in p["readers"]] for p in rows]
    # Both prior intervals contain the common underlying turn simultaneously with >=99%.
    intervals = [[max(r["joint_99pct"][0] for r in p["readers"]),
                  min(r["joint_99pct"][1] for r in p["readers"])] for p in rows]
    if not all(lo < hi for lo, hi in intervals):
        raise ValueError("The material calibration readers disagree")
    return np.mean(readings, axis=1), intervals


def ratio(gw, gy):
    return gw / np.hypot(gw, gy)


def source_map(gw, gy, lift):
    """Four electroweak directions and eight normalized colour-generator labels."""
    z = (gw*BASIS[2] - gy*BASIS[3]) / np.hypot(gw, gy)
    photon = (gy*BASIS[2] + gw*BASIS[3]) / np.hypot(gw, gy)
    # Gauge mass form with vev/2=1. The spectator colours have no broken direction.
    mass = np.stack([gw*BASIS[0], gw*BASIS[1], gw*BASIS[2]-gy*BASIS[3]])
    if lift:
        mass = np.vstack((mass, gy*photon, gy*BASIS[4:]))
    channels = {"photon+": (photon, POL[0]), "photon-": (photon, POL[1]),
                "W+": ((BASIS[0]+1j*BASIS[1])/np.sqrt(2), POL[0]),
                "W-": ((BASIS[0]-1j*BASIS[1])/np.sqrt(2), POL[0]),
                "Z": (z, POL[0])}
    # Address the same normalized two-triplet templates used by the earlier colour reader.
    modes = pair_modes()
    names = [f"g{i}" for i in range(1, 9)]
    basis = np.stack([modes[n] for n in names])
    if not np.allclose(basis.conj() @ basis.T, np.eye(8), rtol=0, atol=1e-13):
        raise ArithmeticError("The eight enrolled colour templates are not orthonormal")
    for name in names:
        coord = basis.conj() @ modes[name]
        channels[name] = (np.concatenate((np.zeros(4), coord)), POL[0])
    return mass, channels


def hamiltonian(k, size, mass, speed):
    """Local Hermitian dilation of the forward spatial difference and breaking map."""
    h = LENGTH / size
    gradient = speed * np.expm1(2j*np.pi*k/size)/h
    b = np.vstack([gradient * BASIS, mass])
    return np.block([[np.zeros((12, 12)), b.conj().T],
                     [b, np.zeros((b.shape[0], b.shape[0]))]])


def read_bank(rng, p):
    if not -2e-12 <= p <= 1+2e-12:
        raise ValueError("Invalid receiver probability")
    # Eigenvalue decompositions can drift a few ulps at a deterministic outcome.
    p = np.clip(round(float(p), 13), 0, 1)
    yes = int(rng.binomial(SHOTS, p))
    a = .01/(2*BANKS)
    lo = float(beta.ppf(a, yes, SHOTS-yes+1)) if yes else 0.
    hi = float(beta.ppf(1-a, yes+1, SHOTS-yes)) if yes < SHOTS else 1.
    return {"yes": yes, "estimate": yes/SHOTS, "joint99": [lo, hi]}


def turns_contrast(bank, elapsed):
    # Ramsey X sign of a channel against a stationary coherent reference.
    def frequency(p):
        return float(np.arccos(np.clip(2*p-1, -1, 1))/elapsed)
    lo, hi = bank["joint99"]
    return [frequency(bank["estimate"]), frequency(hi), frequency(lo)]


def fit(banks, size):
    xs = (2*np.sin(np.pi*np.arange(4)/size)*size/LENGTH)**2
    rows = np.asarray([turns_contrast(b, 4 if k == 0 else 2)
                       for k, b in enumerate(banks)])
    squares = rows**2
    # Windings 1 and 2 alone train the intercept and common speed. Endpoints propagate
    # all simultaneous binomial bands through signed linear combinations.
    design = np.column_stack((np.ones(2), xs[1:3]))
    coeff = np.linalg.inv(design)
    def apply(w):
        c, lo, hi = squares[1:3].T
        return [float(w @ c),
                float(np.maximum(w, 0) @ lo + np.minimum(w, 0) @ hi),
                float(np.maximum(w, 0) @ hi + np.minimum(w, 0) @ lo)]
    intercept, slope, third = (apply(w) for w in (coeff[0], coeff[1], [1, xs[3]] @ coeff))
    if intercept[2] < 0:
        raise ArithmeticError("A positive squared mass is outside the fit interval")
    moving = [float(np.sqrt(max(0, v))) for v in intercept]
    overlap = lambda a, b: max(a[1], b[1]) <= min(a[2], b[2])
    inertia = None
    if slope[1] > 0:
        inertia = [moving[0]/slope[0], moving[1]/slope[2], moving[2]/slope[1]]
    return {"mass_from_moving": moving, "effective_inertial_mass_hbar_one": inertia,
            "speed_squared": slope, "held_rest": rows[0].tolist(),
            "held_third_squared": squares[3].tolist(), "predicted_third_squared": third,
            "rest_agrees": bool(overlap(moving, rows[0])),
            "third_agrees": bool(overlap(third, squares[3]))}


def chart_response(size, gw, gy, arm):
    mass, channels = source_map(gw, gy, arm == "lifted")
    speed = 0. if arm == "onsite" else LIGHT
    modes = {}
    time = 2
    for k in range(size):
        matrix = hamiltonian(k, size, mass, speed)
        vals, vecs = np.linalg.eigh(matrix)
        # The material-coordinate block of the full propagator acts on each transverse
        # polarization identically. Pulse receivers project onto that material block.
        out = (vecs[:12] * np.exp(-1j*time*vals)) @ vecs[:12].conj().T
        modes[k] = out
        if k == 0:
            rest = (vecs[:12] * np.exp(-4j*vals)) @ vecs[:12].conj().T
    station = size//32  # fixed half-unit displacement on both grids
    local = np.fft.ifft(np.stack(list(modes.values())), axis=0)[station]
    result = {}
    for label, (vector, pol) in channels.items():
        appoint = [rest, modes[1], modes[2], modes[3]]
        signs = [np.vdot(vector, m @ vector) for m in appoint]
        if max(abs(v.imag) for v in signs) > 2e-12:
            raise ArithmeticError("The X receiver has an unexpected imaginary term")
        outcomes = [(1+float(v.real))/2 for v in signs]
        foils = {"photon+": "photon-", "photon-": "photon+", "W+": "W-", "W-": "W+",
                 "Z": "photon+"}
        foil_name = foils[label] if label in foils else f"g{int(label[1:])%8+1}"
        foil, foil_pol = channels[foil_name]
        right = abs(np.vdot(vector, local @ vector))**2
        wrong = abs(np.vdot(foil, local @ vector)*np.vdot(foil_pol, pol))**2
        result[label] = (outcomes, [right, wrong])
    return result


def normalized_calibration(fits):
    # Observable rest-energy ratios. Endpoints here are conditional on the quoted
    # central Z input; its independent experimental error is listed separately.
    z = fits["Z"]["held_rest"]
    converted = {}
    for label, fit_row in fits.items():
        if label == "Z":
            converted[label] = [PDG["Z_GeV"]]*3
            continue
        m = fit_row["held_rest"]
        converted[label] = [PDG["Z_GeV"]*m[0]/z[0], PDG["Z_GeV"]*m[1]/z[2],
                            PDG["Z_GeV"]*m[2]/z[1]]
    return converted


def internal_colour_readings(rng, phi):
    """Two internally ordered colour pulses with a fixed spatial seam and real seed."""
    modes = pair_modes()
    generators = [modes[f"g{i}"].reshape(3, 3)*np.sqrt(2) for i in (1, 4)]
    pulse1, pulse4 = [expm(-.25j*np.pi*g) for g in generators]
    # Both services and the transported detector use the same fixed address and history.
    one = law.seam_kraus((0, 1), np.sqrt(phi))[0][:3, :3]
    frame = one @ one
    if np.max(abs(frame.imag)) > 1e-13:
        raise ArithmeticError("The native Q=0 service left the real triplet")
    x, y, _ = np.eye(3)
    analyzers = ((x-1j*y)/np.sqrt(2), (x+1j*y)/np.sqrt(2), y)
    instruments = {"native": np.eye(3), "supplied_g1": pulse1,
                   "supplied_g1_then_g4": pulse4 @ pulse1,
                   "supplied_g4_then_g1": pulse1 @ pulse4}
    return {name: [read_bank(rng, abs(np.vdot(frame @ axis, frame @ unit @ x))**2)
                   for axis in analyzers] for name, unit in instruments.items()}


def hash_of(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def run():
    archive = json.loads(SEAM.read_bytes())
    selected = next(s for s in archive["results"] if s["source_squared_mismatch"] == .64)
    configs, calibrations = {}, {}
    for native in (True, False):
        coeff, intervals = measured_coefficients(selected, native)
        gw, gy = coeff
        low, high = intervals
        calibrations["native" if native else "omitted_commutator"] = {
            "ordered_rates": coeff.tolist(), "rate_intervals": intervals,
            "forecast_W_over_Z": float(ratio(gw, gy)),
            "forecast_ratio_from_material_intervals": [float(ratio(low[0], high[1])),
                                                       float(ratio(low[1], high[0]))],
            "reversed_assignment": float(ratio(gy, gw))}
        for size in MESHES:
            for arm in (("routed", "onsite", "lifted") if native else ("omitted_commutator",)):
                configs[size, arm] = chart_response(size, gw, gy, arm)
    rng = np.random.default_rng(SEED)
    labs = []
    for clock_seed in SEEDS:
        clock = material_replay(federation(0), SCHEDULE, seed=clock_seed)
        bits = [int(e["tick"]) for e in clock["local_events"]]
        if sum(bits) != clock["reunion"]["traveller"] or sum(bits) < 4:
            raise ValueError("Clock comparison failed")
        rows = []
        for (size, arm), responses in configs.items():
            fits, samples = {}, {}
            for label, (p, pulse) in responses.items():
                wave = [read_bank(rng, v) for v in p]
                hits = [read_bank(rng, v) for v in pulse]
                fits[label] = fit(wave, size)
                samples[label] = {"winding_0_1_2_3": wave, "matched_and_orthogonal_pulse": hits}
            row = {"mesh": size, "arm": arm, "channels": samples, "fits": fits}
            if arm != "onsite":
                row["Z_anchored_rest_GeV"] = normalized_calibration(fits)
            rows.append(row)
        labs.append({"clock_seed": clock_seed, "material_bits": bits, "reunion": clock["reunion"],
                     "appointments_at_opportunities": {str(t): int(np.flatnonzero(bits)[t-1])+1 for t in (2, 4)},
                     "rows": rows})
    for lab in labs:
        lab["internal_colour"] = internal_colour_readings(rng, selected["stock_booking"]["phi_estimate"])
    native = json.loads(TRANSFER.read_bytes())
    bounds = {}
    for lab in native["labs"]:
        for record in lab["releases"]:
            b = record["appointments"]["native_2"]
            if b["exact_difference"] != 0:
                raise ValueError("Native transfer proof and receipt disagree")
            name = record["tag"]
            bounds[name] = max(bounds.get(name, 0.), b["simultaneous_interval"][1])
    return {"schema": "oph.mv.gauge_family.transverse_mass.v1", "seed": SEED, "shots_per_bank": SHOTS,
            "new_probability_banks": BANKS, "field_banks": FIELD_BANKS, "colour_banks": COLOUR_BANKS, "simultaneous_detector_coverage_at_least": .99,
            "booking": selected["stock_booking"], "archive_sha256": hash_of(SEAM),
            "protocol_sha256": hash_of(HERE/"PROTOCOL.md"), "material_calibration": calibrations,
            "PDG_anchor_and_comparison": PDG, "speed": LIGHT, "circumference": LENGTH,
            "native_two_hop_upper_record_differences": bounds, "native_transfer_sha256": hash_of(TRANSFER),
            "labs": labs}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    grp = parser.add_mutually_exclusive_group(required=True)
    grp.add_argument("--write", action="store_true")
    grp.add_argument("--check", action="store_true")
    args = parser.parse_args()
    obj = run()
    def tidy(x):
        if isinstance(x, dict):
            return {k: tidy(v) for k, v in x.items()}
        if isinstance(x, list):
            return [tidy(e) for e in x]
        return round(x, 12) if isinstance(x, float) else x
    data = json.dumps(tidy(obj), allow_nan=False, separators=(",", ":"))+"\n"
    if args.check:
        if RESULT.read_text() != data:
            raise SystemExit("Gauge mass receipt differs")
        print("Gauge mass receipt reproduced.")
    else:
        RESULT.write_text(data)


if __name__ == "__main__":
    main()

