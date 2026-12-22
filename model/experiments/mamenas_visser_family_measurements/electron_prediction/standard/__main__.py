"""Transfer a Z standard through two measured null clocks and a signed joint phase."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.experiments.mamenas_visser_family_measurements.gauge_bosons.mass import __main__ as gauge
from model.experiments.mamenas_visser_family_measurements.rest_mass import __main__ as rest

HERE = Path(__file__).resolve().parent
Z_GEV = 91.1879
Z_SIGMA_GEV = 0.0020
PDG = "https://pdg.lbl.gov/2026/tables/rpp2026-sum-gauge-higgs-bosons.pdf"
SHOTS = 2**28
BANK_LIMIT = 8192
MEAN_RADIUS = np.sqrt(2 * np.log(2 * BANK_LIMIT / 0.01) / SHOTS)
GAUGE_GRID = 128
SEED = 922037


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def raw_rest_inputs(archive):
    """Project onto public source, time and booking fields before any inference."""
    return {k: archive[k] for k in
            ("source_sha256", "level", "cell", "ports", "bookings", "clock_bits")}


def appointments(mesh):
    stops = [1, 2]
    while stops[-1] < mesh:
        stops.append(2 * stops[-1])
    return stops, 3 * stops[-1] // 2


class Reader:
    def __init__(self, seed):
        self.rng = np.random.default_rng(seed)
        self.count = 0

    def phase(self, amplitude):
        if abs(abs(amplitude) - 1) > 1e-9:
            raise ArithmeticError("A path lost visibility in the declared unit-return source")
        self.count += 2
        xy = [int(self.rng.binomial(SHOTS, np.clip(round((1 + z) / 2, 13), 0, 1)))
              for z in (amplitude.real, amplitude.imag)]
        x, y = 2 * np.array(xy) / SHOTS - 1
        return {"positive_X_Y": xy, "phase": float(np.arctan2(y, x)),
                "angle_radius": float(np.arcsin(np.sqrt(2) * MEAN_RADIUS / np.hypot(x, y)))}


def allowed_turns(bank, t, lo, hi):
    a, e = bank["phase"], bank["angle_radius"]
    twopi = 2 * np.pi
    n0 = int(np.ceil((t * lo - a - e) / twopi))
    n1 = int(np.floor((t * hi - a + e) / twopi))
    return [(a + n * twopi) / t for n in range(n0, n1 + 1)]


def frequency(amplitude, train, held, mesh, reader):
    """Intersect signed phase lifts; the held stop checks the fitted interval."""
    lo, hi = -np.pi, np.pi
    records = {}
    for t in train:
        b = reader.phase(amplitude(t))
        records[str(t)] = b
        turns = allowed_turns(b, t, lo, hi)
        if len(turns) != 1:
            raise ArithmeticError("A training appointment failed the unique branch test")
        point, e = turns[0], b["angle_radius"] / t
        lo, hi = max(lo, point - e), min(hi, point + e)
    test = reader.phase(amplitude(held))
    matched = len(allowed_turns(test, held, lo, hi)) == 1
    if not matched:
        raise ArithmeticError("A held two-quadrature frequency appointment failed")
    return {"frequency": [float(np.clip(point, lo, hi) * mesh), lo * mesh, hi * mesh],
            "train": records, "held": test, "held_tick": held, "held_agrees": matched}


def matrix_return(gate, ket):
    def amplitude(t):
        return np.conj(np.vdot(ket, np.linalg.matrix_power(gate, t) @ ket))
    return amplitude


def gauge_return(k, breaking, channel, delta):
    h = gauge.hamiltonian(k, GAUGE_GRID, breaking, gauge.LIGHT)
    x = np.zeros(len(h), complex)
    x[:len(channel)] = channel
    aux = h @ x
    # Coherently enroll the positive-energy quadrature of this one material channel.
    ket = (x + aux / np.linalg.norm(aux)) / np.sqrt(2) if np.linalg.norm(aux) > 1e-12 else x
    return matrix_return(expm(-1j * delta * h), ket)


def rest_null(mesh, winding):
    # The original routed walk with the coin removed; this is its exact one-bit
    # Fourier block. The +X coin travels right by one site on an accepted bit.
    q = 2 * np.pi * winding / (rest.LENGTH * mesh)
    gate = np.eye(2) * np.cos(q) - 1j * rest.guide.X * np.sin(q)
    return matrix_return(gate, np.ones(2) / np.sqrt(2))


def material_returns(excerpt, data, mesh):
    tape = rest.sphere.steps(excerpt)
    word = rest.sphere.first_word(excerpt)
    contrast = data["bookings"][str(mesh)]["contrast"]
    signals, sources = {}, {}
    for p in data["ports"]:
        gate, fired = rest.material(tape, p, word[p], contrast)
        raw, _ = rest.material(tape, p, word[p], np.sqrt(2.0))
        host, circle, _ = rest.modes(gate)
        sample = raw @ np.eye(3)[0]
        projected = circle[:, 0] * np.vdot(circle[:, 0], sample)
        probability = float(np.linalg.norm(projected)**2)
        if probability <= 1e-12:
            raise ArithmeticError("Archived return has no enrolled member")
        excited = matrix_return(gate, projected / np.sqrt(probability))
        axial = matrix_return(gate, host)
        signals[str(p)] = lambda t, e=excited, a=axial: e(t) * np.conj(a(t))
        sources[str(p)] = {"sector": word[p], "fired": len(fired), "enrollment": probability}
    return signals, sources


def combine(items):
    lo, hi = max(x[1] for x in items), min(x[2] for x in items)
    if lo > hi:
        raise ArithmeticError("Independent laboratories disagree")
    return [float(np.clip(np.mean([x[0] for x in items]), lo, hi)), lo, hi]


def quotient(a, b):
    if min(a[1], b[1]) <= 0:
        raise ValueError("Positive denominator and numerator must be resolved")
    return [a[0] / b[0], a[1] / b[2], a[2] / b[1]]


def product(a, factor):
    return [factor * x for x in a]


def intersects(a, b):
    return max(a[1], b[1]) <= min(a[2], b[2])


def bridge_run(mesh, delta, multiplier, break_map, channels, material, bits, readers):
    train, held = appointments(mesh)
    signals = {"Z": gauge_return(0, multiplier * break_map, channels["Z"][0], delta),
               "photon_rest": gauge_return(0, multiplier * break_map, channels["photon+"][0], delta)}
    for k in (1, 2):
        signals[f"guide{k}"] = rest_null(mesh, k)
        signals[f"light{k}"] = gauge_return(k, multiplier * break_map, channels["photon+"][0], delta)
    signals.update({f"port{p}": fun for p, fun in material.items()})
    # Coherent joint readout. Each arm uses a distinct factor of the same scheduled
    # material+guide apparatus. Its signed phase can be prepared and measured by
    # controlling the two path assignments on a Ramsey ancilla.
    for p, fun in material.items():
        signals[f"beat{p}"] = lambda t, f=fun: f(t) * np.conj(signals["Z"](t))
    labs = []
    for bank, tape in zip(readers, bits, strict=True):
        accepted = np.flatnonzero(tape)
        stop_ops = {str(t): int(accepted[t - 1]) + 1 for t in [*train, held]}
        readings = {name: frequency(fun, train, held, mesh, bank) for name, fun in signals.items()}
        labs.append({"opportunities": stop_ops, "channels": readings})
    fits = {name: combine([lab["channels"][name]["frequency"] for lab in labs]) for name in signals}
    rates = {}
    for k in (1, 2):
        # Compare the two measured null clocks after the known finite forward
        # difference versus exact translation correction on this winding.
        rates[str(k)] = product(quotient(fits[f"light{k}"], fits[f"guide{k}"]), 1 / np.sinc(k / GAUGE_GRID))
    if not intersects(rates["1"], rates["2"]):
        raise ArithmeticError("Second independent ruler winding failed the rate transfer")
    z = fits["Z"]
    scale = quotient([Z_GEV] * 3, z) if z[1] > 0 else None
    ports = {}
    for p in material:
        f = fits[f"port{p}"]
        predicted = [f[0] - z[0], f[1] - z[2], f[2] - z[1]]
        beat = fits[f"beat{p}"]
        if not intersects(predicted, beat):
            raise ArithmeticError("Independent signed joint beat does not confirm the two arm readings")
        ratio = quotient(f, z) if scale else None
        ports[p] = {"frequency": f, "beat": beat, "beat_from_separate_arms": predicted,
                    "ratio_to_Z": ratio, "energy_GeV": product(ratio, Z_GEV) if scale else None,
                    "physical_scale_sigma_GeV": ratio[0] * Z_SIGMA_GEV if scale else None}
    return {"field_chart_time_per_accepted_bit": delta, "rest_chart_time_per_accepted_bit": 1 / mesh,
            "breaking_multiplier": multiplier, "relative_rate_by_winding": rates,
            "Z_frequency": z, "neutral_null": fits["photon_rest"],
            "scale_GeV_per_rest_chart_frequency": scale,
            "scale_PDG_one_sigma": scale[0] * Z_SIGMA_GEV / Z_GEV if scale else None,
            "ports": ports, "labs": labs}


def run():
    data = raw_rest_inputs(json.loads((rest.HERE / "results.json").read_bytes()))
    if data["source_sha256"] != digest(rest.sphere.EXCERPT):
        raise ValueError("Rest-source digest changed")
    excerpt = json.loads(rest.sphere.EXCERPT.read_bytes())
    scan = next(s for s in json.loads(gauge.SEAM.read_bytes())["results"]
                if s["source_squared_mismatch"] == .64)
    coeff, intervals = gauge.measured_coefficients(scan, True)
    breaking, channels = gauge.source_map(*coeff, False)
    readers = [Reader(s) for s in np.random.SeedSequence(SEED).spawn(2)]
    out, sources = {}, {}
    for mesh in (1, 64):
        material, settings = material_returns(excerpt, data, mesh)
        sources[str(mesh)] = settings
        choices = {"common": (1 / mesh, 1.)}
        if mesh == 64:
            choices.update(literal=(1., 1.), double_rate=(2 / mesh, 1.),
                           double_break=(1 / mesh, 2.), unbroken=(1 / mesh, 0.))
        out[f"mesh{mesh}"] = {name: bridge_run(mesh, delta, mult, breaking, channels, material,
                                               data["clock_bits"], readers)
                              for name, (delta, mult) in choices.items()}
    if sum(x.count for x in readers) > BANK_LIMIT:
        raise ArithmeticError("Insufficient simultaneous confidence budget")
    return {"schema": "oph.mv.non_electron_clock_standard.v1", "seed": SEED,
            "Z_GeV": Z_GEV, "Z_one_sigma_GeV": Z_SIGMA_GEV, "PDG": PDG,
            "detector_coverage": .99, "bank_limit": BANK_LIMIT, "shots_per_quadrature": SHOTS,
            "actual_banks": sum(x.count for x in readers), "sources": sources,
            "stock_sha256": digest(gauge.SEAM), "level13_cell0_sha256": digest(rest.sphere.EXCERPT),
            "clock_tape_sha256": hashlib.sha256(json.dumps(data["clock_bits"]).encode()).hexdigest(),
            "gauge_rates": coeff.tolist(), "material_rate_ranges": intervals,
            "gauge_ring": {"sites": GAUGE_GRID, "length": gauge.LENGTH, "light_speed": gauge.LIGHT},
            "rest_ring": {"length": rest.LENGTH, "light_speed": 1.}, "bridge": out}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument("--write", action="store_true")
    group.add_argument("--check", action="store_true")
    args = p.parse_args()
    path = HERE / "results.json"
    content = json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    if args.write:
        path.write_text(content)
    elif content != path.read_text():
        raise SystemExit("Standard receipt changed")
    else:
        print("Non-electron clock standard reproduced.")


if __name__ == "__main__":
    main()
