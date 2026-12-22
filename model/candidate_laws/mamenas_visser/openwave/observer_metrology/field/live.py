"""Read a two-coordinate live pulse and a two-emitter fringe with blind remote ports."""

import argparse
import gzip
import hashlib
from itertools import product
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_family_measurements.family_hypotheses.sphere_replication import (
    __main__ as archive,
)
from model.experiments.mamenas_visser_family_measurements.nucleons import sphere
from model.experiments.mamenas_visser_family_measurements.rest_mass import (
    __main__ as rest,
)
from . import instrument as ring

HERE = Path(__file__).resolve().parent
SOURCE = archive.HERE / "bookings.json"
CLOCK = rest.HERE / "results.json"
STARTS = 2**38
BUDGET = 2**17
RADIUS = float(np.sqrt(np.log(2 * BUDGET / 0.01) / (2 * STARTS)))
SEEDS = (225071, 225079)
BIT = (0, 1)
CONTACTS = ((0, 1), (0, 4), (1, 2), (4, 3))
AMPLITUDES = (1 / 8, 1 / 4)
DIRECTIONS = ("x", "y", "held")
PHASES = ("0", "90", "180", "270", "dephased")
I3 = np.eye(3)


def hash_file(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def normalized(v):
    return v / np.linalg.norm(v)


def frame(row, ports):
    word, events = rest.material(sphere.steps(row), ports[0], 0, np.sqrt(2))
    if np.max(abs(word.imag)) > 1e-11:
        raise ArithmeticError("The archived source return was not real")
    z = normalized(word.real[:, 0])
    e = I3[np.argmin(abs(z))]
    x = normalized(e - (z @ e) * z)
    return x, np.cross(z, x), z, len(events)


def turns(ports):
    edges = [tuple(sorted((ports[a], ports[b]))) for a, b in CONTACTS]
    return edges, [law.seam_kraus(e, np.sqrt(2))[0][:3, :3] for e in edges]


def ray(v):
    return np.outer(v, v.conjugate())


def dark(a, b):
    """A polarization click relative to the prepared unit ray a."""
    return float(np.clip(1 - abs(np.vdot(a, b)) ** 2, 0, 1))


def yes_no(p):
    return np.array([1 - p, p])


def joint_bits(probs):
    values = np.array([1.0])
    for p in probs:
        values = np.multiply.outer(values, yes_no(p))
    return values.reshape((2,) * len(probs))


def drive_law(source, hosts, gates, early=False):
    """Complete four public and two terminal bits, conditional on the ordered contacts."""
    probs = np.zeros((2,) * (4 if early else 6))
    h, k = hosts
    for i, j in product(BIT, repeat=2):
        u = gates[0] if i else I3
        v = gates[1] if j else I3
        history = yes_no(dark(source, h) / 2)[i] * yes_no(dark(u @ source, k) / 2)[j]
        # A pure stock has positive AA and BB. Every contact also acts on the sender.
        if early:
            probs[i, j] = history * joint_bits((dark(h, h), dark(k, k)))
            continue
        last = joint_bits((dark(u @ h, h) / 2, dark(v @ k, k) / 2))
        for a, b in product(BIT, repeat=2):
            outputs = (gates[2] @ h if a else h, gates[3] @ k if b else k)
            clicks = [dark(host, end) for host, end in zip(hosts, outputs, strict=True)]
            probs[i, j, a, b] = history * last[a, b] * joint_bits(clicks)
    return probs


def draw(rng, p):
    p = np.asarray(p, dtype=float)
    if p.min() < -1e-11 or abs(1 - p.sum()) > 1e-10:
        raise ArithmeticError("Incomplete joint outcomes")
    flat = np.maximum(p.ravel().round(14), 0)
    return rng.multinomial(STARTS, flat / flat.sum()).reshape(p.shape)


def rates(table):
    return np.array([table[..., 1, :].sum(), table[..., :, 1].sum()]) / STARTS


def signed_gain(probes, direction):
    # Each branch has at most two source contractions on normalized pure preparations.
    def scaled(t):
        diff = probes[direction, t] - probes[direction, -t]
        return (1 + t * t) ** 2 * diff / (2 * t)

    return (4 * scaled(AMPLITUDES[0]) - scaled(AMPLITUDES[1])) / 3


GAIN_RADIUS = RADIUS * sum(
    w * (1 + t * t) ** 2 / t for w, t in zip((4 / 3, 1 / 3), AMPLITUDES, strict=True)
)


def response_matrix(gains):
    mat = np.column_stack([gains[name] for name in ("x", "y")])
    possible = []
    for signs in product((-1, 1), repeat=4):
        corners = mat + GAIN_RADIUS * np.reshape(signs, (2, 2))
        possible.append(float(np.linalg.det(corners)))
    prediction = mat @ [0.6, 0.8]
    return {
        "far_by_drive": mat.tolist(),
        "entry_radius": GAIN_RADIUS,
        "determinant_interval": [min(possible), max(possible)],
        "diagonal_drive_measured": gains["held"].tolist(),
        "diagonal_drive_predicted": prediction.tolist(),
        "held_residual": (gains["held"] - prediction).tolist(),
        "held_residual_radius": 2.4 * GAIN_RADIUS,
    }


def pulse_scans(rng, xyz, native_gates, arm):
    x, y, z = xyz
    dirs = dict(zip(DIRECTIONS, (x, y, 0.6 * x + 0.8 * y), strict=True))
    hosts = (z, z) if arm == "homogeneous" else (normalized(z + x), normalized(z + y))
    gates = [I3] * 4 if arm == "pinch" else native_gates
    clamps = {}
    for a, b in product(BIT, repeat=2):
        outcomes = (
            gates[2] @ hosts[0] if a else hosts[0],
            gates[3] @ hosts[1] if b else hosts[1],
        )
        clamps[a, b] = draw(
            rng, joint_bits([dark(h, o) for h, o in zip(hosts, outcomes, strict=True)])
        )
    observations, early, residual = [], [], []
    probes = {}
    for name, direction in dirs.items():
        for t in (0, -1 / 8, 1 / 8, -1 / 4, 1 / 4):
            source = normalized(z + t * direction)
            table = draw(rng, drive_law(source, hosts, gates))
            prior = draw(rng, drive_law(source, hosts, gates, early=True))
            probes[name, t] = rates(table)
            final_word = table.sum(axis=(0, 1, 4, 5)) / STARTS
            forecast = sum(final_word[a, b] * rates(clamps[a, b]) for a, b in clamps)
            residual.extend(abs(forecast - rates(table)))
            early.extend(rates(prior))
            observations.append(
                {
                    "direction": name,
                    "tilt": t,
                    "visits_and_far": table.tolist(),
                    "first_two_and_far": prior.tolist(),
                }
            )
    gains = {name: signed_gain(probes, name) for name in dirs}
    report = response_matrix(gains)
    report.update(
        max_abs_clamp_forecast_error=max(residual),
        clamp_error_radius=6 * RADIUS,
        largest_early_rate=max(early),
        early_rate_upper=max(early) + RADIUS,
    )
    return report, {
        "clamped_last_far": {f"{a}{b}": v.tolist() for (a, b), v in clamps.items()},
        "source_banks": observations,
    }


def phase_source(x, z, phase):
    left, right = np.kron(x, z), np.kron(z, x)
    mixture = (ray(left) + ray(right)) / 2
    if phase == "dephased":
        return mixture
    return ray((left + np.exp(1j * np.deg2rad(int(phase))) * right) / np.sqrt(2))


def analyzers(x, z):
    return {
        "X": (normalized(x + z), normalized(x - z)),
        "Y": (normalized(x + 1j * z), normalized(x - 1j * z)),
        "Z": (x, z),
    }


def phase_banks(rng, xyz, gates):
    """Apply both booked turns to the emitters and receivers, then read local ternary signs."""
    x, _, z = xyz
    basis = analyzers(x, z)
    ref = ray(np.kron(z, z))
    quiet = phase_source(x, z, "dephased")
    raw, readings = {}, {}
    # In this source, each independent AA and AB comparison has a negative rate of 1/4;
    # receivers are pure, so BB is plus and every negative AB fires, regardless of AA.
    for phase in PHASES:
        source = phase_source(x, z, phase)
        marg = np.trace(source.reshape(3, 3, 3, 3), axis1=1, axis2=3)
        marg2 = np.trace(source.reshape(3, 3, 3, 3), axis1=0, axis2=2)
        booking = []
        for marginal in (marg, marg2):
            aa = (1 - np.trace(marginal @ marginal).real) / 2
            ab = (1 - np.vdot(z, marginal @ z).real) / 2
            booking.append(joint_bits((aa, ab)))
        weights = np.multiply.outer(*booking)
        raw[phase], readings[phase] = {}, {}
        for label, initial in (
            ("near", source),
            ("native_far", ref),
            ("coherent_far", source),
            ("measured_then_exchanged", quiet),
        ):
            raw[phase][label], readings[phase][label] = {}, {}
            for ax, ay in (("X", "X"), ("X", "Y"), ("Z", "Z")):
                p = np.zeros((2, 2, 2, 2, 3, 3))
                for b, c in product(BIT, repeat=2):
                    u, v = gates[2] if b else I3, gates[3] if c else I3
                    uv = np.kron(u, v)
                    rho = uv @ initial @ uv.conj().T
                    effects = []
                    for g, axis in ((u, ax), (v, ay)):
                        first = [ray(g @ k) for k in basis[axis]]
                        effects.append([*first, I3 - sum(first)])
                    local = np.array(
                        [
                            np.trace(rho @ np.kron(a, d)).real
                            for a, d in product(*effects)
                        ]
                    ).reshape(3, 3)
                    p[:, b, :, c] = weights[:, b, :, c, None, None] * local
                observed = draw(rng, p)
                name = ax + ay
                hist = observed.sum(axis=(0, 1, 2, 3))
                raw[phase][label][name] = observed.tolist()
                readings[phase][label][name] = float(
                    (hist[0, 0] + hist[1, 1] - hist[0, 1] - hist[1, 0]) / STARTS
                )
    summary = {}
    for label in readings["0"]:
        real = (readings["0"][label]["XX"] - readings["180"][label]["XX"]) / 2
        imag = (readings["90"][label]["XY"] - readings["270"][label]["XY"]) / 2
        summary[label] = {
            "cosine_contrast": real,
            "sine_contrast": imag,
            "ZZ_at_zero": readings["0"][label]["ZZ"],
            "dephased_XX": readings["dephased"][label]["XX"],
        }
    return {
        "signed_mean_radius": 2 * RADIUS,
        "contrasts": summary,
        "all_signed_reads": readings,
    }, raw


def run(stock, clocks):
    chosen = ring.select(stock["cells"])
    banks = [np.random.default_rng(s) for s in SEEDS]
    out, raw = [], []
    for level in (12, 13):
        root, (row, centre, ports) = next(
            (k, v) for lev, k, v in chosen if lev == level and v
        )
        x, y, z, fired = frame(row, ports)
        edges, gates = turns(ports)
        results, records = [], []
        for rng, bits in zip(banks, clocks, strict=True):
            early, late = [i for i, b in enumerate(bits, 1) if b][1:4:2]
            lab = {"early_and_late_opportunities": [early, late]}
            rec = {}
            for arm in ("biased", "homogeneous", "pinch"):
                lab[arm], rec[arm] = pulse_scans(rng, (x, y, z), gates, arm)
            lab["phase"], rec["phase"] = phase_banks(rng, (x, y, z), gates)
            results.append(lab)
            records.append(rec)
        origin = {
            "level": level,
            "root": root,
            "cell": row["cell"],
            "centre": centre,
            "ordered_ports": ports,
            "ordered_native_edges": edges,
            "source_firings": fired,
        }
        out.append({**origin, "labs": results})
        raw.append({**origin, "labs": records})
    # Bound every raw joint histogram cell, its reduced table and the indicator
    # or signed mean used in the intervals. Derived intervals use this one event.
    pulse_functions = 3 * (15 * (64 + 16 + 2 + 2 + 4) + 4 * (4 + 2))
    phase_functions = len(PHASES) * 4 * 3 * (16 * 9 + 9 + 1)
    counted = len(out) * len(SEEDS) * (pulse_functions + phase_functions)
    if counted > BUDGET:
        raise ArithmeticError("Simultaneous coverage budget exceeded")
    result = {
        "schema": "oph.mv.live-polarization-aperture.v1",
        "seeds": SEEDS,
        "starts_per_setting": STARTS,
        "simultaneous_coverage": 0.99,
        "budget": BUDGET,
        "bounded_function_upper": counted,
        "indicator_radius": RADIUS,
        "amplitudes": AMPLITUDES,
        "levels": out,
        "eligible_groups": sum(v is not None for _, _, v in chosen),
        "offered_groups": len(chosen),
        "source_sha256": hash_file(SOURCE),
        "clock_sha256": hash_file(CLOCK),
        "protocol_sha256": hash_file(HERE / "LIVE_PROTOCOL.frozen.txt"),
    }
    return result, raw


def replay(stock, clocks, check):
    result, raw = run(stock, clocks)
    encoded = json.dumps(raw, separators=(",", ":"), allow_nan=False).encode()
    result["histograms_sha256"] = hashlib.sha256(encoded).hexdigest()
    text = json.dumps(result, indent=1, allow_nan=False) + "\n"
    counts, summary = HERE / "live_counts.json.gz", HERE / "live_results.json"
    if check:
        if text != summary.read_text() or encoded != gzip.decompress(
            counts.read_bytes()
        ):
            raise SystemExit("Live source-response or fringe receipts differ")
    else:
        summary.write_text(text)
        counts.write_bytes(gzip.compress(encoded, mtime=0))
    print(
        "Both live response matrices, held probes, source fringes and remote controls reproduce."
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    replay(
        json.loads(SOURCE.read_bytes()),
        json.loads(CLOCK.read_bytes())["clock_bits"],
        args.check,
    )


if __name__ == "__main__":
    main()
