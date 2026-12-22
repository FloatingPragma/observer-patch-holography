"""Compare an internal scalar perturbation with three independently clocked vector responses."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as mv
from model.experiments.mamenas_visser_family_measurements.gauge_bosons.mass import (
    __main__ as gauge,
)
from model.experiments.mamenas_visser_family_measurements.nucleons import sphere
from model.experiments.mamenas_visser_family_measurements.rest_mass import (
    __main__ as rest,
)

HERE = Path(__file__).resolve().parent
STARTS, BOOK, LIMIT = 2**26, 2**18, 32768
SEEDS = (370903, 370919)
TRAIN, HELD = (1, 2, 4, 8, 16, 32), (3, 7, 13, 25)
STOPS = TRAIN + HELD
ARMS = (
    "native",
    "live",
    "contrast",
    "clock_gain",
    "radial",
    "read_and_feed",
    "charged_only",
)
FIELDS = ("W+", "Z", "photon+")
NATIVE = ("port4", "port10", "hand")
PORTS = (1, 2, 4, 10)
OMEGA = np.eye(3).ravel() / np.sqrt(3)
XI = np.diag(np.exp(2j * np.pi * np.arange(3) / 3)).ravel() / np.sqrt(3)
SCALAR = np.column_stack((XI, OMEGA))
X = np.array([[0, 1], [1, 0]])
Z = np.diag([1, -1])
I2 = np.eye(2)
HERALD = np.trace(np.outer(OMEGA, OMEGA.conj()) @ (np.eye(9) / 9)).real


def draw(rng, n, p):
    p = np.asarray(p, float).round(13)
    if min(p) < -1e-12 or abs(sum(p) - 1) > 1e-10:
        raise ArithmeticError("Incomplete or negative probability bank")
    p = np.maximum(p, 0)
    return rng.multinomial(n, p / p.sum())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def radius(n):
    return np.sqrt(2 * np.log(2 * LIMIT / 0.01) / n)


def operators(tape, sectors, settings):
    word = {p: np.eye(3, dtype=complex) for p in PORTS}
    for (a, b, edge, _), s in zip(tape, settings, strict=True):
        for p in (a, b):
            if p in word:
                word[p] = rest.turn(tuple(edge), float(s), sectors[p]) @ word[p]
    return word


def live(rng, tape, sectors):
    rho = [mv.SECTORS[s].astype(complex) / 3 for s in sectors]
    settings, banks, drift = [], [], 0.0
    for a, b, edge, _ in tape:
        counts = []
        for i, j in ((a, a), (b, b), (a, b)):
            prob = (1 + np.trace(rho[i] @ rho[j]).real) / 2
            counts.append(int(draw(rng, BOOK, [prob, 1 - prob])[0]))
        phi = np.clip(2 * (counts[0] + counts[1] - 2 * counts[2]) / BOOK, 0, 2)
        s = np.sqrt(phi)
        settings.append(float(s))
        banks.append(counts)
        for index in (a, b):
            sl = slice(3 * sectors[index], 3 * sectors[index] + 3)
            u = rest.turn(tuple(edge), float(s), sectors[index])
            rho[index][sl, sl] = u @ rho[index][sl, sl] @ u.conj().T
            drift = max(drift, np.max(abs(rho[index] - mv.SECTORS[sectors[index]] / 3)))
    return settings, {
        "plus_AA_BB_AB": banks,
        "published_contrasts": settings,
        "maximum_marginal_drift": float(drift),
    }


def contrast_calibration(rng, s):
    a = np.array([1, 0, 0], float)
    b = np.array([np.sqrt(max(0.0, 1 - s * s / 2)), min(1.0, s / np.sqrt(2)), 0])
    plus = []
    for u, v in ((a, a), (b, b), (a, b)):
        p = (1 + abs(np.vdot(u, v)) ** 2) / 2
        plus.append(int(draw(rng, BOOK, [p, 1 - p])[0]))
    phi = 2 * (plus[0] + plus[1] - 2 * plus[2]) / BOOK
    # The two pure self-SWAPs are deterministic; phi=4(1-p_AB).
    half = 2 * radius(BOOK)
    return {
        "plus_AA_BB_AB": plus,
        "squared_mismatch": phi,
        "interval": [max(0, phi - half), min(2, phi + half)],
    }


def chart():
    scan = next(
        s
        for s in json.loads(gauge.SEAM.read_bytes())["results"]
        if s["source_squared_mismatch"] == 0.64
    )
    (gw, gy), inputs = gauge.measured_coefficients(scan, True)
    mass, channels = gauge.source_map(gw, gy, False)
    h = gauge.hamiltonian(0, 64, mass, gauge.LIGHT)
    probes = {}
    for name in FIELDS:
        x = np.zeros(len(h), complex)
        x[:12] = channels[name][0]
        aux = h @ x
        probes[name] = (
            (x + aux / np.linalg.norm(aux)) / np.sqrt(2)
            if np.linalg.norm(aux) > 1e-12
            else x
        )
    return (
        mass,
        probes,
        {
            "material_rates": [float(gw), float(gy)],
            "rate_intervals": inputs,
            "source_sha256": sha(gauge.SEAM),
        },
    )


def chart_returns(mass, probes, arm, high):
    active = mass.copy()
    if high and arm in ("radial", "read_and_feed"):
        active *= 1.25
    if high and arm == "charged_only":
        active[:2] *= 1.25
    eig, basis = np.linalg.eigh(gauge.hamiltonian(0, 64, active, gauge.LIGHT))
    result = {}
    for field, ket in probes.items():
        weights = abs(basis.conj().T @ ket) ** 2
        rate = weights @ eig
        if np.sum(weights * (eig - rate) ** 2) > 1e-12:
            raise ArithmeticError(
                "The fixed material field is outside the positive unit-return line"
            )
        result[field] = [
            complex(weights @ np.exp(-1j * eig * n)) for n in exposure(arm, high)
        ]
    return result


def exposure(arm, high):
    return [t * (5 if high and arm == "clock_gain" else 4) for t in STOPS]


def transported_scalar(word, n):
    pair = np.kron(
        np.linalg.matrix_power(word[1], n), np.linalg.matrix_power(word[2], n)
    )
    return pair, pair @ SCALAR


def observed_tag_probabilities(word, n, branch):
    pair, analyzer = transported_scalar(word, n)
    outgoing = pair @ SCALAR[:, branch]
    probabilities = abs(analyzer.conj().T @ outgoing) ** 2
    if abs(sum(probabilities) - 1) > 1e-10:
        raise ArithmeticError("The prepared scalar left the calibrated tag subspace")
    return probabilities / probabilities.sum()


def scalar_calibration(rng, word, n):
    pair, analyzer = transported_scalar(word, n)
    check = {}
    for idx, tag in enumerate(("low", "high")):
        v = pair @ SCALAR[:, idx]
        p = abs(analyzer.conj().T @ v) ** 2
        check[tag] = draw(
            rng, STARTS, [1 - HERALD, *(HERALD * p), HERALD * (1 - sum(p))]
        ).tolist()
    # The complementary analyzer also reads a newly heralded superposition
    # in the same transported frame; the orthogonal space is retained.
    summ = SCALAR @ np.ones(2) / np.sqrt(2)
    p = abs(np.vdot(analyzer @ np.ones(2) / np.sqrt(2), pair @ summ)) ** 2
    check["coherent_plus"] = draw(
        rng, STARTS, [1 - HERALD, HERALD * p, HERALD * (1 - p)]
    ).tolist()
    return check


def local_read(word, source_word, n):
    obs = {}
    for p in (4, 10):
        obs[f"port{p}"] = float(np.trace(np.linalg.matrix_power(word[p], n)).real / 3)
    obs["hand"] = float(np.trace(np.linalg.matrix_power(source_word[4], n)).real / 3)
    return obs


def response_banks(rng, values, observed, fields):
    all_reads = {}
    estimates = {"low": {}, "high": {}}
    for pos, t in enumerate(STOPS):
        panel = {}
        for field in fields:
            raw = []
            for quadrature in ("real",) if field in NATIVE else ("real", "imag"):
                rates = [
                    getattr(values[high][pos][field], quadrature) for high in (0, 1)
                ]
                entries = [1 - HERALD]
                # Sum out the hidden preparation switch. Both recorded signs
                # come from this start, with a separately propagated tag analyzer.
                for output in (0, 1):
                    for sign in (1, -1):
                        entries.append(
                            HERALD
                            / 4
                            * sum(
                                observed[branch][pos][output]
                                * (1 + sign * rates[branch])
                                for branch in (0, 1)
                            )
                        )
                raw.append(draw(rng, STARTS, entries).tolist())
            panel[field] = raw
            for idx, label in enumerate(("low", "high")):
                components = []
                for row in raw:
                    plus, minus = row[1 + 2 * idx : 3 + 2 * idx]
                    accepted = plus + minus
                    components.append(((plus - minus) / accepted, radius(accepted)))
                estimates[label].setdefault(field, {})[t] = components
        all_reads[str(t)] = panel
    return all_reads, estimates


def possible(banks, n, bounds):
    lo, hi = bounds
    if len(banks) == 1:
        val, err = banks[0]
        # Inverting the normalized SO(3) character uses every polarization.
        a, b = np.clip((3 * np.array([val - err, val + err]) - 1) / 2, -1, 1)
        upper, lower = np.arccos(a), np.arccos(b)
        arcs = [(lower, upper), (-upper, -lower)]
    else:
        (xr, xe), (yi, ye) = banks
        z = complex(xr, -yi)
        err = np.arcsin(min(1, np.hypot(xe, ye) / abs(z)))
        arcs = [(np.angle(z) - err, np.angle(z) + err)]
    candidates = []
    for a, b in arcs:
        first = int(np.ceil((n * lo - b) / (2 * np.pi)))
        last = int(np.floor((n * hi - a) / (2 * np.pi)))
        for k in range(first, last + 1):
            candidates.append(
                [max(lo, (a + 2 * np.pi * k) / n), min(hi, (b + 2 * np.pi * k) / n)]
            )
    return candidates


def intersect_aliases(arcs, measurement, t):
    candidates = sorted(
        candidate for arc in arcs for candidate in possible(measurement, t, arc)
    )
    merged = []
    for lo, hi in candidates:
        if merged and lo <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], hi)
        else:
            merged.append([lo, hi])
    return merged


def fit(panel):
    arcs = [[0.0, float(np.pi)]]
    for t in TRAIN:
        arcs = intersect_aliases(arcs, panel[t], t)
    if len(arcs) != 1:
        raise ArithmeticError(
            "Training did not resolve one connected single-frequency interval"
        )
    bounds = arcs[0]
    passes = [bool(possible(panel[t], t, bounds)) for t in HELD]
    for t in HELD:
        arcs = intersect_aliases(arcs, panel[t], t)
    if not arcs or not all(passes):
        raise ArithmeticError("The held pulse train rejected a common frequency")
    return {
        "per_nominal_word": [float(v / 4) for v in bounds],
        "held_consistent": passes,
        "joint_held_consistent": True,
    }


def response(shifts):
    low, high = shifts["low"], shifts["high"]
    result = {}
    a, b = low["hand"]["per_nominal_word"], high["hand"]["per_nominal_word"]
    for field in low:
        x = low[field]["per_nominal_word"]
        y = high[field]["per_nominal_word"]
        entry = {"difference_per_nominal_word": [y[0] - x[1], y[1] - x[0]]}
        if x[0] > 0:
            entry["fractional_change"] = [y[0] / x[1] - 1, y[1] / x[0] - 1]
            entry["fractional_change_against_hand"] = [
                y[0] * a[0] / (x[1] * b[1]) - 1,
                y[1] * a[1] / (x[0] * b[0]) - 1,
            ]
        result[field] = entry
    return result


def bell_test(rng, values, arm):
    # A fixed local reference removes the low-tag phase at the seventh mark.
    cut = STOPS.index(7)
    result = {}
    for field in FIELDS:
        f0, f1 = [v[cut][field] for v in values]
        # Path 0 bypasses the chart. Path 1 receives its measured positive
        # return phase, then the fixed inverse low-tag phase on both branches.
        psi = np.array([1, f0 * np.conj(f0), 1, f1 * np.conj(f0)], complex) / 2
        if abs(np.linalg.norm(psi) - 1) > 1e-10:
            raise ArithmeticError("Interference source lost its reference")
        rho = np.outer(psi, psi.conj())
        if arm in ("read_and_feed", "clock_gain", "contrast"):
            rho[:2, 2:] = 0
            rho[2:, :2] = 0
        rows = []
        correlations = []
        for a in (Z, X):
            for b in ((X + Z) / np.sqrt(2), (X - Z) / np.sqrt(2)):
                p = []
                for s in (1, -1):
                    for k in (1, -1):
                        meter = np.kron((I2 + s * a) / 2, (I2 + k * b) / 2)
                        p.append(np.trace(meter @ rho).real)
                raw = draw(
                    rng, STARTS, [1 - HERALD, *(HERALD * np.asarray(p))]
                ).tolist()
                rows.append(raw)
                tot = sum(raw[1:])
                correlations.append(
                    ((raw[1] - raw[2] - raw[3] + raw[4]) / tot, radius(tot))
                )
        statistic = sum(
            c[0] * sign for c, sign in zip(correlations, [1, 1, 1, -1], strict=True)
        )
        half = sum(c[1] for c in correlations)
        result[field] = {
            "refused_then_joint_signs": rows,
            "S": statistic,
            "interval": [statistic - half, statistic + half],
        }
    return result


def run():
    archive = json.loads(sphere.EXCERPT.read_bytes())
    sectors = sphere.first_word(archive) + [p["peer_sector"] for p in archive["peers"]]
    if any(sectors[p] != 1 for p in PORTS):
        raise ValueError(
            "The archived scalar and both target ports must share the sharp triplet"
        )
    tape = sphere.steps(archive)
    settings = np.array([np.sqrt(2.0) if sign < 0 else 0.0 for _, _, _, sign in tape])
    full = operators(tape, sectors, settings)
    soft = operators(tape, sectors, 0.75 * settings)
    mass, probes, rates = chart()
    clocks = json.loads((rest.HERE / "results.json").read_bytes())["clock_bits"]
    labs = []
    for seed, bits in zip(SEEDS, clocks, strict=True):
        rng = np.random.default_rng(seed)
        new_settings, liveraw = live(rng, tape, sectors)
        adapt = operators(tape, sectors, new_settings)
        lab = {
            "seed": seed,
            "clock_bits": bits,
            "opportunities": {
                str(t): int(np.flatnonzero(bits)[t - 1] + 1) for t in STOPS
            },
            "live_booking": liveraw,
            "contrast_standards": {
                a: contrast_calibration(rng, s)
                for a, s in (("low", 0.75 * np.sqrt(2)), ("high", np.sqrt(2)))
            },
            "arms": {},
        }
        for arm in ARMS:
            values, observed = [], []
            source_cal = {}
            for high in (False, True):
                word = (
                    adapt
                    if arm == "live"
                    else soft
                    if arm == "contrast" and not high
                    else full
                )
                times = exposure(arm, high)
                fields = chart_returns(mass, probes, arm, high)
                values.append(
                    [
                        {
                            **local_read(word, full, n),
                            **{f: fields[f][i] for f in FIELDS},
                        }
                        for i, n in enumerate(times)
                    ]
                )
                observed.append(
                    [observed_tag_probabilities(word, n, int(high)) for n in times]
                )
                source_cal["high" if high else "low"] = scalar_calibration(
                    rng, word, times[STOPS.index(7)]
                )
            raw, ests = response_banks(rng, values, observed, (*NATIVE, *FIELDS))
            measured = {
                source: {name: fit(rows) for name, rows in field.items()}
                for source, field in ests.items()
            }
            lab["arms"][arm] = {
                "source_analyzer": source_cal,
                "joint_counts": raw,
                "lines": measured,
                "response": response(measured),
                "complementary": bell_test(rng, values, arm),
            }
        labs.append(lab)
    return {
        "schema": "oph.mv.scalar_to_vector.v1",
        "source_sha256": sha(sphere.EXCERPT),
        "protocol_sha256": sha(HERE / "PROTOCOL.md"),
        "level": 13,
        "cell": 0,
        "source_ports": [1, 2],
        "material_ports": [4, 10],
        "training": list(TRAIN),
        "held": list(HELD),
        "source_order": ["low_traceless", "high_trace"],
        "line_bank_order": [
            "joint_source_filter_refused",
            "low_plus",
            "low_minus",
            "high_plus",
            "high_minus",
        ],
        "shots_per_joint_bank": STARTS,
        "booking_shots": BOOK,
        "simultaneous_component_limit": LIMIT,
        "nominal_words_per_tick": 4,
        "coupling_inputs": rates,
        "labs": labs,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    result = run()
    path = HERE / "results.json"
    if args.check:
        if json.loads(path.read_bytes()) != result:
            raise SystemExit("Scalar susceptibility receipt differs")
        print("Scalar, vector, clock and complementary records reproduced.")
    else:
        path.write_text(json.dumps(result, indent=1, allow_nan=False) + "\n")
        print(path)


if __name__ == "__main__":
    main()
