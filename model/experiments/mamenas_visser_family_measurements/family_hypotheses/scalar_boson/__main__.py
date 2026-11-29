"""Test a native two-triplet scalar against measured rotations and an independent phase."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.stats import beta

from model.candidate_laws.mamenas_visser import candidate as mv
from model.experiments.mamenas_visser_family_measurements.nucleons import sphere
from model.experiments.mamenas_visser_family_measurements.rest_mass import (
    __main__ as rest,
)

HERE = Path(__file__).resolve().parent
N, BOOK = 2**26, 2**16
LIMIT, ALPHA = 8192, 0.01
TAIL = ALPHA / (2 * LIMIT)
EPS = np.sqrt(np.log(1 / TAIL) / (2 * N))
ROT_ERR = 12 * EPS  # nearest SO(3) fit, nine signed entries of radius 2*EPS
PORTS = (4, 10)
NWORDS = (1, 2, 4, 7, 13)
TRAIN = (1, 2, 4, 8, 16, 32)
HOLD = (3, 7, 13, 25)
DELTA = 0.17
OMEGA = np.eye(3).ravel() / np.sqrt(3)
P0 = np.outer(OMEGA, OMEGA)
SWAP = np.eye(9).reshape(3, 3, 3, 3).transpose(1, 0, 2, 3).reshape(9, 9)
DEPH = np.diag(OMEGA**2)
SEEDS = (680471, 680489)


def clip(q):
    if not -1e-9 < q < 1 + 1e-9:
        raise ArithmeticError("Invalid probability")
    return np.clip(round(float(q), 13), 0, 1)


class Station:
    def __init__(self, seed):
        self.rng = np.random.default_rng(seed)
        self.banks = 0

    def yes(self, probability, shots=N):
        self.banks += 1
        return int(self.rng.binomial(shots, clip(probability)))

    def rate(self, probability):
        k = self.yes(probability)
        lower = beta.ppf(TAIL, k, N - k + 1) if k else 0.0
        upper = beta.isf(TAIL, k + 1, N - k) if k < N else 1.0
        return {"yes": k, "fraction": k / N, "interval": [lower, upper]}


def read_rotation(reader, rot):
    """Three circular stocks, three calibrated first moments, without a bypass arm."""
    basis = np.eye(3)
    rows = []
    for axis in basis:
        meter = (np.eye(3) + 1j * mv.hat(axis)) / 2
        entries = []
        for j in range(3):
            prepared = (basis[(j + 1) % 3] + 1j * basis[(j + 2) % 3]) / np.sqrt(2)
            received = rot @ prepared
            entries.append(reader.yes(np.vdot(received, meter @ received).real))
        rows.append(entries)
    measured = 2 * np.array(rows) / N - 1
    a, _, b = np.linalg.svd(measured)
    best = a @ np.diag([1.0, 1.0, np.linalg.det(a @ b)]) @ b
    angle = np.arccos(np.clip((np.trace(best) - 1) / 2, -1, 1))
    radius = 2 * np.arcsin(ROT_ERR / (2 * np.sqrt(2)))
    return best, {
        "positive_component_counts": rows,
        "fitted_rotation": best.tolist(),
        "rotation_angle": angle,
        "angle_interval": [max(0.0, angle - radius), min(np.pi, angle + radius)],
    }


def turns(tape, settings, sectors):
    operators = {p: np.eye(3) for p in PORTS}
    effort = {p: 0.0 for p in PORTS}
    active = {p: 0 for p in PORTS}
    for (a, b, labels, _), phi in zip(tape, settings, strict=True):
        for p in PORTS:
            if p in (a, b):
                op = rest.turn(tuple(labels), np.sqrt(phi), sectors[p])
                if np.max(abs(op.imag)) > 1e-11:
                    raise ValueError("Registered real triplet was lost")
                operators[p] = op.real @ operators[p]
                effort[p] += phi
                active[p] += int(phi > 0)
    return operators, effort, active


def model_return(left, right, dephased=False):
    relative = left.T @ right
    if dephased:
        return np.sum(np.diag(relative) ** 2) / 9
    return np.trace(relative) ** 2 / 9


def direct_return(reader, gate, incoherent=False):
    state = DEPH if incoherent else P0
    return reader.rate(np.trace(P0 @ gate @ state @ gate.conj().T).real)


def compare_return(reader, gate, left, right, blocks, incoherent=False):
    read = direct_return(reader, gate, incoherent)
    point = float(clip(model_return(left, right, incoherent)))
    # At most 'blocks' measured rotation factors across the two arms.
    margin = 2 * blocks * ROT_ERR / np.sqrt(3)
    predicted = [max(0.0, point - margin), min(1.0, point + margin)]
    ok = max(read["interval"][0], predicted[0]) <= min(
        read["interval"][1], predicted[1]
    )
    if not ok:
        raise ArithmeticError(
            "A held scalar reading disagrees with the constituent prediction"
        )
    return {
        "scalar": read,
        "from_constituents": point,
        "forecast_interval": predicted,
        "agrees": bool(ok),
    }


def crossed_words(reader, ops):
    records = {}
    for n in NWORDS:
        a, b = [np.linalg.matrix_power(ops[p], n) for p in PORTS]
        aa, ma = read_rotation(reader, a)
        bb, mb = read_rotation(reader, b)
        pair = np.kron(a, b)
        straight = pair @ SWAP @ SWAP @ pair
        crossed = SWAP @ pair @ SWAP @ pair
        cases = {
            "matched4": compare_return(reader, np.kron(a, a), aa, aa, 0),
            "matched10": compare_return(reader, np.kron(b, b), bb, bb, 0),
            "differential": compare_return(reader, pair, aa, bb, 2),
            "straight_two_blocks": compare_return(
                reader, straight, aa @ aa, bb @ bb, 4
            ),
            "crossed_two_blocks": compare_return(reader, crossed, bb @ aa, aa @ bb, 4),
        }
        crossed_read = cases["crossed_two_blocks"]["scalar"]
        lo, hi = crossed_read["interval"]
        if lo > 1 / 9:
            # A proper three-dimensional rotation has trace at least -1.
            # This resolves the sign of the trace amplitude directly from data.
            cases["crossed_two_blocks"]["commutator_frobenius_from_scalar"] = [
                np.sqrt(6 * (1 - np.sqrt(probability)))
                for probability in (crossed_read["fraction"], hi, lo)
            ]
        records[str(n)] = {"constituents": {"4": ma, "10": mb}, "held": cases}
    return records


def reference_axis(gate):
    _, _, vectors = np.linalg.svd(gate - np.eye(3))
    axis = vectors[-1]
    vector = (np.outer(axis, axis) - np.eye(3) / 3).ravel()
    return vector / np.linalg.norm(vector)


def quartet(reader, gate, rho, n, d):
    powered = np.linalg.matrix_power(gate, n)
    received = powered @ rho @ powered.conj().T
    x = (OMEGA + d) / np.sqrt(2)
    y = (OMEGA + 1j * d) / np.sqrt(2)
    counts = [reader.yes(np.vdot(v, received @ v).real) for v in (x, y)]
    means = 2 * np.array(counts) / N - 1
    visibility = np.linalg.norm(means)
    error = 2 * np.sqrt(2) * EPS
    return {
        "positive_XY": counts,
        "contrast": float(visibility),
        "phase": float(np.arctan2(means[1], means[0])),
        "phase_radius": float(np.arcsin(error / visibility))
        if error < visibility
        else None,
    }


def lift(read, n, lower, upper):
    x, e = read["phase"], read["phase_radius"]
    start = int(np.ceil((n * lower - x - e) / (2 * np.pi)))
    stop = int(np.floor((n * upper - x + e) / (2 * np.pi)))
    return [(x + j * 2 * np.pi) / n for j in range(start, stop + 1)]


def extra_phase(reader, rotation):
    common = np.kron(rotation, rotation)
    ref = reference_axis(rotation)
    if np.max(abs(common @ ref - ref)) > 1e-12:
        raise ArithmeticError("Traceless material reference failed")
    initial = (OMEGA + ref) / np.sqrt(2)
    pure = np.outer(initial, initial)
    mixture = (P0 + np.outer(ref, ref)) / 2
    phase = np.eye(9) + (np.exp(-1j * DELTA) - 1) * P0
    cases = {}
    for name, gate, source in (
        ("native", common, pure),
        ("singlet_phase", phase @ common, pure),
        ("dephased", common, mixture),
    ):
        reads = {str(n): quartet(reader, gate, source, n, ref) for n in (*TRAIN, *HOLD)}
        control = reader.rate(
            abs(np.vdot(ref, np.linalg.matrix_power(gate, 32) @ ref)) ** 2
        )
        projective = direct_return(reader, np.linalg.matrix_power(gate, 32))
        row = {
            "records": reads,
            "reference_survival_32": control,
            "trace_survival_32": projective,
        }
        if name != "dephased":
            lo, hi = -np.pi, np.pi
            for n in TRAIN:
                q = reads[str(n)]
                vals = lift(q, n, lo, hi)
                if len(vals) != 1:
                    raise ArithmeticError("Ambiguous or absent phase branch")
                delta = vals[0]
                radius = q["phase_radius"] / n
                lo, hi = max(lo, delta - radius), min(hi, delta + radius)
            held = [len(lift(reads[str(n)], n, lo, hi)) == 1 for n in HOLD]
            if not all(held):
                raise ArithmeticError("A held differential singlet phase failed")
            row.update(
                phase_per_word=float(np.clip(delta, lo, hi)),
                interval=[lo, hi],
                held_agrees=held,
            )
        cases[name] = row
    return cases


def live_word(reader, tape, sectors):
    stocks = [mv.SECTORS[w] / 3 for w in sectors]
    settings, banks, residual = [], [], 0.0
    for a, b, labels, _ in tape:
        left, right = stocks[a], stocks[b]
        counts = [
            reader.yes((1 + np.trace(u @ v).real) / 2, BOOK)
            for u, v in ((left, left), (right, right), (left, right))
        ]
        phi = float(np.clip(2 * (counts[0] + counts[1] - 2 * counts[2]) / BOOK, 0, 2))
        for addr in (a, b):
            unit = rest.turn(tuple(labels), np.sqrt(phi), sectors[addr])
            sl = slice(3 * sectors[addr], 3 * (1 + sectors[addr]))
            updated = stocks[addr].copy()
            updated[sl, sl] = (unit @ stocks[addr][sl, sl] @ unit.conj().T).real
            stocks[addr] = updated
            residual = max(
                residual, np.max(abs(updated - mv.SECTORS[sectors[addr]] / 3))
            )
        settings.append(phi)
        banks.append(counts)
    ops, effort, active = turns(tape, settings, sectors)
    a, b = [ops[p] for p in PORTS]
    aa, ma = read_rotation(reader, a)
    bb, mb = read_rotation(reader, b)
    pair = np.kron(a, b)
    return {
        "plus_AA_BB_AB": banks,
        "settings": settings,
        "effort": effort,
        "positive_bookings": active,
        "maximum_isotropic_marginal_drift": residual,
        "one_port_counts": {"4": ma, "10": mb},
        "trace": compare_return(reader, pair, aa, bb, 2),
        "dephased_trace": compare_return(reader, pair, aa, bb, 2, True),
    }


def run():
    excerpt = json.loads(sphere.EXCERPT.read_bytes())
    tape = sphere.steps(excerpt)
    sectors = sphere.first_word(excerpt) + [p["peer_sector"] for p in excerpt["peers"]]
    settings = [2.0 if sign < 0 else 0.0 for _, _, _, sign in tape]
    ops, effort, active = turns(tape, settings, sectors)
    if active != {4: 2, 10: 2} or effort != {4: 4.0, 10: 4.0}:
        raise ArithmeticError("The chosen archived word lost matched effort")
    clocks = json.loads((rest.HERE / "results.json").read_bytes())["clock_bits"]
    labs, total = [], 0
    for seed, bits in zip(SEEDS, clocks, strict=True):
        bank = Station(seed)
        stops = np.flatnonzero(bits)
        appointments = sorted(set((*TRAIN, *HOLD, *NWORDS, *[2 * t for t in NWORDS])))
        echo = crossed_words(bank, ops)
        extra = {str(p): extra_phase(bank, ops[p]) for p in PORTS}
        live = live_word(bank, tape, sectors)
        labs.append(
            {
                "seed": seed,
                "full_clock_bits": bits,
                "opportunities": {str(n): int(stops[n - 1]) + 1 for n in appointments},
                "scalar_echo": echo,
                "relative_singlet_phase": extra,
                "live_word": live,
            }
        )
        total += bank.banks
    if total > LIMIT:
        raise ArithmeticError("Insufficient simultaneous budget")
    return {
        "schema": "oph.mv.scalar_collective_hypotheses.v1",
        "source_sha256": hashlib.sha256(sphere.EXCERPT.read_bytes()).hexdigest(),
        "protocol_sha256": hashlib.sha256((HERE / "PROTOCOL.md").read_bytes()).hexdigest(),
        "level": excerpt["level"],
        "cell": excerpt["cell"],
        "addresses": PORTS,
        "sectors": sectors,
        "visits_per_word": len(tape),
        "word_budget_per_port": effort,
        "positive_services_per_port": active,
        "shots": N,
        "live_booking_shots": BOOK,
        "failure_budget": ALPHA,
        "elementary_limit": LIMIT,
        "counted_banks": total,
        "one_component_radius": 2 * EPS,
        "one_matrix_error_bound": ROT_ERR,
        "positive_singlet_phase_radians_per_word": DELTA,
        "labs": labs,
    }


def atlas(d):
    nulls = [
        lab["relative_singlet_phase"][str(p)]["native"]["interval"]
        for lab in d["labs"]
        for p in PORTS
    ]
    pooled = [
        np.floor(1e6 * max(i[0] for i in nulls)) / 1e6,
        np.ceil(1e6 * min(i[1] for i in nulls)) / 1e6,
    ]
    values = [
        lab["scalar_echo"]["7"]["held"]["crossed_two_blocks"]["scalar"]["fraction"]
        for lab in d["labs"]
    ]
    live = [lab["live_word"]["trace"]["scalar"]["fraction"] for lab in d["labs"]]
    return {
        "family": "Scalar and Higgs candidate",
        "targets": ["H"],
        "question": "Does the native trace-scalar receiver see an independent coherent phase, or can measured rotations of two constituent triplets predict its return?",
        "alternatives": [
            "A drive-independent singlet phase relative to fixed traceless material",
            "A relative rotation of two constituents retaining the full ordered products",
            "A commuting phase difference that refocuses after exchanging the two drives",
        ],
        "readout": "Observers measure each constituent's signed rotation, the two-triplet trace return and an internal singlet–traceless phase comparison at the same accepted stops.",
        "result": f"The constituent forecasts agree with every held archived trace return. A crossed seven-word drive returned {values[0]:.4f}/{values[1]:.4f} in place of perfect commuting refocusing. A common excess phase lies in [{pooled[0]:.6f}, {pooled[1]:.6f}] rad/word. Both readers resolve the added 0.17-rad phase.",
        "implication": f"At the two marked ports the finite product law accounts for the ordered scalar records, including live-booked trace fractions {live[0]:.4f}/{live[1]:.4f}.",
        "scope": "Level-13 cell 0, two explicitly prepared sharp-sector triplets, two material clocks, a joint analyzer and controlled word replays. The common phase bound refers to this coherent scalar and its material reference.",
        "remaining": "Detect a separated scalar response or pole that outlives the measured constituent rotations, then measure its coupling to charged and neutral modes on that same source.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    g = parser.add_mutually_exclusive_group(required=True)
    g.add_argument("--write", action="store_true")
    g.add_argument("--check", action="store_true")
    args = parser.parse_args()
    d = run()
    for name, item in (("results", d), ("atlas", atlas(d))):
        f = HERE / (name + ".json")
        data = json.dumps(item, allow_nan=False, indent=2) + "\n"
        if args.write:
            f.write_text(data)
        elif f.read_text() != data:
            raise SystemExit(f"{name} replay differs")
    if args.check:
        print("Scalar native histories and catalogue reproduced.")


if __name__ == "__main__":
    main()
