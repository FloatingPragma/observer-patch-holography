"""Read a neutral qutrit's native recurrence at its source and search for it three seams away."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_family_measurements.assignments.leptons.__main__ import (
    current_pointer,
)
from model.experiments.mamenas_visser_family_measurements.neutrinos.__main__ import (
    tag_basis,
)
from model.experiments.mamenas_visser_family_measurements.nucleons import (
    measure,
    sphere,
)

HERE = Path(__file__).parent
N = 2**20
SEEDS = (266101, 266113)
CAP = 65536
R = np.sqrt(np.log(2 * CAP / 0.01) / (2 * N))
PATH = (3, 8, 1, 0)
FOURIER = np.exp(2j * np.pi * np.outer(np.arange(3), np.arange(3)) / 3) / np.sqrt(3)
HELD = {"FFF": "FFF", "FB": "FB", "BF": "BF", "F12": "F" * 12}
ARMS = (
    "native_opposite",
    "native_uniform",
    "blank",
    "exchange",
    "exchange_dephase",
    "exchange_cycle",
)
LOCAL = ("native", "word_dephase", "classical_cycle")


def projector(v):
    return np.outer(v, v.conj())


def spin_axes(axis):
    values, basis = np.linalg.eigh(1j * law.hat(axis))
    if not np.allclose(values, [-1, 0, 1]):
        raise ValueError("Bad spin analyzer")
    return basis[:, ::-1]


def ordered(gates):
    out = np.eye(3, dtype=complex)
    for u in gates:
        out = u @ out
    return out


def apparatus():
    raw = sphere.EXCERPT.read_bytes()
    archive = json.loads(raw)
    sector = sphere.first_word(archive)[PATH[0]]
    if sector != 0:
        raise ArithmeticError("Different source sector")
    tape = sphere.steps(archive)
    incident = [
        (j, edge, sign)
        for j, (a, b, edge, sign) in enumerate(tape)
        if PATH[0] in (a, b)
    ]
    mats = [measure.turns(edge, sign < 0)[sector] for _, edge, sign in incident]
    routes = []
    for a, b in zip(PATH, PATH[1:]):
        i, j, edge, sign = next(row for row in tape[:30] if set(row[:2]) == {a, b})
        routes.append((edge, sign, law.seam_kraus(edge, np.sqrt(2) if sign < 0 else 0)))
    gates = {
        "F": ordered(mats),
        "B": ordered(reversed(mats)),
        **{str(j): ops[0][:3, :3] for j, (_, _, ops) in enumerate(routes, 1)},
    }
    return hashlib.sha256(raw).hexdigest(), incident, routes, gates


def counts(prob, rng):
    p = np.asarray(prob, dtype=float)
    if p.min() < -2e-11 or abs(p.sum() - 1) > 2e-11:
        raise ArithmeticError("Incomplete detector")
    p = np.maximum(p, 0)
    return rng.multinomial(N, p / p.sum()).tolist()


def rho_read(rho, frame):
    return np.diag(frame.conj().T @ rho @ frame).real


def tomography(g, rng):
    triads = [spin_axes(e) for e in np.eye(3)]
    raw = [
        [counts(abs(frame.conj().T @ g @ launch[:, 0]) ** 2, rng) for launch in triads]
        for frame in triads
    ]
    h = np.array(raw)
    means = (h[:, :, 0] - h[:, :, 2]) / N
    u, _, vt = np.linalg.svd(means)
    d = np.linalg.det(u @ vt)
    rot = u @ np.diag([1, 1, d]) @ vt
    ghat = np.arccos(np.clip((np.trace(rot) - 1) / 2, -1, 1))
    trerr = np.sqrt(3) * 6 * (2 * R) / 2
    phase = [
        ghat,
        np.arccos(np.clip(np.cos(ghat) + trerr, -1, 1)),
        np.arccos(np.clip(np.cos(ghat) - trerr, -1, 1)),
    ]
    return rot, {
        "axis_by_preparation_spin_plus_zero_minus": raw,
        "rotation": rot.tolist(),
        "angle_point_lo_hi": phase,
    }


def true_table(g, z):
    return abs(z.conj().T @ g @ z) ** 2


def sample_table(t, rng):
    h = np.array([counts(col, rng) for col in t.T]).T
    return h.tolist(), h / N


def population_read(z, gates, fit, rng):
    single = {}
    transitions = {}
    for k in ("F", "B"):
        single[k], transitions[k] = sample_table(true_table(gates[k], z), rng)
    reports = {}
    for name, word in HELD.items():
        h, obs = sample_table(true_table(ordered(gates[k] for k in word), z), rng)
        coherent = true_table(ordered(fit[k] for k in word), z)
        classical = ordered(transitions[k] for k in word).real
        residual = abs(obs - classical)
        reports[name] = {
            "counts": h,
            "coherent_prediction": coherent.tolist(),
            "stochastic_prediction": classical.tolist(),
            "coherent_max_error": float(abs(obs - coherent).max()),
            "markov_max_error": float(residual.max()),
            "markov_discrepancy_lower": float(
                max(0, residual.max() - (3 * len(word) + 1) * R)
            ),
            "coherent_conservative_error_bound": min(1.0, (24 * len(word) + 1) * R),
            "mean_correct": float(np.trace(obs) / 3),
        }
    order_gap = (
        np.abs(np.array(reports["FB"]["counts"]) - reports["BF"]["counts"]).max() / N
    )
    return {
        "single_word_training_counts": single,
        "held": reports,
        "FB_BF_max_difference": order_gap,
        "FB_BF_difference_lower": max(0, order_gap - 2 * R),
    }


def dephase(rho, z):
    return (z * rho_read(rho, z)) @ z.conj().T


def local_cut(v, z, F, arm):
    rho = projector(v)
    cycled = z @ np.roll(np.eye(3), 1, axis=0) @ z.conj().T
    if arm == "classical_cycle":
        rho = dephase(rho, z)
    for _ in range(12):
        u = cycled if arm == "classical_cycle" else F
        rho = u @ rho @ u.conj().T
        if arm == "word_dephase":
            rho = dephase(rho, z)
    return rho


def tag_prob(rho, frame):
    p = rho_read(rho, frame)
    return np.r_[p, 1 - p.sum()]


def scores(tables):
    # Rows are three equally weighted input labels; columns 0..2 are matching
    # analyzer outcomes and column 3 is an explicit refusal.
    returns = [np.trace(np.array(tables[k])[:, :3]) / (3 * N) for k in ("Z", "X")]
    value = sum(returns)
    return {
        "F_Z": returns[0],
        "F_X": returns[1],
        "sum_point_lo_hi": [value, max(0, value - 2 * R), min(2, value + 2 * R)],
        "entangled_fraction_lower": max(0, value - 2 * R - 1),
    }


def local_test(z, F, rng, conjugate):
    out = {}
    for arm in LOCAL:
        cs = {
            k: [counts(tag_prob(local_cut(v, z, F, arm), frame), rng) for v in frame.T]
            for k, frame in (
                ("Z", z),
                ("X", z @ (FOURIER.conj() if conjugate else FOURIER)),
            )
        }
        out[arm] = {"counts": cs, "scores": scores(cs)}
    return out


def marked(rho):
    p = np.zeros((6, 6), complex)
    p[:3, :3] = rho
    return p


def flight(v, z, F, routes, arm):
    host = law.SECTORS[0 if arm == "native_uniform" else 1] / 3
    sites = {p: host.copy() for p in PATH}
    rho = projector(F @ v)
    if arm in ("exchange_dephase", "exchange_cycle"):
        rho = dephase(rho, F @ z)
    sites[PATH[0]] = marked(rho) if arm != "blank" else host.copy()
    frame = F @ z
    cuts = []
    for (a, b), (_, _, ops) in zip(zip(PATH, PATH[1:]), routes, strict=True):
        for p in (a, b):
            sites[p] = law.channel(ops, sites[p])
        if arm.startswith("exchange"):
            sites[a], sites[b] = sites[b], sites[a]
        frame = ops[0][:3, :3] @ frame
        if arm == "exchange_cycle":
            shift = frame @ np.roll(np.eye(3), 1, axis=0) @ frame.conj().T
            part = sites[b][:3, :3]
            sites[b] = marked(shift @ part @ shift.conj().T)
        cuts.append(sites[b][:3, :3].copy())
    return cuts


def daughter(rho, z, conjugate, enabled, rng):
    q = 1 if conjugate else 0
    coin = np.eye(3, dtype=complex)
    if enabled:
        coin[:2, :2] = np.array([[1, -1j], [-1j, 1]]) / np.sqrt(2)
    # The calibrated pointer in the weak-dictionary comparison has five cyclic
    # positions, initially zero; incoming neutral upper slot is first.
    u = current_pointer(coin, q)
    final = abs(u[:, 0].reshape(3, 5)) ** 2
    good = 1 if not conjugate else 4
    wrong = 4 if not conjugate else 1
    tags = rho_read(rho, z)
    p = np.r_[
        final[1, good] * tags,
        final[1, wrong] * tags,
        final[0].sum() * tags.sum(),
        1 - tags.sum(),
    ]
    return counts(p, rng)


def flight_test(z, conjugate, F, routes, fit, rng):
    frames = []
    rot = fit["F"]
    for j in range(1, 4):
        rot = fit[str(j)] @ rot
        frames.append(rot)
    all_data = {}
    for arm in ARMS:
        cuts = [{"Z": [], "X": []} for _ in frames]
        fixed = [[] for _ in frames]
        daughters = {"pulse": [], "uncoupled": []}
        for k, base in (
            ("Z", z),
            ("X", z @ (FOURIER.conj() if conjugate else FOURIER)),
        ):
            for v in base.T:
                path = flight(v, z, F, routes, arm)
                for j, (rho, rot) in enumerate(zip(path, frames, strict=True)):
                    cuts[j][k].append(counts(tag_prob(rho, rot @ base), rng))
                    if k == "Z":
                        fixed[j].append(counts(tag_prob(rho, z), rng))
                if k == "Z":
                    for name in daughters:
                        daughters[name].append(
                            daughter(path[-1], z, conjugate, name == "pulse", rng)
                        )
        daughter_fractions = np.asarray(daughters["pulse"], dtype=float) / N
        spread = np.ptp(daughter_fractions[:, :3], axis=0).max()
        all_data[arm] = {
            "cuts": [
                {"counts": t, "scores": scores(t), "fixed_tag_counts": fx}
                for t, fx in zip(cuts, fixed, strict=True)
            ],
            "fixed_frame_far_daughters": daughters,
            "far_charged_per_start": daughter_fractions[:, :3].sum(axis=1).tolist(),
            "far_signed_daughter_source_spread": [
                spread,
                max(0.0, spread - 2 * R),
                min(1.0, spread + 2 * R),
            ],
        }
    return all_data


def run():
    digest, tape, routes, gates = apparatus()
    labs = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        fits = {}
        meters = {}
        for k, g in gates.items():
            fits[k], meters[k] = tomography(g, rng)
        banks = {}
        for conjugate in (False, True):
            z = tag_basis().conj() if conjugate else tag_basis()
            banks["conjugate" if conjugate else "ordinary"] = {
                "held_population": population_read(z, gates, fits, rng),
                "source_12_word_return": local_test(z, gates["F"], rng, conjugate),
                "flight": flight_test(z, conjugate, gates["F"], routes, fits, rng),
            }
        labs.append(
            {"seed": seed, "single_rotation_calibration": meters, "banks": banks}
        )
    return {
        "schema": "oph.mv.neutral_coherence_revival.v1",
        "seeded_shots_per_setting": N,
        "archive_sha256": digest,
        "level": 13,
        "cell": 0,
        "port": PATH[0],
        "incident_tape": tape,
        "route": PATH,
        "route_archive_signs": [[e, s] for e, s, _ in routes],
        "per_probability_radius": R,
        "max_scalar_bounds": CAP,
        # Five 3-by-3 rotation meters, plus both conjugate settings per lab:
        # six three-tag transition matrices, three local two-basis returns,
        # six flight arms with three stations (two frames and the fixed tag),
        # and the two eight-outcome daughter readouts at the final station.
        "scalar_bounds_count": 2
        * (5 * 9 + 2 * (6 * 9 + 3 * 2 * 3 * 4 + 6 * 3 * 3 * 3 * 4 + 6 * 2 * 3 * 8)),
        "simultaneous_confidence": 0.99,
        "eb_sum_ceiling": 4 / 3,
        "fixed_frame_daughter_alphabet": [
            "correct sign x three tags",
            "wrong sign x three tags",
            "unconverted",
            "refused",
        ],
        "labs": labs,
    }


def compact(x):
    if isinstance(x, (float, np.floating)):
        return round(float(x), 12)
    if isinstance(x, dict):
        return {k: compact(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [compact(v) for v in x]
    return x


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--write", action="store_true")
    g.add_argument("--check", action="store_true")
    args = ap.parse_args()
    f = HERE / "results.json"
    wire = json.dumps(compact(run()), indent=1, allow_nan=False) + "\n"
    if args.write:
        f.write_text(wire)
    elif wire != f.read_text():
        raise SystemExit("Neutral coherence records differ")
    else:
        print("Neutral coherence records reproduced.")


if __name__ == "__main__":
    main()
