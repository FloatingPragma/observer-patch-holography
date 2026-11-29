"""Measure gateway-singlet release, monitoring and connected compact-route phase."""

import argparse
import json
from functools import cache
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation
from scipy.special import betaincinv

from model.experiments.mamenas_visser_family_measurements.assignments.colour_matter import (
    __main__ as gateway,
)
from model.experiments.mamenas_visser_family_measurements.nucleons import (
    measure,
    sphere,
)
from model.experiments.mamenas_visser_formation import reader

HERE = Path(__file__).resolve().parent
N = 2**27
SEEDS = (294401, 294419)
ALPHA = 0.01 / 2048
D = measure.DET
P = np.outer(D, D.conj())
E = np.eye(3)
IDENTITY = np.eye(27)


def extract(folder):
    source = gateway.extract(folder)
    selected = sorted(
        {
            c
            for k, (_, sites, _, _) in gateway.paths(source).items()
            if k in (1, 2)
            for c, _ in sites
        }
    )
    rows = {
        str(c): {
            key: reader.row(folder, 13, c, key, size).hex()
            for key, size in sphere.FILES.items()
        }
        for c in selected
    }
    return {"level": 13, "gateway_preparation": source, "release_rows": rows}


def challenge(stock, sites, word):
    root, remote = sites[0][0], sites[2][0]
    rows = stock["release_rows"]
    original = stock["gateway_preparation"]
    slot = next(k for k, pair in enumerate(original["peers"]) if pair[0] == remote)
    back = original["peers"][slot][1]
    root_port, remote_port = sites[1][1], sites[2][1]
    if bytes.fromhex(rows[str(root)]["gates"])[slot] != root_port + 16 * remote_port:
        raise ValueError("Wrong gateway orientation")
    if bytes.fromhex(rows[str(remote)]["gates"])[back] != remote_port + 16 * root_port:
        raise ValueError("Mismatched reciprocal port")
    gate_signs = bytes.fromhex(rows[str(root)]["external2"])[slot] & 15
    if bytes.fromhex(rows[str(remote)]["external2"])[back] & 15 != gate_signs:
        raise ValueError("The two archives disagree on gateway bookings")
    result = []
    for i in reversed(range(30)):
        edge = gateway.law.LABELLING[i]
        turns = []
        for (c, p), sector in zip(sites, word, strict=True):
            mask = int.from_bytes(
                bytes.fromhex(rows[str(c)]["internal2"])[:4], "little"
            )
            turns.append(
                measure.turns(edge, True)[sector].real
                if p in edge and mask >> i & 1
                else E
            )
        result.append(tuple(turns))
    for j in range(4):
        turn = measure.turns((root_port, remote_port), bool(gate_signs >> j & 1))
        result.append((E, turn[word[1]].real, turn[word[2]].real))
    return result


def sequence(steps):
    joined = IDENTITY.copy()
    fragment = []
    for local in steps:
        joined = measure.tensor(local) @ joined
    for solo in zip(*steps, strict=True):
        v = E.copy()
        for u in solo:
            v = u @ v
        fragment.append(v)
    return joined, measure.tensor(fragment)


def binomial(count, n):
    a = float(betaincinv(count, n - count + 1, ALPHA / 2)) if count else 0.0
    b = float(betaincinv(count + 1, n - count, 1 - ALPHA / 2)) if count < n else 1.0
    return [a, b]


def weights(p):
    p = np.maximum(np.round(np.asarray(p, dtype=float), 14), 0)
    if abs(p.sum() - 1) > 1e-9:
        raise ValueError(f"Missing probability {p.sum()}")
    return p / p.sum()


def draw(p, n, rng):
    return rng.multinomial(n, weights(p)).tolist()


def enter(survive, n, rng):
    return draw(np.r_[survive[:-1] - survive[1:], survive[-1]], n, rng)


def bit_prob(v):
    return np.clip(float(abs(np.vdot(D, v)) ** 2), 0, 1)


def detector(p, n, rng):
    hit, miss = draw([p, 1 - p], n, rng)
    return {"yes_no": [hit, miss], "fraction": hit / n, "interval": binomial(hit, n)}


def terminal(rng, survive, f):
    start = enter(survive, N, rng)
    n = start[-1]
    rec = detector(f, n, rng)
    return {
        "source_first_refusals_then_accepted": start,
        "accepted_stock": rec,
        "yes_per_launch": rec["yes_no"][0] / N,
        "per_launch_interval": binomial(rec["yes_no"][0], N),
    }


def tomography(rng, lab, survive, v):
    h, refused = [], []
    for bases in gateway.effects(lab):
        entry = enter(survive, N // 64, rng)
        n = entry[-1]
        p = abs(bases.conj().T @ v) ** 2
        h.append(draw(p, n, rng))
        refused.append(entry[:-1])
    h = np.asarray(h)
    n = h.sum(axis=1)
    w = measure.tomography()
    f = float(np.sum(h * w / n[:, None]))
    bound = float(np.sqrt(np.log(2 / ALPHA) * np.sum(np.ptp(w, axis=1) ** 2 / n) / 2))
    return {
        "first_refusals_by_setting": refused,
        "joint_local_tags": h.tolist(),
        "estimate": f,
        "interval": [max(0.0, f - bound), min(1.0, f + bound)],
    }


@cache
def part(flat, k):
    a = np.array(flat).reshape(3, 3)
    return Rotation.from_rotvec(Rotation.from_matrix(a).as_rotvec() / k).as_matrix()


def monitors(steps, k, source):
    v = source.copy()
    rho = np.outer(v, v.conj())
    cumulative = [1.0]
    for local in steps:
        sub = measure.tensor([part(tuple(a.ravel()), k) for a in local])
        for _ in range(k):
            pre = sub @ v
            cumulative.append(cumulative[-1] * bit_prob(pre))
            v = D
            rho = sub @ rho @ sub.conj().T
            # An unread sharp determinant comparison has two Kraus branches.
            left = P @ rho
            right = rho @ P
            rho = rho - left - right + 2 * left @ P
    if abs(rho.trace() - 1) > 1e-10:
        raise ValueError("Unread monitor lost a branch")
    return np.array(cumulative), float(np.vdot(D, rho @ D).real)


def read_monitor(rng, formation, survival, unread, released):
    start = enter(formation, N, rng)
    events = enter(survival, start[-1], rng)
    clean = events[-1]
    joint = {
        "source_first_refusals_then_accepted": start,
        "first_failed_check_then_all_passed": events,
        "all_pass_given_formation": clean / start[-1],
        "all_pass_interval": binomial(clean, start[-1]),
        "all_pass_per_initial_launch": clean / N,
        "all_pass_per_launch_interval": binomial(clean, N),
    }
    joint["unmonitored_following_word_given_all_pass"] = detector(released, clean, rng)
    joint["unread_every_branch_then_terminal"] = terminal(rng, formation, unread)
    return joint


def complex_read(rng, formation, z):
    data = {
        key: terminal(rng, formation, float(np.clip((1 + v) / 2, 0, 1)))
        for key, v in (("X", z.real), ("Y", z.imag))
    }
    x, y = [2 * data[key]["accepted_stock"]["fraction"] - 1 for key in ("X", "Y")]
    return {**data, "phase": float(np.arctan2(y, x))}


def rate_bounds(readings, f_band):
    """Infer a compact determinant contact from Y=f sin(t chi) plus the cosine branch."""
    f = np.array(f_band)
    if f[0] <= 0:
        return None
    out = {}
    for t in (1, 2, 4):
        raw = readings[str(t)]
        ix = 2 * np.array(raw["X"]["accepted_stock"]["interval"]) - 1
        iy = 2 * np.array(raw["Y"]["accepted_stock"]["interval"]) - 1
        # X=1-f+f cos(t chi). The measured calibration fixes the principal
        # one-word branch. The 1-word interval excludes winding at later cuts.
        if 1 + (ix[0] - 1) / f[0] <= 0:
            return None
        if t > 1 and np.max(np.abs(out["1"])) * t >= np.pi / 2:
            return None
        signed = (iy[:, None] / f[None, :]).ravel()
        lo, hi = np.arcsin(np.clip([min(signed), max(signed)], -1, 1)) / t
        out[str(t)] = [float(lo), float(hi)]
    out["intersection"] = [
        max(v[0] for v in out.values()),
        min(v[1] for v in out.values()),
    ]
    return out


def source_runs(stock):
    results = {}
    banks = [np.random.default_rng(i) for i in SEEDS]
    for total, (_, sites, word, vectors) in sorted(
        gateway.paths(stock["gateway_preparation"]).items()
    ):
        if total not in (1, 2):
            continue
        prepared = measure.tensor(vectors).reshape((3,) * 3)
        marked, survive = gateway.alternating(prepared, 12)
        tagged = marked.ravel() / np.linalg.norm(marked)
        product = prepared.ravel()
        steps = challenge(stock, sites, word)
        joined, fragment = sequence(steps)
        mismatch = float(np.linalg.norm(joined - fragment))
        if mismatch > 1e-11:
            raise ArithmeticError("Compensated routes differ")
        monitored = {k: monitors(steps, k, tagged) for k in (1, 4, 16)}
        row = {
            "sites": sites,
            "sector_word": "".join(map(str, word)),
            "joined_fragment_operator_residual": mismatch,
            "nonidle_steps": sum(
                any(np.linalg.norm(a - E) > 1e-12 for a in step) for step in steps
            ),
            "labs": [],
        }
        for lab, rng in enumerate(banks):
            held = {}
            for t in (1, 2, 4, 8):
                u = np.linalg.matrix_power(joined, t)
                separately = np.linalg.matrix_power(fragment, t)
                held[str(t)] = {
                    "fixed": terminal(rng, survive, bit_prob(u @ tagged)),
                    "compensated": terminal(
                        rng, survive, bit_prob(separately.conj().T @ u @ tagged)
                    ),
                    "parked": terminal(rng, survive, bit_prob(tagged)),
                    "product_without_herald": terminal(
                        rng, np.ones(1), bit_prob(u @ product)
                    ),
                }
            tom = {
                k: tomography(rng, lab, survive, v)
                for k, v in (
                    ("source", tagged),
                    ("one_word", joined @ tagged),
                    ("compensated", fragment.conj().T @ joined @ tagged),
                )
            }
            watch = {
                str(k): read_monitor(rng, survive, s, unread, bit_prob(joined @ D))
                for k, (s, unread) in monitored.items()
            }
            phases = {}
            for sign, stock_type in (
                (0, "herald"),
                (1, "herald"),
                (-1, "herald"),
                (1, "product"),
            ):
                v = tagged if stock_type == "herald" else product
                formation = survive if stock_type == "herald" else np.ones(1)
                values = {}
                for t in (1, 2, 4):
                    phase = np.exp(1j * sign * 0.24 * t)
                    compact = np.linalg.matrix_power(joined, t) @ (
                        v + (phase - 1) * D * np.vdot(D, v)
                    )
                    separated = np.linalg.matrix_power(fragment, t) @ v
                    values[str(t)] = complex_read(
                        rng, formation, np.vdot(separated, compact)
                    )
                phase_band = (
                    rate_bounds(values, tom["source"]["interval"])
                    if stock_type == "herald"
                    else None
                )
                label = (
                    {0: "native", 1: "attraction", -1: "repulsion"}[sign]
                    + "_"
                    + stock_type
                )
                phases[label] = {"exposures": values, "phase_per_word": phase_band}
            row["labs"].append(
                {
                    "holds": held,
                    "polarimeters": tom,
                    "monitoring": watch,
                    "compact_fragment": phases,
                }
            )
        results[{1: "neutron", 2: "proton"}[total]] = row
    return {
        "schema": "oph.mv.nucleon-release.v1",
        "launches_per_bank": N,
        "seeds": list(SEEDS),
        "simultaneous_confidence": 0.99,
        "budget": 2048,
        "word_slots": 34,
        "targets": results,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true")
    ap.add_argument(
        "--archive",
        type=Path,
        help="also compare both gateway endpoints to the complete original sphere archive",
    )
    args = ap.parse_args()
    sp, rp = HERE / "bookings.json", HERE / "results.json"
    stock = extract(args.archive) if args.archive else json.loads(sp.read_bytes())
    results = source_runs(stock)
    if args.check:
        if stock != json.loads(sp.read_bytes()) or results != json.loads(
            rp.read_bytes()
        ):
            raise SystemExit("Nucleon detector banks or sphere bookings differ")
        print("All gateway preparation, release, monitor and phase records reproduce.")
    else:
        sp.write_text(json.dumps(stock, indent=2) + "\n")
        rp.write_text(json.dumps(results, separators=(",", ":")) + "\n")
        print(rp)


if __name__ == "__main__":
    main()
