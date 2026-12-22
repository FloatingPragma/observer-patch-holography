"""Two-station dark-shell acquisition from the registered Mamenas–Visser charged tag."""

import argparse
import gzip
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_06.coherent_ring.measure import (
    align_source,
)
from model.candidate_laws.mamenas_visser.openwave.row_06.exterior_absorption.instrument import (
    geometry,
)
from model.candidate_laws.mamenas_visser.openwave.row_07.whole_exchange.exchange import (
    reference_rotation,
)

HERE = Path(__file__).resolve().parent
SEEDS, STARTS = (651521, 651533), 2**24
N = 12
IDENTITY = np.eye(3)
PAIR = np.eye(9)
SWAP = PAIR.reshape(3, 3, 9).transpose(1, 0, 2).reshape(9, 9)
PROJECT = [(PAIR + h * SWAP) / 2 for h in (1, -1)]


def norm2(x):
    return np.vdot(x, x).real


def spin(axis):
    return 1j * law.hat(axis)


def frames(radial):
    z = radial[0]
    local = []
    for r in radial:
        tangent = z - np.dot(z, r) * r
        if np.linalg.norm(tangent) < 1e-10:
            basis = IDENTITY[np.argmin(np.abs(r))]
            tangent = basis - (basis @ r) * r
        tangent /= np.linalg.norm(tangent)
        local.append([r, tangent, np.cross(r, tangent)])
    return local


def reduction(edges, core, z):
    vector = np.kron(core, z)
    diff = np.kron(z, core)
    exposed = {}
    for a, b in edges:
        for edge in ((a, b), (b, a)):
            rotations = {}
            for contrast in (0.0, math.sqrt(2)):
                operators = law.seam_kraus(edge, contrast)
                u = operators[0][:3, :3]
                rot = reference_rotation(edge, 0, contrast)
                np.testing.assert_allclose(operators[1][:, :3], 0, atol=1e-13)
                np.testing.assert_allclose(rot, u, atol=2e-13)
                np.testing.assert_allclose(
                    np.kron(u, u) @ SWAP, SWAP @ np.kron(u, u), atol=1e-13
                )
                rotations[contrast > 0] = (u, rot)
            idle = rotations[False][0]
            np.testing.assert_allclose(idle, IDENTITY, atol=1e-13)
            for h, pi in zip((1, -1), PROJECT, strict=True):
                np.testing.assert_allclose(
                    pi @ vector, (vector + h * diff) / 2, atol=1e-13
                )
            exposed[edge] = rotations
    return exposed


def overlaps(edges, n_sweeps):
    amp = [Fraction(int(k == 0)) for k in range(N)]
    weight = Fraction(1)
    losses, checkpoint = [], []
    pos = 0
    for sweep in range(n_sweeps):
        forward = sweep < 12 or sweep % 2 == 1
        word = edges if forward else list(reversed([(b, a) for a, b in edges]))
        for a, b in word:
            before_a, before_b = amp[a] ** 2 / weight, amp[b] ** 2 / weight
            self_flags = [float(1 - p * (1 - p)) for p in (before_a, before_b)]
            miss = (amp[a] - amp[b]) ** 2 / 2
            losses.append((float(miss), self_flags))
            amp[a] = amp[b] = (amp[a] + amp[b]) / 2
            weight -= miss
            pos += 1
        if sweep in (0, 1, 3, 7, 11, 12, 23):
            checkpoint.append(
                {
                    "visits": pos,
                    "amplitudes": [str(x) for x in amp],
                    "herald": str(weight),
                    "ever_negative_after_release_bound": str(
                        1 - Fraction(1, N) / weight
                    ),
                }
            )
    assert sum(amp) == 1 and sum(x * x for x in amp) == weight
    return checkpoint, losses


def angular(deposits, rotor, phase, dephase=False, half_reference=False):
    h = np.array(deposits, float)
    h /= np.linalg.norm(h)
    values = []
    moved = h.copy()
    perm = np.eye(N)[rotor].T
    shift = np.eye(N)
    for k in range(10):
        overlap = np.dot(h * h, np.diag(shift)) if dephase else np.dot(h, moved)
        step = phase * (np.exp(-1j * np.pi / 5) if half_reference else 1)
        values.append(overlap * step**k)
        moved = perm @ moved
        shift = perm @ shift
    probs = np.array(
        [
            sum(values[k] * np.exp(2j * np.pi * j * k / 10) for k in range(10)).real
            / 10
            for j in range(10)
        ]
    )
    wrong = np.arange(10) % 2 != int(half_reference)
    np.testing.assert_allclose(probs[wrong], 0, atol=2e-12)
    probs[wrong] = 0
    return probs


def repeated_angular(amplitude, permutation, phase, edges, dephased):
    rotor = np.eye(N)[permutation].T * phase
    projectors = [
        sum(
            np.exp(2j * np.pi * m * k / 5) * np.linalg.matrix_power(rotor, k)
            for k in range(5)
        )
        / 5
        for m in range(5)
    ]
    source = np.diag(amplitude) if dephased else np.array(amplitude)[:, None]
    source /= np.linalg.norm(source)
    bins = []
    joint = np.zeros((5, 5))
    for m, first in enumerate(projectors):
        stock = first @ source
        for a, b in edges:
            mass = norm2(stock)
            local = [norm2(stock[i]) / mass if mass > 1e-24 else 0.0 for i in (a, b)]
            mismatch = norm2(stock[a] - stock[b]) / 2
            for aa in (1, -1):
                for bb in (1, -1):
                    weight = 1.0
                    for sign, p in zip((aa, bb), local, strict=True):
                        q = p * (1 - p)
                        weight *= 1 - q if sign == 1 else q
                    bins.append(weight * mismatch)
            stock[a] = stock[b] = (stock[a] + stock[b]) / 2
        for j, last in enumerate(projectors):
            joint[m, j] = norm2(last @ stock)
        bins.extend(joint[m])
    return bins, joint


def casimir():
    # Monomials in unnormalized creation operators. Raising then lowering is integral.
    basis = [(k + 1, 11 - 2 * k, k) for k in range(6)]
    js = list(range(2, 13, 2))
    C = [[0] * 6 for _ in basis]
    for col, v in enumerate(basis):
        C[col][col] = 2
        for i, j in ((1, 0), (2, 1)):
            w = list(v)
            if not w[i]:
                continue
            w[i] -= 1
            w[j] += 1
            for k, destination in ((0, 1), (1, 2)):
                if not w[k]:
                    continue
                t = w.copy()
                t[k] -= 1
                t[destination] += 1
                C[basis.index(tuple(t))][col] += 2 * v[i] * w[k]
    weights = {}
    for J in js:
        v = [Fraction(int(k == 0)) for k in range(6)]
        for j in js:
            if j == J:
                continue
            d = j * (j + 1)
            v = [
                (sum(row[k] * v[k] for k in range(6)) - d * v[i]) / (J * (J + 1) - d)
                for i, row in enumerate(C)
            ]
        weights[str(J)] = v[0]
    assert (
        sum(weights.values()) == 1
        and sum(v * int(j) * (int(j) + 1) for j, v in weights.items()) == 46
    )
    return {k: str(v) for k, v in weights.items()}


def survey_stock(arm, hand, site, p, core, z, r):
    if hand == -1:
        core = core.conj()
    circ = np.outer(core, core.conj())
    axial = np.outer(z, z)
    if arm == "blank":
        return axial
    if arm == "initial":
        return circ if site == 0 else axial
    if arm == "dipole":
        v = hand * (3 * np.dot(r, z) * r - z) / (2 * N)
        return (1 - 1 / N) * axial + circ.real / N + spin(v) / 2
    return (1 - p) * axial + p * circ


def dial(rho, axis):
    h = spin(axis)
    return np.array(
        [
            np.trace(rho @ e).real
            for e in ((h @ h + h) / 2, IDENTITY - h @ h, (h @ h - h) / 2)
        ]
    )


def receiver(rho, axis, turns):
    initial = np.kron(rho, IDENTITY / 3)
    aa = (1 + norm2(rho)) / 2
    out = []
    for a, wa in ((1, aa), (-1, 1 - aa)):
        for b, wb in ((1, 2 / 3), (-1, 1 / 3)):
            for h, pi in zip((1, -1), PROJECT, strict=True):
                active = h == -1 and (a == 1 or b == 1)
                u, chart = turns[active]
                material = np.kron(u, u) @ pi
                pair = material @ initial @ material.conj().T
                external = np.trace(pair.reshape(3, 3, 3, 3), axis1=0, axis2=2)
                out.extend(wa * wb * dial(external, chart @ axis))
    return np.array(out)


def normalized(weights):
    a = np.asarray(weights, float)
    if np.min(a) < -2e-11 or abs(a.sum() - 1) > 2e-10:
        raise ValueError((a.min(), a.sum()))
    a = np.maximum(a, 0)
    return a / a.sum()


def run():
    tag, survival, clocks, _, core, z, _, _, _ = align_source()
    xyz, turn, perm, _ = geometry()
    edges = list(sorted(law.LABELLING))
    ex = reduction(edges, core, z)
    first_neighbour = [
        min(b if a == p else a for a, b in edges if p in (a, b)) for p in range(N)
    ]
    checkpoint, losses = overlaps(edges, 24)
    checkpoints = {d["visits"]: d for d in checkpoint}
    census = {"tag refusal": 1 - survival}
    for k, (loss, (pa, pb)) in enumerate(losses, start=1):
        for aa, wa in ((1, pa), (-1, 1 - pa)):
            for bb, wb in ((1, pb), (-1, 1 - pb)):
                census[f"{k}/{aa},{bb}"] = survival * loss * wa * wb
    census["completed"] = survival * float(Fraction(checkpoints[720]["herald"]))
    axes = frames(xyz)
    banks = {}
    for arm in ("release", "free", "initial", "dipole", "blank"):
        visits = 720 if arm in ("free", "dipole") else 360
        amp = [Fraction(n) for n in checkpoints[visits]["amplitudes"]]
        herald = Fraction(checkpoints[visits]["herald"])
        formed = float(Fraction(checkpoints[360]["herald"]))
        groups = [
            1 - survival,
            survival * (1 - formed),
            survival * (formed - float(herald)),
            survival * float(herald),
        ]
        if arm in ("initial", "blank"):
            groups = [1 - survival, 0, 0, survival]
        for hand in (1, -1):
            for site, (r, local) in enumerate(zip(xyz, axes, strict=True)):
                rho = survey_stock(
                    arm, hand, site, float(amp[site] ** 2 / herald), core, z, r
                )
                assert np.linalg.eigvalsh(rho)[0] > -2e-13
                for slot, axis in enumerate(local):
                    banks[f"{arm}/{hand}/{site}/{slot}/local"] = (
                        groups,
                        dial(rho, axis),
                    )
                    banks[f"{arm}/{hand}/{site}/{slot}/receiver"] = (
                        groups,
                        receiver(rho, axis, ex[site, first_neighbour[site]]),
                    )
    v = [float(Fraction(k)) for k in checkpoints[720]["amplitudes"]]
    formed = float(Fraction(checkpoints[360]["herald"]))
    free = float(Fraction(checkpoints[720]["herald"]))
    stages = [
        1 - survival,
        survival * (1 - formed),
        survival * (formed - free),
        survival * free,
    ]
    angles = {}
    for hand, c in ((1, core), (-1, core.conj())):
        phase = np.vdot(c, turn @ c)
        for operation in ("material", "which_site", "half_reference"):
            law_bins = angular(
                v, perm, phase, operation == "which_site", operation == "half_reference"
            )
            banks[f"angle/{hand}/{operation}"] = (stages, law_bins)
            angles[f"{hand}/{operation}"] = np.round(normalized(law_bins), 12).tolist()
    # A position write preserves all local stocks and offers a positive signal on the same free seam.
    a, b = edges[0]
    total = sum(m * m for m in v)
    for name, p in (
        ("material", (v[a] - v[b]) ** 2 / (2 * total)),
        ("which_site", (v[a] ** 2 + v[b] ** 2) / (2 * total)),
    ):
        banks["challenge/" + name] = (stages, [1 - p, p])
    face_list = []
    for a in range(N):
        for b in range(a + 1, N):
            for c in range(b + 1, N):
                if not {(a, b), (b, c), (a, c)}.issubset(edges):
                    continue
                face = [a, b, c]
                if np.dot(np.cross(xyz[b] - xyz[a], xyz[c] - xyz[a]), xyz[a]) < 0:
                    face = [a, c, b]
                face_list.append(face)
    assert len(face_list) == 20
    for index, face in enumerate(face_list):
        cycle = np.arange(N)
        cycle[face] = np.roll(face, -1)
        for name, labels in (("material", v), ("clockwise", 1), ("reverse", -1)):
            if name == "material":
                source = np.array(labels)
            else:
                source = np.zeros(N, complex)
                source[face] = np.exp(2j * np.pi * labels * np.arange(3) / 3)
            overlap = np.vdot(source[cycle], source) / norm2(source)
            for component, moment in (("X", overlap.real), ("Y", overlap.imag)):
                banks[f"face/{index}/{name}/{component}"] = (
                    stages,
                    [(1 + moment) / 2, (1 - moment) / 2],
                )
    repeats = {}
    pre = [float(Fraction(x)) for x in checkpoints[360]["amplitudes"]]
    groups = [1 - survival, survival * (1 - formed), 0.0, survival * formed]
    release_word = [(b, a) for a, b in edges[::-1]]
    for hand, c in ((1, core), (-1, core.conj())):
        for name in ("material", "which_site"):
            bins, joint = repeated_angular(
                pre, perm, np.vdot(c, turn @ c), release_word, name == "which_site"
            )
            banks[f"sequential/{hand}/{name}"] = (groups, bins)
            repeats[f"{hand}/{name}"] = {
                "any_negative": float(1 - joint.sum()),
                "both_expected": float(joint[hand % 5, hand % 5]),
                "readers_equal_and_no_negative": float(np.trace(joint)),
            }
    counts = {}
    for seed, face_seed, repeat_seed in zip(
        SEEDS, (651551, 651553), (651571, 651577), strict=True
    ):
        rng = np.random.default_rng(seed)
        face_rng = np.random.default_rng(face_seed)
        repeat_rng = np.random.default_rng(repeat_seed)
        counts[f"{seed}/first_negatives"] = dict(
            zip(
                census,
                rng.multinomial(STARTS, normalized(list(census.values()))).tolist(),
                strict=True,
            )
        )
        for name, (g, probs) in banks.items():
            draws = {"face": face_rng, "sequential": repeat_rng}.get(
                name.split("/")[0], rng
            )
            starts = draws.multinomial(STARTS, normalized(g))
            returned = draws.multinomial(starts[-1], normalized(probs))
            counts[f"{seed}/{name}"] = [starts.tolist(), returned.tolist()]
    encoded = (
        json.dumps(counts, separators=(",", ":"), sort_keys=True) + "\n"
    ).encode()
    result = {
        "schema": "mv.dark_shell.v1",
        "tag": tag,
        "prior_survival": survival,
        "opportunities": clocks,
        "starts": STARTS,
        "seeds": SEEDS,
        "face_seeds": [651551, 651553],
        "sequential_seeds": [651571, 651577],
        "same_shell_agreement": repeats,
        "outward_faces": face_list,
        "edges": [list(e) for e in edges],
        "axes": np.round(xyz, 14).tolist(),
        "fivefold_permutation": perm.tolist(),
        "probe_neighbours": first_neighbour,
        "checkpoint": checkpoint,
        "discrete_angular_laws": angles,
        "symmetric_casimir_weights": casimir(),
        "free_comparison_banks_per_station": len(banks) + 1,
        "raw_uncompressed_sha256": hashlib.sha256(encoded).hexdigest(),
    }
    return result, encoded


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result, encoded = run()
    data = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.write:
        (HERE / "results.json").write_text(data)
        (HERE / "counts.json.gz").write_bytes(gzip.compress(encoded, mtime=0))
    elif data != (HERE / "results.json").read_text() or encoded != gzip.decompress(
        (HERE / "counts.json.gz").read_bytes()
    ):
        raise SystemExit("Dark shell replay differs")
    print(
        "Reproduced the complete original-start, surface, receiver, fivefold and free-comparison banks."
    )
