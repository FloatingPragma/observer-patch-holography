"""Record the signs, local polarizations and face windings on retained comparison stocks."""
from collections import deque
from functools import cache
from hashlib import sha256
from itertools import combinations, product
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as mv
from model.executable_model import carrier
from ...clock_readout import run_cli
from ...row_02.acquisition import histogram as face_histogram
from ..__main__ import cell_geometry, spin_packet, stocks
from ..separated_caps.__main__ import physical_release


TAPE = Path(__file__).resolve().parents[1] / "results.json"
SEEDS = (620141, 620153)
SHOTS = 2**20
I6 = np.eye(6)
I36 = np.eye(36)
SWAP = I36.reshape(6, 6, 6, 6).swapaxes(0, 1).reshape(36, 36)
BOTH_FIRST = np.kron(mv.SECTORS[0], mv.SECTORS[0])
LABELS = tuple(product(range(2), repeat=3))  # cross sign (+, -), left sector, right sector
EDGE = next(edge for edge in mv.LABELLING if edge[0] == 0)


def rotation(edge, negative, arm):
    contrast = math.sqrt(2) if negative else 0.
    turn = sum(mv.seam_kraus(edge, contrast, commutator=arm != "no_commutator"))
    if arm == "hold_first_turn":
        turn[:3, :3] = np.eye(3)
    return turn


@cache
def instrument(edge, arm):
    # On the alternate service all non-00 inputs retain the full comparator.
    exchange = (SWAP @ (I36 - BOTH_FIRST) + BOTH_FIRST
                if arm == "first_pair_comparison_plus" else SWAP)
    branches = []
    for sign in range(2):
        probe = (I36 + (-1)**sign * exchange) / 2
        local = mv.kraus(rotation(edge, sign, arm))
        branches.extend(op @ probe for op in mv.pair_kraus(local))
    return np.array(branches)


def hermitian_basis():
    units = np.eye(36).reshape(6, 6, 6, 6)
    basis = [units[i, i] for i in range(6)]
    for i, j in combinations(range(6), 2):
        basis.extend(((units[i, j] + units[j, i])/math.sqrt(2),
                      1j*(units[i, j] - units[j, i])/math.sqrt(2)))
    return np.array(basis)


def additive_spectrum(arm):
    # The finite proof reduces the complete pair fixed-point equation to these
    # local commutators after exchange equates the traceless coefficients.
    basis = hermitian_basis()
    operations = [mv.SECTORS[0]] + [rotation(edge, True, arm) for edge in mv.LABELLING]
    columns = np.concatenate([(op@basis - basis@op).reshape(36, -1)
                              for op in operations], axis=1)
    real_columns = np.concatenate((columns.real, columns.imag), axis=1)
    values = np.linalg.svd(real_columns, compute_uv=False)
    changed = values[values > 1e-8]
    return {"dimension": 36-len(changed), "least_nonzero_singular_value": changed[-1],
            "singular_values": values.tolist()}


def embed(density):
    result = np.zeros((6, 6), complex)
    result[:3, :3] = density
    return result


def spin_detector(vector):
    spin = 1j * mv.hat(vector)
    return np.array([embed((spin@spin + spin)/2), embed(np.eye(3) - spin@spin),
                     embed((spin@spin - spin)/2), mv.SECTORS[1]])


def clean(probabilities):
    probabilities = np.asarray(probabilities, float)
    if probabilities.min() < -1e-13 or abs(probabilities.sum()-1) > 2e-13:
        raise ValueError("incomplete or negative probability")
    rounded = np.maximum(0., probabilities)
    return rounded / rounded.sum()


def histogram(rng, probabilities):
    probabilities = clean(probabilities)
    draws = rng.multinomial(SHOTS, probabilities.ravel()).reshape(probabilities.shape)
    tol = math.sqrt(2*math.log(2*1024/.01)/SHOTS)
    weights = np.array([1., 0., -1., 0.])
    mean = (probabilities @ weights).sum()
    observed = (draws @ weights).sum()/SHOTS
    return {"probabilities": probabilities.tolist(), "draws": draws.tolist(),
            "mean": mean, "sample_mean_99": [max(-1., observed-tol), min(1., observed+tol)]}


def polarize(rng, texture, direction):
    local = spin_detector(direction)
    first, second = [embed(texture[site]) for site in EDGE]
    pair = np.kron(first, second)
    read = np.array([np.kron(effect, I6) for effect in local])
    observations = {"before": histogram(rng, np.einsum("dij,ji->d", local, first).real)}
    for arm in ("registered", "first_pair_comparison_plus", "hold_first_turn"):
        operators = instrument(EDGE, arm)
        output = operators @ pair @ operators.conj().transpose(0, 2, 1)
        table = np.einsum("dij,bji->bd", read, output).real
        observations[arm] = histogram(rng, table)
    return observations


def branch_checks():
    results = {}
    unlike = np.kron(np.eye(6)[0], np.eye(6)[3])
    for arm in ("registered", "first_pair_comparison_plus", "hold_first_turn", "no_commutator"):
        trace_error = unital_error = 0.
        for edge in mv.LABELLING:
            ops = instrument(edge, arm)
            adjoints = ops.conj().transpose(0, 2, 1)
            trace_error = max(trace_error, np.linalg.norm((adjoints @ ops).sum(0)-I36))
            unital_error = max(unital_error, np.linalg.norm((ops @ adjoints).sum(0)-I36))
        branch_masses = np.sum(abs(instrument(EDGE, arm) @ unlike)**2, axis=1)
        results[arm] = {"max_trace_error": trace_error, "max_unital_error": unital_error,
                        "unlike_sector_probabilities": branch_masses.tolist(),
                        "sector_one_arrives_at_left": sum(mass for mass, (_, a, _) in
                                                         zip(branch_masses, LABELS) if a == 1)}
    return results


def source_hash():
    return sha256(TAPE.read_bytes()).hexdigest()


def source_files():
    root = TAPE.parents[5]
    files = [Path(__file__), TAPE, Path(mv.__file__), Path(carrier.__file__)]
    files += [Path(fn.__code__.co_filename) for fn in
              (run_cli, face_histogram, spin_packet, physical_release)]
    return {str(file.relative_to(root)): sha256(file.read_bytes()).hexdigest()
            for file in sorted(files)}


def antipodal_word(antipodes):
    """Factor the relaunch permutation into graph-edge transpositions for the proof."""
    word = []
    for start, end in enumerate(antipodes):
        if start >= end:
            continue
        paths = deque([(start,)])
        seen = {start}
        while paths:
            path = paths.popleft()
            if path[-1] == end:
                break
            for a, b in mv.LABELLING:
                if path[-1] not in (a, b):
                    continue
                other = b if a == path[-1] else a
                if other not in seen:
                    seen.add(other)
                    paths.append((*path, other))
        else:
            raise ValueError("antipode is unreachable")
        edges = list(zip(path[:-1], path[1:]))
        word.extend(edges + edges[-2::-1])
    position = list(range(len(antipodes)))
    for a, b in word:
        position[a], position[b] = position[b], position[a]
    if position != antipodes:
        raise ValueError("edge permutation does not implement the physical relaunch")
    return word


def run():
    """Compare antipodally reloaded windings on a connected twelve-port cell."""
    vertices, faces = cell_geometry()
    antipodes = [int(np.argmin(vertices@v)) for v in vertices]
    if not np.allclose(vertices[antipodes], -vertices):
        raise ValueError("stock assignment must invert the sphere")
    spectra = {arm: additive_spectrum(arm) for arm in
               ("registered", "hold_first_turn", "no_commutator")}
    channels = branch_checks()
    labs, summaries = [], []
    for seed, source in zip(SEEDS, json.loads(TAPE.read_bytes())["labs"], strict=True):
        rng = np.random.default_rng(seed)
        material = physical_release(vertices, source["public_tape"][:90], True)
        panel = {"release": material, "antipodal": material[antipodes],
                 "conjugate": material.conj(), "blank": stocks(vertices)["uniform"]}
        readings = {}
        for name, texture in panel.items():
            geometric = spin_packet(texture, faces, [0], rng)
            readings[name] = {"purity_records": geometric["purity"], "faces": geometric["faces"],
                              "winding": geometric["sphere"],
                              "polarization": polarize(rng, texture, vertices[0])}
        labs.append({"seed": seed, "source_seed": source["seed"], "readings": readings})
        summaries.append({name: {"winding": r["winding"], "spin_before_and_after":
                                 {arm: bank["mean"] for arm, bank in r["polarization"].items()}}
                          for name, r in readings.items()})
    validate(labs, spectra, channels)
    return {"schema": "oph.mv.row01.retained-winding.v1", "source_sha256": source_hash(),
            "source_files_sha256": source_files(), "algebraic_permutation_word": antipodal_word(antipodes),
            "polarimeter_trials": SHOTS, "edge": EDGE, "antipodal_reload": antipodes,
            "faces": faces, "branch_order_sign_left_right": LABELS,
            "spin_order": ["positive", "zero", "negative", "other sector"],
            "channel_checks": channels, "additive_meter_spectra": spectra,
            "summary": summaries, "labs": labs}


def validate(labs, spectra, channels):
    if {key: val["dimension"] for key, val in spectra.items()} != {
            "registered": 2, "hold_first_turn": 10, "no_commutator": 2}:
        raise ValueError("unexpected dimension of the additive fixed space")
    for ch in channels.values():
        if max(ch["max_trace_error"], ch["max_unital_error"]) > 1e-11:
            raise ValueError("incomplete signed pair channel")
        if abs(ch["sector_one_arrives_at_left"] - .5) > 1e-12:
            raise ValueError("changed comparator suppressed transport of the control")
    for lab in labs:
        records = lab["readings"]
        if {k: r["winding"]["integer"] for k, r in records.items()} != {
                "release": 1, "antipodal": -1, "conjugate": -1, "blank": 0}:
            raise ValueError("winding reader unresolved or changed")
        for r in records.values():
            spins = r["polarization"]
            if abs(spins["first_pair_comparison_plus"]["mean"] - spins["before"]["mean"]) > 1e-12:
                raise ValueError("the changed comparison failed its sector-zero identity")
        if abs(records["release"]["polarization"]["before"]["mean"] -
               records["antipodal"]["polarization"]["before"]["mean"]) < .01:
            raise ValueError("polarimeter does not detect the relaunch")
        if abs(records["release"]["polarization"]["registered"]["mean"] -
               records["release"]["polarization"]["before"]["mean"]) < .01:
            raise ValueError("proposed fixed-spin counterexample unresolved")


if __name__ == "__main__":
    run_cli(__file__, run)
