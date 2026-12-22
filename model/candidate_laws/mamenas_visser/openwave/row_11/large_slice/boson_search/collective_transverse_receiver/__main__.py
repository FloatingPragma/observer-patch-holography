"""Read two cold collective polarization modes on three coherent optical copies."""

import argparse
import gzip
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation.reference import operators
from .....row_09.__main__ import frame
from .....row_29.emission_reception.measure import TOL, arrival, branch, clock, norm
from .....row_29.emitted_plane.measure import chord_in_receiver_frame
from .. import photon_routes_held as held
from .. import photon_routes_replay as replay
from ..closed_return.__main__ import ARCHIVE, enroll
from ..vertex_or_transient.__main__ import verify


OUT = Path(__file__).with_name("receipt.json.gz")
STARTS = 2**38
SEEDS = (390371, 390373)
FAMILY = 2048
EMITTERS = (1, 3, 6)
PICKUPS = (0, 2, 11)
GATEWAY = (8, 10)


def local_turn(p, q, bit):
    return sum(operators(p, q, bit))


def lane(source_port, pickup, opposite):
    source_clock = (source_port, GATEWAY[0])
    receiver_clock = tuple(int(opposite[p]) for p in source_clock[::-1])
    end_turns = [[local_turn(*edge, bit) for bit in (0, 1)] for edge in (source_clock, receiver_clock)]
    np.testing.assert_allclose(end_turns[1][1], end_turns[0][1].conj().T, atol=TOL, rtol=0)
    modes = np.pad(frame(source_clock, 0), ((0, 3), (0, 0)))
    diagonal = modes.conj().T @ end_turns[0][1] @ modes
    np.testing.assert_allclose(diagonal, np.diag(np.diag(diagonal)), atol=TOL, rtol=0)
    energy = -np.angle(np.diag(diagonal))
    sorting = np.argsort(energy)
    g, e, upper = modes[:, sorting].T
    gap = energy[sorting[1]]-energy[sorting[0]]

    def native_plus(launch):
        material = np.einsum("a,b,c,d->abcd", launch, g, g, g)
        for i, gate in enumerate((source_clock, GATEWAY, (GATEWAY[1], pickup))):
            turn = local_turn(*gate, 0)
            np.testing.assert_allclose(turn, np.eye(6), atol=TOL, rtol=0)
            material = branch(material, i, 0, turn)
        return material

    vacuum = native_plus(g)
    np.testing.assert_allclose(vacuum, np.einsum("a,b,c,d->abcd", g, g, g, g), atol=TOL, rtol=0)
    occupied = native_plus(e)
    reference = np.einsum("a,b,c,d->abcd", g, g, g, e)
    np.testing.assert_allclose(np.vdot(reference, occupied), 1/8, atol=TOL, rtol=0)
    np.testing.assert_allclose(arrival(occupied, 3, e, g), 1/64, atol=TOL, rtol=0)
    np.testing.assert_allclose(norm(occupied), 11/32, atol=TOL, rtol=0)
    return np.column_stack((g, e, upper)), end_turns, receiver_clock, float(gap)


def prepare_axes(receiver_rays, direction):
    # The fixed passive decoder is measured from all three independent rays.
    # Its norm fixes a common acceptance scale before choosing any launch.
    sv = np.linalg.svd(receiver_rays, compute_uv=False)
    read = receiver_rays/sv[0]
    weights, axes = np.linalg.eigh(np.eye(3) - read.T @ read)
    rejected = (axes * np.sqrt(np.maximum(0, weights))) @ axes.T
    np.testing.assert_allclose(read.T @ read + rejected.T @ rejected, np.eye(3), atol=TOL, rtol=0)
    _, _, vectors = np.linalg.svd((direction @ read)[None])
    tangent = vectors[1:].T
    _, rotation = np.linalg.eigh(tangent.T @ read.T @ read @ tangent)
    shots = tangent @ rotation
    mapped = read @ shots
    gains = np.linalg.norm(mapped, axis=0)
    u, v = (mapped/gains).T
    analyzers = np.column_stack((u, v, direction))
    np.testing.assert_allclose(analyzers.T @ analyzers, np.eye(3), atol=TOL, rtol=0)
    axial = np.linalg.solve(read, direction)
    handed = (shots[:, 0]/gains[0] + 1j*shots[:, 1]/gains[1])
    launches = {
        "first_transverse": shots[:, 0], "second_transverse": shots[:, 1],
        "axial": axial/np.linalg.norm(axial),
        "positive_circular": handed/np.linalg.norm(handed),
        "negative_circular": handed.conj()/np.linalg.norm(handed),
    }
    circular = np.column_stack(((u + 1j*v)/sqrt(2), (u - 1j*v)/sqrt(2), direction))
    return read, launches, (analyzers, circular), sv, gains


def acquire(preparation, output_law, rng):
    heralds = rng.binomial(STARTS, preparation, size=(2, len(preparation)))
    # Three decoder outcomes, a refused decoder with hot receiver, a refused
    # cold collection on the all-plus history, and other native signed words.
    transported = np.sum(output_law, axis=1)
    nominal = np.c_[
        output_law/64, np.maximum(0, 1-transported)/64,
        np.full(2, 11/32-1/64), np.full(2, 1-11/32),
    ]
    np.testing.assert_allclose(nominal.sum(axis=1), 1, atol=TOL, rtol=0)
    counts = np.array([rng.multinomial(n, row) for n, row in zip(heralds.sum(axis=1), nominal, strict=True)])
    admitted = counts[:, :3].sum(axis=1)
    probability = counts[:, :3]/admitted[:, None]
    radius = np.sqrt(log(2*FAMILY/.01)/(2*admitted))
    np.testing.assert_array_less(abs(probability - output_law/transported[:, None]),
                                 np.broadcast_to(radius[:, None], probability.shape))
    return {
        "source_heralds_by_analyzer_and_opening": heralds.tolist(),
        "X_and_circular_outcomes_then_decoder_cold_and_sign_refusals": counts.tolist(),
        "cold_receiver_positive_line_counts": counts[:, :4].sum(axis=1).tolist(),
        "conditional_field_probabilities": probability.tolist(), "simultaneous_99_radius": radius.tolist(),
    }


def run():
    topology, archive, *_ = enroll()
    owners = topology["enrolled_owners"]
    first, second = (next(i for i, x in enumerate(owners) if x["row"] == row)
                     for row in (7961444, 7961449))
    assert any(edge[:2] == [first, second] and edge[4:6] == list(GATEWAY)
               for edge in topology["enrolled_links"])
    vectors = law.port_vectors()[0]
    opposite = np.argmax(np.all(vectors[:, None] == -vectors[None], axis=2), axis=1)
    contacts = {frozenset(x) for x in law.LABELLING}
    lanes = [lane(p, q, opposite) for p, q in zip(EMITTERS, PICKUPS, strict=True)]
    paths = [[(first, p), (first, GATEWAY[0]), (second, GATEWAY[1]), (second, q)]
             for p, q in zip(EMITTERS, PICKUPS, strict=True)]
    for path, (_, _, receiver_clock, _) in zip(paths, lanes, strict=True):
        assert all(frozenset(path[i][1] for i in pair) in contacts for pair in ((0, 1), (2, 3)))
        assert all(not (owners[i]["sector_word"] >> p) & 1 for i, p in [*path, *((second, p) for p in receiver_clock)])
    delta = lanes[0][3]
    np.testing.assert_allclose([row[3] for row in lanes], delta, atol=TOL, rtol=0)
    receiver_clock = np.kron(np.kron(lanes[0][1][1][1], lanes[1][1][1][1]), lanes[2][1][1][1])
    ground = np.array([m[:, 0] for m, *_ in lanes])
    cold_ray = np.einsum("a,b,c->abc", *ground).ravel()
    cold_advance = np.vdot(cold_ray, receiver_clock @ cold_ray)
    np.testing.assert_allclose(receiver_clock @ cold_ray, cold_advance*cold_ray, atol=TOL, rtol=0)
    for i, (modes, *_) in enumerate(lanes):
        state = ground.copy()
        state[i] = modes[:, 1]
        excited = np.einsum("a,b,c->abc", *state).ravel()
        np.testing.assert_allclose(receiver_clock @ excited, np.exp(1j*delta)*cold_advance*excited, atol=TOL, rtol=0)
    rays = np.array([m[:3, 1] for m, *_ in lanes]).T
    np.testing.assert_allclose(rays.imag, 0, atol=TOL, rtol=0)
    chord = chord_in_receiver_frame(*(int(owners[i]["address"]) for i in (first, second)))[:3]
    decoder, launches, analyzers, singular, gains = prepare_axes(rays.real, chord)

    roots = tuple(s-1 for s in json.loads(held.DESIGN.read_text())["held_parked_sweeps"])
    heralds, cold = [], []

    def prepare(**record):
        if record["lag"] != 0:
            return
        hot, ground = [], []
        for path, (modes, *_) in zip(paths, lanes, strict=True):
            recovered = np.array([record["native_material"][i, p] for i, p in path])
            overlaps = recovered @ modes[:3, :2].conj()
            auxiliary = np.prod(overlaps[1:, 0])
            ground.append(overlaps[0, 0]*auxiliary)
            hot.append(overlaps[0, 1]*auxiliary)
        heralds.append([hot[k]*np.prod([x for j, x in enumerate(ground) if j != k]) for k in range(3)])
        cold.append(abs(np.prod(ground))**2)

    archived = replay.run(roots, record_booking=prepare, topology=topology, source=archive)
    assert len(heralds) == 16
    basis = np.asarray(heralds)
    stations = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        clocks = [clock(rng, modes, (turns[0], None, turns[1])) for modes, turns, *_ in lanes]
        assert all(side[0]["interval"][0] < delta < side[0]["interval"][1] for both in clocks for side in both)
        bins = {}
        for name, launch in launches.items():
            preparation = abs(basis @ launch.conj())**2
            for arm in ("coherent", "copied") if name.endswith("circular") else ("coherent",):
                terms = np.outer(launch, launch.conj()) if arm == "coherent" else np.diag(abs(launch)**2)
                field = decoder @ terms @ decoder.T
                table = np.array([np.diag(reader.conj().T @ field @ reader).real for reader in analyzers])
                pane = acquire(preparation, np.maximum(0, table), rng)
                bins[f"{name}_{arm}"] = pane
                probability = np.array(pane["conditional_field_probabilities"])
                width = np.array(pane["simultaneous_99_radius"])
                mapping = {"first_transverse": (0, 0), "second_transverse": (0, 1),
                           "axial": (0, 2), "positive_circular": (1, 0), "negative_circular": (1, 1)}
                if arm == "coherent":
                    read, line = mapping[name]
                    assert probability[read, line]-width[read] > .97
                else:
                    np.testing.assert_allclose(table[1, 0], table[1, 1], atol=TOL, rtol=0)
                    assert abs(probability[1, 0]-probability[1, 1]) < 2*width[1]
        left, right = (bins[f"{sign}_circular_copied"] for sign in ("positive", "negative"))
        positive, negative = (np.asarray(a["conditional_field_probabilities"])[1] for a in (left, right))
        assert abs(positive[0]-negative[0]) < left["simultaneous_99_radius"][1]+right["simultaneous_99_radius"][1]
        stations.append({"native_clock_lanes": clocks, "polarization": bins,
                         "parked_source_heralds": rng.binomial(STARTS, cold).tolist(),
                         "parked_positive_line_hits": 0})
    return {
        "archive_source_sha256": sha256(replay.SOURCE.read_bytes()).hexdigest(),
        "archive_extension_sha256": sha256(ARCHIVE.read_bytes()).hexdigest(),
        "held_design_sha256": sha256(held.DESIGN.read_bytes()).hexdigest(),
        "archive_sign_bits_checked": archived["original_distinct_comparison_bits_checked"],
        "archive_terminal_bits_checked": archived["original_terminal_bits_checked"],
        "lane_ports": [[[owners[i]["row"], p] for i, p in path] for path in paths],
        "receiver_clock_seams": [row[2] for row in lanes],
        "chord_in_receiver_chart": chord.tolist(),
        "receiver_frame_singular_values": singular.tolist(), "transverse_decode_amplitudes": gains.tolist(),
        "one_excitation_per_common_clock_gap": delta, "exact_cold_arrival_given_preparation": 1/64,
        "decoder": decoder.tolist(), "linear_analyzers": analyzers[0].tolist(),
        "launches_real_imag": {name: [value.real.tolist(), value.imag.tolist()] for name, value in launches.items()},
        "seeds": SEEDS, "starts_per_setting_and_held_opening": STARTS, "stations": stations,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    data = (json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n").encode()
    if args.write:
        OUT.write_bytes(gzip.compress(data, mtime=0))
    else:
        verify(json.loads(gzip.decompress(OUT.read_bytes())), json.loads(data))
    print("Two transverse collective cold arrivals at a fixed positive clock gap")
