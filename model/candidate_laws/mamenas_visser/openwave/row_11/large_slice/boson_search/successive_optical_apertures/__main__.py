"""Compare two successive spatial apertures on the same retained optical history."""

import argparse
import gzip
from hashlib import sha256
from itertools import combinations, product
import json
from math import log
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from .....row_29.emission_reception.measure import TOL, branch, clock
from .....row_29.emitted_plane.measure import chord_in_receiver_frame
from .. import photon_routes_held as held
from .. import photon_routes_replay as replay
from ..closed_return.__main__ import enroll
from ..retained_momentum_aperture.__main__ import OUT as APERTURE
from ..retained_momentum_aperture.__main__ import reference_phase, spatial_components
from ..retained_optical_arrival.__main__ import apparatus, candidate_routes
from ..vertex_or_transient.__main__ import verify


OUT = Path(__file__).with_name("receipt.json.gz")
SEEDS = (390293, 390311)
STARTS = 2**28
FAMILY = 32768
WORDS = tuple(product((0, 1), repeat=3))
PAIRS = tuple(combinations(range(3), 2))
ARMS = (
    ("ordinary", 0, 0),
    ("upstream_clock", 1, 0),
    ("reverse_upstream_clock", -1, 0),
    ("late_clock", 0, 1),
    ("opposite_clock_turns", 1, -1),
)


def contractions(modes, turns):
    """Reduce the actual collector sign branches in the one-line location basis."""
    ground, hot = modes[:, (0, 1)].T
    locations = []
    for place in (1, 2, 3):
        refs = [ground] * 4
        refs[place] = hot
        locations.append(np.einsum("a,b,c,d->abcd", *refs))
    meters = np.asarray(locations).reshape(3, -1).conj()

    def receive(tensor):
        return meters @ tensor.reshape(-1)

    native = np.array([
        np.column_stack([receive(branch(tensor, 2, bit, turns[2][bit])) for tensor in locations[:2]])
        for bit in (0, 1)
    ])
    u = turns[2][1]
    phase = np.vdot(ground, u @ ground) * np.vdot(hot, u @ hot)
    np.testing.assert_allclose(native, [
        [[1, 0], [0, .5], [0, .5]],
        [[0, 0], [0, phase/2], [0, -phase/2]],
    ], atol=TOL, rtol=0)
    cold = native.copy()
    cold[:, 0] = 0
    np.testing.assert_allclose(cold[:, :, 0], 0, atol=TOL, rtol=0)
    # Two supplied nearest exchanges move outlet then relay to relay then pickup.
    transfer = np.column_stack([
        receive(tensor.swapaxes(2, 3).swapaxes(1, 2)) for tensor in locations[:2]
    ])
    np.testing.assert_allclose(transfer, [[0, 0], [1, 0], [0, 1]], atol=TOL, rtol=0)
    return {
        "native_three_positions": native,
        "native_cold_source": cold,
        # Two independent sign labels with probability 1/4 each, plus refusal.
        "supplied_exchanges": np.repeat((transfer/2)[None], 2, axis=0),
    }


def launched_vectors(initial, operator, phase, early, late):
    vectors = []
    for emit, gate, collector in WORDS:
        aperture = initial[2*emit+gate] * np.array([1, phase**early])
        terminal = operator[collector] @ aperture
        vectors.append(terminal * np.array([1, 1, phase**late]))
    return np.array(vectors)


def three_pair_probabilities(vectors):
    settings = []
    for phase in (1, 1j):
        for i, j in PAIRS:
            x, y = vectors[:, i], vectors[:, j] * phase.conjugate()
            rest = vectors[:, 3-i-j]
            settings.append(np.stack((abs(x+y)**2/2, abs(x-y)**2/2, abs(rest)**2), axis=-1))
    return np.array(settings)


def read(vectors, preparations, rng):
    probabilities = three_pair_probabilities(vectors)
    weights = probabilities.sum(axis=2)
    np.testing.assert_allclose(weights, np.broadcast_to(weights[0], weights.shape), atol=TOL, rtol=0)
    nominal = np.c_[probabilities.reshape(6, -1), np.maximum(0, 1-weights.sum(axis=1))]
    np.testing.assert_allclose(nominal.sum(axis=1), 1, atol=TOL, rtol=0)
    heralds = rng.binomial(STARTS, preparations, size=(6, len(preparations)))
    counts = np.array([rng.multinomial(n, p) for n, p in zip(heralds.sum(axis=1), nominal, strict=True)])
    measured = counts[:, :-1].reshape(probabilities.shape)
    denominator = measured.sum(axis=2)
    estimate = (measured[..., 0] - measured[..., 1])/denominator
    radius = np.sqrt(2*log(2*FAMILY/.01)/denominator)
    exact = (probabilities[..., 0] - probabilities[..., 1])/weights
    np.testing.assert_array_less(abs(estimate-exact), radius)
    return {
        "preparation_counts_by_analyzer_and_opening": heralds.tolist(),
        "plus_minus_complement_by_word_and_total_other": counts.tolist(),
        "signed_mean": estimate.tolist(),
        "joint_99_radius": radius.tolist(),
    }, exact


def distinct_influences(records, expected, phase):
    base, forward, reverse, late, opposite = expected
    plus = slice(0, None, 2)
    minus = slice(1, None, 2)
    gateway_parity = np.array([1-2*gate for _, gate, _ in WORDS])
    np.testing.assert_allclose(base[3:], 0, atol=TOL, rtol=0)
    for report, values in zip(records, expected, strict=True):
        lower = abs(np.asarray(report["signed_mean"])) - np.asarray(report["joint_99_radius"])
        assert np.all(lower[3:][abs(values[3:]) > .25] > .23)
        assert np.all(lower[3:][abs(values[3:]) <= TOL] <= 0)
    np.testing.assert_allclose(forward[4, plus], -reverse[4, plus], atol=TOL, rtol=0)
    np.testing.assert_allclose(forward[5], 0, atol=TOL, rtol=0)
    np.testing.assert_allclose(opposite[4], 0, atol=TOL, rtol=0)
    np.testing.assert_allclose(opposite[5], -late[5], atol=TOL, rtol=0)
    if abs(forward[4, plus]).max() > TOL:
        np.testing.assert_allclose(forward[3, plus], forward[4, plus], atol=TOL, rtol=0)
        np.testing.assert_allclose(forward[4, plus]*gateway_parity[plus], (2/3)*phase.imag,
                                   atol=TOL, rtol=0)
        np.testing.assert_allclose(forward[4, minus], 0, atol=TOL, rtol=0)
    else:
        np.testing.assert_allclose(forward[3:], 0, atol=TOL, rtol=0)
    assert abs(late[5]).min() > .25


def aperture_geometry(sites, owners):
    source = int(owners[sites[1][0]]["address"])
    receiver = int(owners[sites[2][0]]["address"])
    chord = chord_in_receiver_frame(source, receiver)[:3]
    frames = law.port_vectors()[0]
    local = frames[sites[3][1]] - frames[sites[2][1]]
    local /= np.linalg.norm(local)
    assert abs(chord @ local) < .999
    return {"gateway_chord": chord.tolist(), "local_port_chord": local.tolist(),
            "local_port_and_gateway_direction_cosine": float(chord @ local)}


def run():
    topology, source, *_ = enroll()
    raw = APERTURE.read_bytes()
    prior = json.loads(gzip.decompress(raw))
    starts = tuple(s-1 for s in json.loads(held.DESIGN.read_text())["held_parked_sweeps"])
    assert sha256(held.DESIGN.read_bytes()).hexdigest() == prior["held_design_sha256"]
    owners = topology["enrolled_owners"]
    routes = [path for _, sites in candidate_routes(topology) for path in (sites, sites[::-1])]
    instruments = [apparatus(sites) for sites in routes]
    preps = []

    def book(**record):
        if record["lag"] != 0:
            return
        row = []
        for sites, (modes, _, _) in zip(routes, instruments, strict=True):
            archived = np.array([record["native_material"][i, port] for i, port in sites])
            refs = modes[:3, (1, 0, 0, 0)].T.conj()
            row.append(float(np.clip(np.prod(abs(np.sum(archived * refs, axis=1))**2), 0, 1)))
        preps.append(row)

    checked = replay.run(starts, record_booking=book, topology=topology, source=source)
    assert len(preps) == 16
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    report = []
    for i, (sites, (modes, levels, turns), prep) in enumerate(zip(routes, instruments, np.array(preps).T, strict=True)):
        addresses = [[owners[j]["row"], port] for j, port in sites]
        assert addresses == prior["routes"][i]["ports"]
        np.testing.assert_allclose(prep, prior["routes"][i]["prepared_probability_by_opening"], atol=TOL, rtol=0)
        geometry = aperture_geometry(sites, owners)
        aperture = spatial_components(modes, turns)["gateway"]
        phase = reference_phase(modes, levels, turns)
        operators = contractions(modes, turns)
        held_reads = []
        for lab in rngs:
            clock_reads = clock(lab, modes, turns)
            assert all(side[0]["interval"][0] < levels[1] < side[0]["interval"][1] for side in clock_reads)
            menus = {}
            for instrument, operator in operators.items():
                panels, expected = [], []
                for _, first, second in ARMS:
                    vectors = launched_vectors(aperture, operator, phase, first, second)
                    weights = np.sum(abs(vectors)**2, axis=1)
                    nominal = [3/32, 1/32]*4 if instrument == "native_three_positions" else 1/32
                    np.testing.assert_allclose(weights, nominal, atol=TOL, rtol=0)
                    panel, law_by_word = read(vectors, prep, lab)
                    panels.append(panel)
                    expected.append(law_by_word)
                if instrument == "supplied_exchanges":
                    np.testing.assert_allclose(abs(expected[1][5]), phase.imag, atol=TOL, rtol=0)
                    np.testing.assert_allclose(expected[4][5], 0, atol=TOL, rtol=0)
                    lower = abs(np.array(panels[1]["signed_mean"])[5])-np.array(panels[1]["joint_99_radius"])[5]
                    assert lower.min() > .74
                else:
                    distinct_influences(panels, expected, phase)
                menus[instrument] = panels
            held_reads.append({"independent_clocks": clock_reads, "instruments": menus})
        report.append({"route": addresses, "aperture_directions_in_receiver_chart": geometry, "labs": held_reads})
    return {
        "prior_aperture_receipt_sha256": sha256(raw).hexdigest(),
        "original_sign_bits_checked": checked["original_distinct_comparison_bits_checked"],
        "original_terminal_bits_checked": checked["original_terminal_bits_checked"],
        "seeds": SEEDS, "starts_per_opening_and_setting": STARTS,
        "arm_order": [arm[0] for arm in ARMS], "analyzer_phase_then_pair": (("X", "Y"), PAIRS),
        "sign_words": WORDS, "routes": report,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        data = (json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n").encode()
        OUT.write_bytes(gzip.compress(data, mtime=0))
    else:
        verify(json.loads(gzip.decompress(OUT.read_bytes())), json.loads(json.dumps(result)))
    print("Same-history optical comparisons on", len(result["routes"]), "oriented routes")
