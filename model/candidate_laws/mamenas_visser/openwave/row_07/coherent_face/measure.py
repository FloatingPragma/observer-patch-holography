"""Three coherent retained comparisons with every sign and every final vacancy recorded."""
import argparse
import json
import math
from itertools import product
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser.openwave.row_03.weighed_return.instrument import source
from model.candidate_laws.mamenas_visser.openwave.row_07.whole_exchange import exchange
from model.candidate_laws.mamenas_visser.openwave.row_07.whole_exchange.__main__ import (
    SOURCES, load_sources, rest, timed,
)

HERE = Path(__file__).resolve().parent
SIGNS = tuple(product((1, -1), repeat=3))
SHOTS = 2**26
SEEDS = (742061, 742079)
ARMS = ("native", "location_record", "exterior_lift")
VACANCY = [np.array([word[site] == 0 for word in exchange.WORDS]) for site in range(3)]


def prepared():
    excerpt, contrast, clocks = load_sources()
    _, raw, modes, _, _ = source(excerpt, 4, contrast)
    sector = rest.sphere.first_word(excerpt)[4]
    one = float(abs(np.vdot(modes[:, 1], raw)) ** 2)
    face = exchange.face(4)
    for edge in exchange.LOCAL_EDGES:
        for setting in (0., math.sqrt(2)):
            pulse = exchange.local_pulse(face, edge, modes, sector, setting)
            np.testing.assert_allclose(pulse, np.eye(27), atol=1e-12)
    return face, sector, clocks, one


def one_hop_calibration(edges, graded):
    # The independent polarimeter recombines a lone circular stock with a single vacancy.
    calibrated = []
    for edge in edges:
        word = [0, 0, 0]
        word[edge[0]] = 1
        start = exchange.ket(tuple(word))
        word[edge[0]], word[edge[1]] = word[edge[1]], word[edge[0]]
        moved = exchange.ket(tuple(word))
        cross = exchange.permutation(edge, graded=graded)
        measured = []
        for sign in (1, -1):
            after = (start + sign * cross @ start) / 2
            interference = np.outer(start, moved) + np.outer(moved, start)
            value = np.vdot(after, interference @ after).real / np.vdot(after, after).real
            measured.append(float(value))
        calibrated.append(measured)
    return calibrated


def census(edges, arm, phase, wave=None):
    if wave is None:
        wave = exchange.ket((1, 1, 0))
    tagged_site = next(i for i in edges[0] if i != 2)
    phaseplate = np.where(VACANCY[tagged_site], np.exp(1j * phase), 1)
    cross = [exchange.permutation(e, graded=arm == "exterior_lift") for e in edges]
    probabilities = []
    for signs in SIGNS:
        first = (wave + signs[0] * cross[0] @ wave) / 2
        branches = [phaseplate * first]
        if arm == "location_record":
            # Orthogonal unread memory, with a joint sum over all distinct first-location records.
            branches = [branches[0] * flag for flag in VACANCY]
        final = np.zeros(3)
        for out in branches:
            for s, operator in zip(signs[1:], cross[1:], strict=True):
                out = (out + s * operator @ out) / 2
            final += np.array([np.vdot(out[flag], out[flag]).real for flag in VACANCY])
        probabilities.append(final)
    probabilities = np.array(probabilities)
    np.testing.assert_allclose(probabilities.sum(), 1., atol=1e-12)
    return probabilities


def read_fringe(tables, calibrations):
    weight = np.array([math.prod(calibrations[j][int(s < 0)] for j, s in enumerate(word))
                       for word in SIGNS])
    return [float(2 * weight @ (tables[j][:, 2] - tables[j + 2][:, 2])) for j in (0, 1)]


def crossed_references(edges):
    wave = exchange.bells()
    first_site = next(i for i in edges[0] if i != 2)
    receivers = [exchange.bells(crossed=b) for b in (False, True)]
    cells = []
    for signs in SIGNS:
        flats = []
        for visited in (False, True):
            out = wave.copy()
            for step, (edge, sign) in enumerate(zip(edges, signs, strict=True)):
                out = (out + sign * exchange.permutation(edge) @ out) / 2
                if step == 0:
                    flag = VACANCY[first_site] if visited else ~VACANCY[first_site]
                    out *= flag[:, None]
            terminal = out * VACANCY[2][:, None]
            home = float(np.vdot(terminal, terminal).real)
            other = float(np.vdot(out, out).real) - home
            passes = [float(abs(np.vdot(target, terminal)) ** 2) for target in receivers]
            # Home and crossed are alternate readouts on separate cohorts.
            flats.append([home, max(other, 0.), *passes])
        cells.append(flats)
    matrix = np.array(cells)
    np.testing.assert_allclose(matrix[:, :, :2].sum(), 1., atol=1e-12)
    return matrix


def run():
    face, sector, clocks, one = prepared()
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    routes = {}
    largest_radius = 0.
    for order, edges in (("forward", exchange.LOCAL_EDGES), ("reverse", exchange.LOCAL_EDGES[::-1])):
        route = {}
        for arm in ARMS:
            calibrations = one_hop_calibration(edges, arm == "exterior_lift")
            tables = [census(edges, arm, step * math.pi / 2) for step in range(4)]
            measured = []
            for rng in rngs:
                draws, frequencies, radii = [], [], []
                for table in tables:
                    refused, left, right, admitted = rng.multinomial(
                        SHOTS, [(1 - one) ** 2, one * (1 - one), one * (1 - one), one**2]
                    ).tolist()
                    counts = rng.multinomial(admitted, table.ravel()).reshape(table.shape)
                    draws.append({"neither_left_only_right_only": [refused, left, right],
                                  "both": admitted, "sign_word_by_vacancy": counts.tolist()})
                    frequencies.append(counts / admitted)
                    # Each conditional trial contributes one signed return in [-1,1].
                    radii.append(math.sqrt(2 * math.log(2 * 48 / .01) / admitted))
                radius = max(2 * (radii[j] + radii[j + 2]) for j in (0, 1))
                largest_radius = max(largest_radius, radius)
                measured.append({"phase_banks": draws, "XY": np.round(read_fringe(frequencies, calibrations), 9).tolist(),
                                 "simultaneous_radius": math.ceil(radius * 1e8) / 1e8})
            route[arm] = {
                "one_core_hop_visibilities": calibrations, "registered_XY": np.round(read_fringe(tables, calibrations), 10).tolist(),
                "sign_word_by_final_vacancy_law": [x.round(10).tolist() for x in tables], "labs": measured,
            }
        routes[order] = route
        ref = crossed_references(edges)
        reference_labs = []
        for rng in rngs:
            banks = {}
            for det, k in (("original", 2), ("crossed", 3)):
                probs = np.stack([ref[:, :, k], ref[:, :, 0] - ref[:, :, k], ref[:, :, 1]], axis=-1)
                probs = np.maximum(probs, 0.)
                source_counts = rng.multinomial(SHOTS,
                    [(1 - one) ** 2, one * (1 - one), one * (1 - one), one**2]).tolist()
                sampled = rng.multinomial(source_counts[-1], probs.ravel() / probs.sum())
                banks[det] = {"source_neither_left_right_both": source_counts,
                              "word_first_visit_returnpass_returnmiss_other": sampled.reshape(probs.shape).tolist()}
            reference_labs.append(banks)
        route["reference_calibration"] = {"word_first_visit_home_other_original_crossed": ref.round(10).tolist(),
                                          "labs": reference_labs}
    return {"schema": "mv.ow07.coherent_face.v1", "source_port": 4, "face": face,
            "source_hashes": {k: v[1] for k, v in SOURCES.items()}, "triplet": int(sector),
            "one_source_herald_probability": one, "source_clock": [timed(x) for x in clocks],
            "original_pairs_per_bank": SHOTS, "seeds": SEEDS, "phase_steps_in_quarter_turns": [0, 1, 2, 3],
            "sign_word_order": SIGNS, "confidence": .99, "largest_radius": math.ceil(largest_radius * 1e8) / 1e8,
            "routes": routes}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    text = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    target = HERE / "results.json"
    if args.write:
        target.write_text(text)
    elif text != target.read_text():
        raise SystemExit("The coherent crossing receipt differs.")
    print("Both routes, all signs, locations, admissions, controls and fringe quadratures agree.")
