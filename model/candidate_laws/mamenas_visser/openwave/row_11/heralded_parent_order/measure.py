"""Read heralded parent lines and route-corrected daughters on the held face."""

import argparse
import gzip
from hashlib import sha256
from itertools import combinations, permutations
import json
import math
from pathlib import Path

import numpy as np

from ...row_24.current_coincidence.measure import bank
from ..held_daughter_order import measure as held

HERE = Path(__file__).resolve().parent
FACE = held.face
SHOTS = 2**30
SEEDS = (111901, 111917)
FAMILY = 2**14
TOL = 1e-12
AXES = np.eye(6)[3:]
ARMS = (*held.ARMS, "each_contact_raw", "each_contact_corrected")


def route_records(stocks, word, turns):
    """Copy the marked port after each contact and follow its calibration frame."""
    start = np.einsum("a,b,c->abc", *stocks)
    branches = [((0,), start, np.eye(3))]
    for tick, (sign, (a, b)) in enumerate(zip(word, FACE.PAIRS, strict=True)):
        rotation = turns[tick, sign]
        next_branches = []
        for route, wave, frame in branches:
            occupied = route[-1]
            mixed = FACE.turn((wave + sign * wave.swapaxes(a, b)) / 2, (a, b), rotation)
            destinations = (a, b) if occupied in (a, b) else (occupied,)
            for port in destinations:
                outgoing = np.zeros_like(mixed)
                FACE.locate(outgoing, port)[:] = FACE.locate(mixed, port)
                new_frame = rotation[3:, 3:] @ frame if port in (a, b) else frame
                next_branches.append(((*route, port), outgoing, new_frame))
        branches = next_branches
    return {
        "".join(map(str, route)): (held.record((wave,), np.eye(3)), held.record((wave,), frame))
        for route, wave, frame in branches
    }


def instrument(parent, incident, reference, turns):
    stocks = (AXES[parent], incident, reference)
    effects = {name: held.face_law(stocks, name, turns) for name in held.ARMS}
    routes = [route_records(stocks, word, turns) for word in FACE.WORDS]
    for word, recorded in zip(FACE.WORDS, routes, strict=True):
        tape = sum(raw for raw, _ in recorded.values())
        start = np.einsum("a,b,c->abc", *stocks)
        expected = held.record(FACE.run_word(start, word, turns, "flag_each_contact"), np.eye(3))
        np.testing.assert_allclose(tape, expected, atol=TOL, rtol=0)
        for raw, corrected in recorded.values():
            np.testing.assert_allclose(raw[:9].reshape(3, 3).sum(axis=1),
                                       corrected[:9].reshape(3, 3).sum(axis=1), atol=TOL, rtol=0)
            np.testing.assert_allclose(np.delete(corrected[:9].reshape(3, 3), parent, axis=1),
                                       0, atol=TOL, rtol=0)
            np.testing.assert_allclose(corrected[9:], 0, atol=TOL, rtol=0)
    for index, name in enumerate(ARMS[-2:]):
        effects[name] = np.array([[pair[index] for pair in word.values()] for word in routes])
    for effect in effects.values():
        np.testing.assert_allclose(effect.sum(), 1, atol=TOL, rtol=0)
    return effects, tuple(tuple(word) for word in routes)


def comparison(frequencies, radii):
    differences = {}
    arrows = []
    for a, b in combinations(range(3), 2):
        gap = float(frequencies[a, b] - frequencies[b, a])
        error = float(radii[a] + radii[b])
        differences[f"{a}->{b}"] = [gap - error, gap + error]
        if abs(gap) > error:
            arrows.append((a, b) if gap > 0 else (b, a))
    rankings = [order for order in permutations(range(3))
                if all(order.index(a) > order.index(b) for a, b in arrows)]
    return {"frequencies": frequencies.tolist(), "direction_intervals": differences,
            "arrows": arrows, "rankings": rankings}


def read_parents(material, rng):
    prepared = []
    admitted = np.zeros(3, dtype=np.int64)
    for key, probabilities in material:
        tape = np.array([bank(rng, probabilities, SHOTS) for _ in range(3)])
        admitted += tape.diagonal()
        prepared.append({"source": key, "requested_by_measured_line": tape.tolist()})
    return prepared, admitted


def flagged_forecast(turns):
    """After summing the middle signs, the two recorded routes have fixed weights."""
    result = np.zeros((3, 3))
    for word in FACE.WORDS:
        first, middle, final = (turns[tick, sign][3:, 3:] for tick, sign in enumerate(word))
        result += (2 * abs((final @ first).T)**2 + abs((final @ middle @ first).T)**2) / 64
    return result


def run():
    usb = (held.HERE / "sources.json.gz").read_bytes()
    archives = json.loads(gzip.decompress(usb))["levels"]
    (modes, _), _ = FACE.references()[0]
    _, admission, emitted, source = held.actual_source("emitted")
    np.testing.assert_allclose(emitted, np.outer(modes[:, 2], modes[:, 2].conj()), atol=TOL, rtol=0)
    np.testing.assert_allclose(admission, source[:, 1, 2], atol=TOL, rtol=0)
    turns = {(tick, sign): sum(FACE.law.seam_kraus(tuple(FACE.PORTS[p] for p in pair),
                                                 math.sqrt(2) if sign < 0 else 0))
             for tick, pair in enumerate(FACE.PAIRS) for sign in FACE.SIGNS}
    alternatives = {"emitted": modes[:, 2], "axial": modes[:, 1]}
    effects = {}
    exact = {}
    forecast = flagged_forecast(turns) * sum(admission)
    np.testing.assert_allclose(forecast.sum(axis=0), forecast.sum(axis=1), atol=TOL, rtol=0)
    for label, incident in alternatives.items():
        matrices = []
        for parent in range(3):
            observed, routes = instrument(parent, incident, modes[:, 1], turns)
            matrices.append(observed)
        effects[label] = matrices
        exact[label] = {}
        for name in ARMS:
            rows = []
            for observed in matrices:
                probs = observed[name][..., 6:9]
                rows.append(probs.reshape(-1, 3).sum(axis=0) * sum(admission))
            exact[label][name] = comparison(np.array(rows), np.full(3, TOL))
        for name in ("flag_before_final", "each_contact_raw"):
            np.testing.assert_allclose(exact[label][name]["frequencies"], forecast, atol=TOL, rtol=0)
    # On ++− the same marked turn appears at the last port for all three paths.
    for parent in range(3):
        direction = turns[2, -1][3:, 3:] @ np.eye(3)[:, parent]
        for label in alternatives:
            for name in ("coherent", "flag_before_final"):
                counts = effects[label][parent][name][FACE.WORDS.index((1, 1, -1)), 6:9]
                assert counts.sum() > 0
                np.testing.assert_allclose(counts / counts.sum(), abs(direction)**2, atol=TOL, rtol=0)
    levels = {}
    for level, windows in archives.items():
        material = []
        for window in windows:
            for cell in window["donors"]:
                port, _, stock = FACE.recovered(cell)
                material.append(([level, cell["cell"], port], abs(stock[0][3:])**2))
        stations = []
        for seed in SEEDS:
            parent_rng, read_rng = map(np.random.default_rng, np.random.SeedSequence([seed, int(level)]).spawn(2))
            arms = {}
            for label, matrices in effects.items():
                arms[label] = {}
                for name in ARMS:
                    prepared, admitted = read_parents(material, parent_rng)
                    radii = np.sqrt(np.log(2 * FAMILY / .01) / (2 * admitted)) + TOL
                    banks = []
                    line_hits = []
                    for parent, observed in enumerate(matrices):
                        emission = bank(read_rng, source, int(admitted[parent]))
                        counts = np.array([bank(read_rng, observed[name], int(n)) for n in emission[:, 1, 2]])
                        assert counts.sum() == emission[:, 1, 2].sum()
                        banks.append({"emission": emission.tolist(), "outcomes": counts.tolist()})
                        line_hits.append(counts[..., 6:9].reshape(-1, 3).sum(axis=0))
                    frequencies = np.array(line_hits) / admitted[:, None]
                    assert np.all(abs(frequencies - exact[label][name]["frequencies"]) < radii[:, None])
                    arms[label][name] = {"parent_records": prepared, "accepted_parent_starts": admitted.tolist(),
                                         "banks": banks, **comparison(frequencies, radii)}
            stations.append({"seed": seed, "arms": arms})
        levels[level] = stations
    assert len(levels) * len(SEEDS) * len(ARMS) * len(alternatives) * 9 <= FAMILY
    return {"usb_excerpt_sha256": sha256(usb).hexdigest(), "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
            "shots_per_parent_setting": SHOTS, "family": FAMILY, "ports": FACE.PORTS,
            "contact_words": FACE.WORDS, "recorded_routes_by_word": routes, "exact": exact, "levels": levels}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    data = held.encoded(result)
    destination = HERE / "records.json.gz"
    if args.write:
        with destination.open("xb") as archive:
            archive.write(gzip.compress(data, mtime=0))
    elif gzip.decompress(destination.read_bytes()) != data:
        raise SystemExit("Heralded parent records differ")
    for mode, arms in result["exact"].items():
        print(mode, {name: row["arrows"] for name, row in arms.items()})
    for level, stations in result["levels"].items():
        print(level, [station["arms"]["emitted"]["coherent"]["arrows"] for station in stations])


if __name__ == "__main__":
    main()
