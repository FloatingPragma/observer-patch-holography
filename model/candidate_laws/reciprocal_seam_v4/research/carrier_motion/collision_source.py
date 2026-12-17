"""Fresh v4 trials on two independent paths and a four-holder receiver.

No location or polarity is measured between release and the final four
presence bits. A tap is a choice of a wire, independent of the inputs.
"""

import json
from itertools import product

import numpy as np

from ...dynamics import Sector
from . import arrival_source, collision_paths, colour_aperture, kinematic_source
from .registration import HERE, digest

FILE = HERE / "collision_source.json"
# One trial family at each end per pair of settings. Record the frequencies
# calculated by the finite law, rounded to a fixed decimal grid.
GRID = 10**12
# Four bits, left to right, in the order of the receiving path.
MASKS = tuple(i for i in range(16) if i.bit_count() <= 2)
PILOTS = ("F5", "E5", "F3", "D3", "F3i")
STOPS = (3, 7)


def sector(path, priority, letters):
    edges = [(path[i], path[i + 1]) for i in np.argsort(priority)]
    return Sector(edges, dict(zip(path, letters, strict=True)), [0] * len(edges))


def response(path, priority, n):
    """Map two incoming amplitudes to each possible terminal word.

    Label 1 is background. 2 and 3 are the private answers. They have
    the same electric price. No coherence is discarded within a word.
    """
    block = np.zeros((len(MASKS), 3**4, 3, 3), complex)
    for a, b in product(range(3), repeat=2):
        s = sector(path, priority, [1 + a, 1, 1, 1 + b])
        assert not np.any(s.fluxes)
        for w, amp in zip(s.words, s.evolve(n), strict=True):
            labels = [w[s.owners.index(owner)] - 1 for owner in path]
            k = sum(2 ** (3 - j) for j, x in enumerate(labels) if x)
            word = sum(3**j * x for j, x in enumerate(labels))
            block[MASKS.index(k), word, a, b] = amp
    u = block.reshape(-1, 9)
    assert abs(u.conj().T @ u - np.eye(9)).max() < 1e-12
    return np.einsum("kwab,kwcd->kabcd", block, block.conj())


def taps(group, stops=STOPS):
    """Marginal at a random output wire, including the unmarked answer.

    The other six wires end outside the receiver. At a marked tap all
    six are unmarked. At an unmarked tap exactly one is marked. Hence
    neither location interference at the tap nor a phase between the two
    private answers can be replaced by a classical colour lottery.
    """
    path, ranks = group
    plant = sector(path, ranks, [1] * 7)
    terms = [arrival_source.at_source(plant, site, max(stops), path) for site in (4, 0)]
    out = {}

    def terminal(waves, stop, sites):
        t = np.zeros((3, 3), complex)
        for w, p in waves:
            selected = w[stop, list(sites)]
            t[1:, 1:] += p * selected.T @ selected.conj() / len(sites)
            for i in sites:
                t[0, 0] += (
                    p * np.sum(abs(np.delete(w[stop], i, axis=0)) ** 2) / len(sites)
                )
        assert abs(t.trace() - 1) < 1e-12
        return t

    # Pilots are themselves outputs of the ordinary coherent EF launch.
    for key in PILOTS:
        phase = 1j if key.endswith("i") else 1
        waves, weights = arrival_source.mixture(terms[0], (0.5, 1, phase))
        refs = list(zip(waves, weights, strict=True))
        out[key] = terminal(refs, int(key[1]), ["ABCDEFG".index(key[0])])
    for i, case in enumerate(kinematic_source.CASES):
        copies = []
        for launch, setting in zip(terms, case, strict=True):
            waves, prob = kinematic_source.branches(launch, setting)
            copies.extend(zip(waves, prob / 2, strict=True))
        for stop in stops:
            out[f"{i}.{stop}"] = terminal(copies, stop, (3, 5))
    return out


def readings(effect, left, right):
    joint = np.einsum("kabcd,iac,jbd->ijk", effect, left, right, optimize=True)
    assert abs(joint.imag).max() < 1e-12
    prob = joint.real
    assert abs(prob.sum(axis=2) - 1).max() < 1e-12 and prob.min() > -1e-13
    return np.rint(prob * GRID).astype(np.int64)


def accepted(path, theta):
    # A separate two-holder experiment at either end. Between the
    # two free half exchanges book one turn on the input, then remove
    # its half angle on the transmitted output. No intermediate read.
    gate = np.zeros((2, 2), complex)
    for letter in (2, 3):
        s = sector(path, [1], [letter, 1])
        first = s.evolve(1)
        a = s.owners.index(path[0])
        indices = [
            next(i for i, w in enumerate(s.words) if w[a] == t) for t in (letter, 1)
        ]
        gate[:, letter - 2] = first[indices]
    assert abs(gate[:, 0] - gate[:, 1]).max() < 1e-12
    stay, go = gate[:, 0]
    between = colour_aperture.turn(0, theta)
    final = colour_aperture.turn(0, -theta / 2)
    return final @ (go * stay * between + stay * go * np.eye(2))


def transmit(inputs, matrix):
    out = np.zeros_like(inputs)
    out[:, 1:, 1:] = matrix @ inputs[:, 1:, 1:] @ matrix.conj().T
    out[:, 0, 0] = 1 - np.trace(out[:, 1:, 1:], axis1=1, axis2=2)
    assert out[:, 0, 0].real.min() >= 0
    return out


def run():
    paths = collision_paths.read()
    arms = [taps(group) for group in paths["arms"]]
    assert list(arms[0]) == list(arms[1])
    names = list(arms[0])
    left, right = (np.stack(list(a.values())) for a in arms)
    rows = []
    pulse = np.eye(3, dtype=complex)
    pulse[1:, 1:] = colour_aperture.turn(0, np.pi)
    for path, ranks, n in paths["receivers"]:
        bookings = collision_paths.routing(paths, path)
        effect = response(path, ranks, n)
        data = readings(effect, left, right)
        # An unannounced half turn at the second tap, invisible to all
        # arrival-only records there. Keep the first tap unchanged.
        control = readings(effect, left, pulse @ right @ pulse.conj().T)
        # For the control retain only matching settings on the two arms.
        same = np.arange(len(left))
        rows.append(
            {
                "receivers": path,
                "writes": n,
                "booked_exchanges": bookings,
                "joint": data.tolist(),
                "turned_second": control[same, same].tolist(),
            }
        )
    # The second receiver repeats the comparison with a different
    # aperture, on fresh copies. Neither pulse angle enters the reader.
    path, ranks, n = paths["receivers"][1]
    angle = 2 * np.pi / 3
    la = accepted(path[:2], angle)
    ra = accepted(path[2:][::-1], angle)
    changed = readings(
        response(path, ranks, n), transmit(left, la), transmit(right, ra)
    )
    return {
        "manifest_sha256": paths["manifest_sha256"],
        "apparatus_sha256": digest(collision_paths.FILE),
        "launches_sha256": digest(HERE / "kinematic_source.json"),
        "settings": names,
        "grid": GRID,
        "masks": list(MASKS),
        "trials": rows,
        "filtered": {
            "receivers": path,
            "booked_exchanges": collision_paths.routing(paths, path, True),
            "writes_after_filter": n,
            "joint": changed.tolist(),
        },
    }


if __name__ == "__main__":
    print(json.dumps(run(), separators=(",", ":")))
