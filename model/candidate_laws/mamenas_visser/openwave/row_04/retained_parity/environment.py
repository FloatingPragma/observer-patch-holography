"""Read the auxiliary representation that permits a reversible two-mark conversion."""

import argparse
import gzip

import numpy as np

from . import measure as m


SEEDS = (474769, 474779)
STARTS = 2**20
ID9 = np.eye(9)
SWAP = ID9.reshape(3, 3, 9).transpose(1, 0, 2).reshape(9, 9)
SINGLET = np.eye(3).reshape(9, 1) / np.sqrt(3)


def geometry():
    """Explicit carrier for the proper rotations, including the two clear apparatus stocks."""
    alt = []
    for a, b in ((1, 2), (2, 0), (0, 1)):
        alt.append((ID9[:, 3 * a + b] - ID9[:, 3 * b + a]) / np.sqrt(2))
    aux_three = np.stack(alt, axis=1)
    aux_five = m.symmetry.traceless_symmetric()
    main_three = m.symmetry.EYE[:, m.SECTOR == 3] @ aux_three
    mix = np.stack(
        [
            (m.symmetry.EYE[:, 6 * (3 + i) + j] - m.symmetry.EYE[:, 6 * j + 3 + i])
            / np.sqrt(2)
            for i in range(3)
            for j in range(3)
        ],
        axis=1,
    )
    start = np.kron(mix, SINGLET)
    rotations = m.symmetry.rotations()
    records = []
    average = np.zeros((15, 9))
    seed = np.random.default_rng(474761).normal(size=(15, 9))
    for first, second in rotations:
        input_rep = np.kron(second, first)
        apparatus = np.kron(first, first)
        fifth = aux_five.T @ apparatus @ aux_five
        target_rep = np.kron(second, fifth)
        average += target_rep @ seed @ input_rep.T / len(rotations)
        records.append(
            (np.kron(m.symmetry.pair_rotation((first, second)), apparatus), input_rep)
        )
    left, values, right = np.linalg.svd(average, full_matrices=False)
    assert min(values) > 1e-4
    isometry = left @ right
    targets = {
        "three": np.kron(main_three, aux_three),
        "five": np.kron(main_three, aux_five) @ isometry,
    }
    gates = {}
    for name, target in targets.items():
        np.testing.assert_allclose(start.T @ target, 0, atol=3e-13)
        np.testing.assert_allclose(target.T @ target, ID9, atol=3e-13)
        a = target @ start.T
        gate = np.eye(324) - a.T @ a - a @ a.T + a - a.T
        np.testing.assert_allclose(gate.T @ gate, np.eye(324), atol=3e-13)
        np.testing.assert_allclose(gate @ start, target, atol=3e-13)
        main_swap = np.kron(m.symmetry.SWAP, ID9)
        np.testing.assert_allclose(gate @ main_swap, main_swap @ gate, atol=3e-13)
        for joint, inp in records:
            np.testing.assert_allclose(joint @ start, start @ inp, atol=3e-13)
            np.testing.assert_allclose(joint @ target, target @ inp, atol=3e-13)
        gates[name] = gate
    projectors = [SINGLET @ SINGLET.T, aux_three @ aux_three.T, aux_five @ aux_five.T]
    np.testing.assert_allclose(sum(projectors), ID9, atol=3e-13)
    # Returning each character as an actual measurable joint SWAP/singlet outcome.
    np.testing.assert_allclose(
        SWAP, projectors[0] - projectors[1] + projectors[2], atol=4e-13
    )
    return gates, projectors


def joint_read(pair, edge, gate, projectors):
    turn = sum(m.law.seam_kraus(edge, np.sqrt(2)))
    answer = np.zeros((2, 4, 2, 2))
    for sign, proj in enumerate(m.PARITY):
        v = proj @ pair
        if sign:
            v = np.kron(turn, turn) @ v
        launch = np.kron(v, SINGLET.ravel())
        full = gate @ launch if sign and gate is not None else launch
        x = full.reshape(36, 9)
        for j, (minus, singlet) in enumerate(((0, 1), (1, 0), (0, 0))):
            outgoing = x @ projectors[j]
            for label in range(4):
                answer[sign, label, minus, singlet] = (
                    np.linalg.norm(outgoing[m.SECTOR == label]) ** 2
                )
    np.testing.assert_allclose(answer.sum(), 1, atol=3e-12)
    return answer


def acquire():
    gates, projectors = geometry()
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    subjects = {}
    for name, edge, v in m.specimens():
        if name == "nine_orbital_standards":
            continue
        trials = {}
        for arm, gate in {"native": None, **gates}.items():
            prob = joint_read(v[0], edge, gate, projectors).ravel()
            trials[arm] = [
                rng.multinomial(STARTS, prob / prob.sum()).tolist() for rng in rngs
            ]
        subjects[name] = trials
    return {
        "seeds": SEEDS,
        "starts": STARTS,
        "shape": [2, 4, 2, 2],
        "sources": subjects,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    opts = parser.parse_args()
    raw = m.source.encoded(acquire())
    dest = m.HERE / "environment_counts.json.gz"
    if opts.write:
        dest.write_bytes(gzip.compress(raw, mtime=0))
    elif raw != gzip.decompress(dest.read_bytes()):
        raise ValueError("Auxiliary sector and material records changed")
    print(
        "Reproduced material and auxiliary SWAP and singlet records on all 22 sources."
    )
