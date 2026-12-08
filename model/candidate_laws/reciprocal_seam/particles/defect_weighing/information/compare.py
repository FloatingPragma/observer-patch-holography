"""Search registered orientation pairs for information invisible to energy spectroscopy."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
RECEIPT = HERE.parent / "groups" / "readings.json"


def compare_face(face):
    words = sorted(face["energies"])
    energies = face["energies"]
    contact = np.diag([float(Fraction(energies[w]["contact"])) for w in words])
    field = np.diag([float(Fraction(energies[w]["field"])) for w in words])
    assert face["coherent_block"]["checked_material_matrix_entries"] == len(words) ** 2
    assert face["coherent_block"]["offdiagonal_per_allowed_birth_flip"] == "-1/2"
    swaps = []
    for a, b in combinations(range(len(words)), 2):
        changes = sum(x != y for x, y in zip(words[a], words[b], strict=True))
        if changes == 1:
            contact[a, b] = contact[b, a] = -0.5
            swaps.append((a, b))
    eigenbases = [np.linalg.eigh(m)[1] for m in (contact, field)]
    count = readouts = 0
    for a, b in combinations(range(len(words)), 2):
        basis = np.eye(len(words))[[a, b]]
        positive = (basis[0] + 1j * basis[1]) / np.sqrt(2)
        negative = positive.conj()
        for eigenbasis in eigenbases:
            mixture = ((basis @ eigenbasis) ** 2).mean(axis=0)
            for source in (positive, negative):
                np.testing.assert_allclose(
                    abs(source @ eigenbasis) ** 2, mixture, atol=1e-13, rtol=0
                )
        count += 1
        if (a, b) in swaps:
            # Half strength in action, calibrated by sharp input giving 50:50.
            exchange = np.array([[0, 1], [1, 0]])
            pulse = (np.eye(2) + 1j * exchange) / np.sqrt(2)
            probs = np.array(
                [abs((pulse @ z[[a, b]])[0]) ** 2 for z in (positive, negative)]
            )
            np.testing.assert_allclose(probs, [0, 1], atol=1e-13)
            np.testing.assert_allclose(abs(pulse[0]) ** 2, [0.5, 0.5], atol=1e-13)
            readouts += 1
    return dict(
        face=face["face_id"],
        run=face["run"],
        manifest_sha256=face["manifest_sha256"],
        pairs_with_identical_energy_spectra=count,
        single_exchange_bit_readers=readouts,
        endpoint_probability_positive_negative_blank=[0, 1, 0.5],
    )


def run():
    raw = RECEIPT.read_bytes()
    cuts = [compare_face(face) for face in json.loads(raw)["cuts"]]
    assert len(cuts) == 3 and all(c["single_exchange_bit_readers"] == 12 for c in cuts)
    return dict(
        group_receipt_sha256=sha256(raw).hexdigest(),
        cuts=cuts,
        energy_information_bits=0,
        active_endpoint_information_bits=1,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run()
    path = HERE / "result.json"
    if args.verify:
        assert json.loads(path.read_bytes()) == result
    else:
        path.write_text(json.dumps(result, indent=2) + "\n")
    for cut in result["cuts"]:
        print(
            cut["run"],
            cut["pairs_with_identical_energy_spectra"],
            cut["single_exchange_bit_readers"],
        )
