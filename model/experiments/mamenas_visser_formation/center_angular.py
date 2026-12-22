"""Read the quadrupole of the archived center's paired polarization records."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser.candidate import port_vectors

from .center_clock import REFERENCE


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "center_angular.json"
PORTS = 12
DENOMINATOR = 5 * PORTS**2


def readout():
    clock = json.loads((HERE / "center_clock.json").read_text())
    digest = hashlib.sha256(REFERENCE.read_bytes()).hexdigest()
    if digest != clock["independent_reference_sha256"]:
        raise ValueError("The trajectory differs from the verified center pilot overlap")

    with np.load(REFERENCE, allow_pickle=False) as archive:
        row = list(map(int, archive["owners"])).index(int(clock["owner"]))
        words = archive["click_words"][:, row]
        bits = ((words[:, :, None] >> np.arange(PORTS)) & 1).astype(np.int64)
    if bits.size != clock["reader_bits_replayed"]:
        raise ValueError("The trajectory has a different number of center reads")

    vectors, _ = port_vectors()
    cos_squared = (vectors @ vectors.T / (vectors[0] @ vectors[0])) ** 2
    # Five times the degree-two Legendre kernel on the native directions.
    kernel = np.where(cos_squared > 0.5, 5, -1)
    np.testing.assert_allclose(kernel, 5 * (3 * cos_squared - 1) / 2, atol=1e-12)
    # The kernel divided by 12 is an exact rank-five projector.
    np.testing.assert_array_equal(kernel @ kernel, PORTS * kernel)
    np.testing.assert_array_equal(kernel.sum(axis=1), np.zeros(PORTS, dtype=int))
    assert np.trace(kernel) == 5 * PORTS

    paired = np.einsum("si,ij,sj->s", bits[:, 0], kernel, bits[:, 1])
    return {
        "owner": clock["owner"],
        "verified_center_array_sha256": clock["source_array_hashes"]["click_words"],
        "trajectory_sha256": digest,
        "direction_frame": "golden native port vectors",
        "quantity": "paired detector cross-power with the degree-two Legendre kernel",
        "denominator": DENOMINATOR,
        "sweeps": list(range(1, len(words) + 1)),
        "clock_reference_visits": clock["clock_port_reference_visits_by_sweep"],
        "reader_click_words": words.astype(int).tolist(),
        "cross_power_numerator": paired.tolist(),
    }


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result = readout()
    if args.write:
        RECEIPT.write_text(json.dumps(result, indent=2) + "\n")
    elif result != json.loads(RECEIPT.read_text()):
        raise ValueError("The archived angular comparison changed")
    paired = result["cross_power_numerator"]
    print(f"Verified {len(paired)} paired angular reads. First numerator {paired[0]}.")


if __name__ == "__main__":
    main()
