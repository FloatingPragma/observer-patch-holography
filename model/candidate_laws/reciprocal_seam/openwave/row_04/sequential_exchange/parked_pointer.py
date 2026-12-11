"""Read exchange parity with a parked clock and a retained energy-store record."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import sympy as sp

from ....electric import DOUBLE, VACANT
from .router import dressed_sector, require


REFERENCE_HASH = "10edd5db202cf03148778cd69f9acc1fd1e89f46e2586833469fafc4a3e2ec79"


def replay(reference=None):
    # The Row 2 dilation specifies the *joint* amplitudes in the parked clock and
    # energy store. Separate Z outcome probabilities would leave their relative
    # phase unknown. Check all four amplitude blocks before rotating the reader.
    words, (_, middle, _), _ = dressed_sector(VACANT, DOUBLE)
    swap = middle[1:3, 1:3]
    eye = sp.eye(2)
    x = sp.Matrix([[0, 1], [1, 0]])
    interaction = sp.kronecker_product(x, swap)
    active = eye.col_join(sp.zeros(2))
    exposed = -interaction * active
    odd = (eye - swap) / 2
    even = (eye + swap) / 2
    effects = sp.zeros(2)
    maps = []
    for store in (1, -1):
        parked = (sp.eye(4) + store * interaction) * exposed / 2
        clock0, clock1 = parked[:2, :], parked[2:, :]
        require(clock0 == -store * eye / 2 and clock1 == -swap / 2, "Parked clock blocks differ")
        for clock_sign in (1, -1):
            k = (clock0 + clock_sign * clock1) / sp.sqrt(2)
            projector = even if store * clock_sign == 1 else odd
            require(sp.simplify(k + store * projector / sp.sqrt(2)) == sp.zeros(2),
                    "Pointer record disagrees with selective exchange parity")
            effects += k.H * k
        maps.extend([clock0, clock1])
    require(sp.simplify(effects) == eye, "A store or parked-clock outcome is missing")
    # If the environment copies the parked clock in Z first, the two store/X
    # pointers have identical marginals and parity disappears from their product.
    for i in (0, 2):
        leaked = (maps[i].H * maps[i] + maps[i+1].H * maps[i+1]) / 2
        require(leaked == eye / 4, "Unread Z copy failed to erase interference")

    if reference is not None:
        data = reference.read_bytes()
        require(sha256(data).hexdigest() == REFERENCE_HASH, "Unexpected Row 2 parking receipt")
        panel = json.loads(data)["complete_gate_checks"][0]
        require(sp.Matrix(panel["gate_matrix"]) == swap, "Reference uses a different involution")
        for item, k, (store, clock) in zip(panel["complete_kraus_law"], maps,
                                          ((1, 0), (1, 1), (-1, 0), (-1, 1)), strict=True):
            require(sp.Matrix(item["kraus_matrix"]) == k and item["off_clock"] == clock
                    and item["stored_energy_over_g"] == 1 + store, "Reference output differs")

    # On the actual opening only the middle link differs between A-down and
    # B-down. If its relative readings are used as absolute fields in the Row 2
    # quadratic assignment, this produces a splitting and forbids a bare
    # energy-preserving swap. No energy ledger is inferred from relative flux.
    field_prices = [sp.Rational(sum(f*f for f in flux), 18) for _, flux in words[1:3]]
    field = sp.diag(*field_prices)
    require(field * swap != swap * field, "Unequal diagonal energy passed the commutator test")
    return {
        "reference_receipt_sha256": REFERENCE_HASH,
        "complete_coherent_parking_readout": "two store signs times two parked-clock X signs",
        "parity": "product of recorded signs; each raw record has half the corresponding parity weight",
        "parked_clock_Z_leaked_first": "each of the four sign pairs has probability 1/4 for every input",
        "zero_baseline_quadratic_field_prices_on_A_down_B_down": list(map(str, field_prices)),
        "energy_scope": "The complete data Hamiltonian must commute with the dressed exchange. "
                        "A fresh coherent token, parking isometry and an X reader on the degenerate "
                        "off clock are apparatus premises.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, help="Row 2 clock_parking/parking.json")
    print(json.dumps(replay(parser.parse_args().reference), indent=2))
