"""Exercise the existing bounded Level 202 chamber and its signed-work receiver."""

import argparse
import gzip
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import diags

HERE = Path(__file__).resolve().parent
ENERGY = HERE.parents[4] / "energy_closure"
sys.path.insert(0, str(ENERGY))
from acquire import (  # noqa: E402
    G,
    T,
    TAU,
    capture,
    columns,
    original,
    original_radial,
    propagate,
)

CASES = ("bin30", "bin31", "bin32", "bin33", "left-spill", "right-spill")
CUTS = (31, 32, 33)


def run():
    radii, diag, hopping = original_radial()
    links = np.full(len(radii) - 1, hopping)
    matrix = diags([links, diag, links], [-1, 0, 1], format="csr")
    commission = original()["books"]
    books = {}
    for name in CASES:
        psi = np.zeros(len(radii), dtype=complex)
        if name.startswith("bin"):
            psi[int(name[3:])] = 1
        elif name == "left-spill":
            psi[30:32] = [np.sqrt(0.1), 1j * np.sqrt(0.9)]
        else:
            psi[32:34] = [np.sqrt(0.9), 1j * np.sqrt(0.1)]
        assert abs(np.vdot(psi, psi) - 1) < 2e-15
        samples = []
        for time in (0, TAU / 2):
            state = propagate(matrix, psi, time)
            samples.extend(float(np.sum(abs(state[cut:]) ** 2)) for cut in CUTS)
        kicks = columns(psi, radii, [8, -8])
        for state in kicks.T:
            for time in (T, T / 2):
                samples.append(
                    -float(np.vdot(state, propagate(matrix, state, time)).imag)
                )
        codes = np.rint(G * np.array(samples)).astype(int)
        assert max(abs(codes)) <= G
        books[name] = capture(202, codes.tolist(), commission)
    return json.dumps(books, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    target = HERE / "books.json.gz"
    raw = run()
    if args.record:
        with target.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("All six native loading and work exposures reproduced.")
