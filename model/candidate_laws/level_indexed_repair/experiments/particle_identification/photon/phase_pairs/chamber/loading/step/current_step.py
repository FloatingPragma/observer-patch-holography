"""Read the unmasked cut population on the same direct loads as the work meter."""

import argparse
import gzip
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import diags

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from acquire_step import (  # noqa: E402
    G,
    capture,
    original,
    original_radial,
    preparations,
    propagate,
)
from check import TAU  # noqa: E402


def run():
    radii, diagonal, hop = original_radial()
    links = np.full(len(radii) - 1, hop)
    matrix = diags([links, diagonal, links], [-1, 0, 1], format="csr")
    commission = original()["books"]
    cases = {}
    for name, bins in preparations():
        state = np.zeros(len(radii), dtype=complex)
        for index, amplitude in bins.items():
            state[index] = amplitude
        # Conjugate controls measure the other sign of time with the real generator.
        pair = np.column_stack((state, state.conj()))
        populations = []
        for delay in (TAU, TAU / 2):
            evolved = propagate(matrix, pair, delay)
            populations.extend(np.sum(abs(evolved[32:]) ** 2, axis=0))
        scaled = np.asarray(populations) * G
        # All collected preparations stay away from converter ties.
        codes = np.rint(scaled)
        assert np.min(0.5 - abs(codes - scaled)) > 1e-8, (name, scaled)
        cases[name] = capture(202, codes.astype(int).tolist(), commission)
    return json.dumps(cases, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    raw = run()
    target = HERE / "current.json.gz"
    if args.record:
        with target.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("Ten unmasked spatial controls reacquired on the native carrier.")
