"""Measure both spatial and charge-resolved polarization after a native mixed contact."""

import argparse
import gzip
import numpy as np
from pathlib import Path

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_04.retained_parity import (
    measure as parity,
)

HERE = Path(__file__).resolve().parent
STARTS = 2**20
SEEDS = (475019, 475033)
ARMS = ("native", "orbital_transfer", "stock_swap")


def dials(axis):
    spin = 1j * law.hat(axis)
    return ((spin @ spin - spin) / 2, np.eye(3) - spin @ spin, (spin @ spin + spin) / 2)


def settings(p, q):
    v, w = law.port_vectors()
    marked_frame = parity.symmetry.frame(w[p], w[q])
    clear_frame = parity.symmetry.frame(v[p], v[q])
    # The first frame vector is radial at the launch port.
    j = clear_frame @ marked_frame.T
    return marked_frame.T, j


def contact(pair, edge, axes, sewing, prepare):
    data = {arm: np.zeros((3, 4, 2, 4, 3, 3)) for arm in ARMS}
    source = pair.reshape(6, 6)
    raw = source[3:, :3]
    input_heads = dials(axes[0])
    launches = (
        [(i, head @ raw) for i, head in enumerate(input_heads)]
        if prepare
        else [(3, raw)]
    )
    for i, stock in launches:
        incident = np.zeros((6, 6), complex)
        incident[3:, :3] = stock
        for sign, h in enumerate((1, -1)):
            rot = sum(law.seam_kraus(edge, law.CONTRAST_RANGE[sign]))
            branch = rot @ ((incident + h * incident.T) / 2) @ rot.T
            orbital = rot[:3, :3] @ sewing @ rot[3:, 3:].conj().T
            for occupied in (0, 1):
                left = 1 - occupied
                right = occupied
                arr = branch[3 * left : 3 * left + 3, 3 * right : 3 * right + 3]
                forward = orbital.conj().T if left else orbital
                backwards = orbital.conj().T if right else orbital
                alt = forward @ arr.T @ backwards.T
                for k, axis in enumerate(axes):
                    heads = [
                        dials(np.real_if_close(rot[:3, :3] @ sewing @ axis)),
                        dials(np.real_if_close(rot[3:, 3:] @ axis)),
                    ]
                    for a in range(3):
                        for b in range(3):
                            P, Q = heads[left][a], heads[right][b]
                            native = np.linalg.norm(P @ arr @ Q.T) ** 2
                            transferred = np.linalg.norm(P @ alt @ Q.T) ** 2
                            label = 2 * left + right
                            data["native"][k, i, sign, label, a, b] += native
                            data["orbital_transfer"][k, i, sign, label, a, b] += (
                                native + transferred
                            ) / 2
                            data["stock_swap"][k, i, sign, 2 * right + left, b, a] += (
                                native
                            )
    for probs in data.values():
        np.testing.assert_allclose(probs.sum(axis=(1, 2, 3, 4, 5)), [1] * 3, atol=3e-12)
    return data


def acquire():
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    sources = {}
    for name, edge, pairs in parity.specimens():
        if name == "nine_orbital_standards":
            continue
        p = int(name.split("/")[-1])
        q = next(i for i in edge if i != p)
        axes, sewing = settings(p, q)
        rows = {}
        for prepare in (False, True):
            laws = contact(pairs[0], edge, axes, sewing, prepare)
            for arm, law_out in laws.items():
                for ax, table in enumerate(law_out):
                    pr = table.ravel()
                    rows[f"{arm}/{int(prepare)}/{ax}"] = [
                        rng.multinomial(STARTS, pr / pr.sum()).tolist() for rng in rngs
                    ]
        sources[name] = rows
    return {
        "seeds": SEEDS,
        "starts": STARTS,
        "shape": [4, 2, 4, 3, 3],
        "sources": sources,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    opts = parser.parse_args()
    raw = parity.source.encoded(acquire())
    target = HERE / "counts.json.gz"
    if opts.write:
        target.write_bytes(gzip.compress(raw, mtime=0))
    elif gzip.decompress(target.read_bytes()) != raw:
        raise ValueError("Charged and clear receivers changed")
    print(
        "Reproduced the two geographical readings, both charge flags and all source angular outcomes."
    )
