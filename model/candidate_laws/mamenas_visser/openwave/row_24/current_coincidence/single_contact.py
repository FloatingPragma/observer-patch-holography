"""Compare resolved native transfer with ordinary exchange at the operator level."""
import argparse
import gzip
import json
from hashlib import sha256

import numpy as np

from .formed_target import FORMATION, recovered, sphere
from .measure import HERE, I, SIGNS, SWAP, bank, law, references


def instruments():
    inputs = np.kron(I[:, :3], I[:, 3:])
    output = np.kron(I[:, 3:], I[:, :3])
    branches = []
    defects = []
    for sign in SIGNS:
        ops = law.seam_kraus((1, 5), np.sqrt(2) if sign < 0 else 0)
        native = []
        for k in law.pair_kraus(ops):
            actual = output.T @ k @ ((inputs + sign * SWAP @ inputs)/2)
            passive = output.T @ k @ SWAP @ inputs / 2
            defects.append(float(np.linalg.norm(actual - sign * passive)))
            native.append(actual)
        branches.append(native)
    assert max(defects) < 1e-12
    return branches, defects


def receivers():
    # Three populations and the real and imaginary coherence of every pair.
    yield np.eye(3)
    for a, b in ((0, 1), (1, 2), (0, 2)):
        for phase in (1, 1j):
            basis = np.eye(3, dtype=complex)
            basis[np.ix_([a, b], [a, b])] = np.array([[1, 1], [phase, -phase]])/np.sqrt(2)
            yield basis


def run():
    ops, defects = instruments()
    archive = (sphere.HERE/'formation.json.gz').read_bytes()
    assert sha256(archive).hexdigest() == FORMATION
    modes = references()[0][0][0][:3]
    shots = 2**17
    rows = []
    for level, region in json.loads(gzip.decompress(archive))['levels'].items():
        for cell in region['cells']:
            if sum(sphere.clock.rest.sphere.first_word(cell)) != 1:
                continue
            port, _, stocks = recovered(cell)
            mark = stocks[0][3:]
            laws = []
            for neutral in (modes[:, 1], modes[:, 2]):
                readings = []
                for basis in receivers():
                    lines = np.zeros((2, 3))
                    for i, branch in enumerate(ops):
                        for k in branch:
                            pair = (k @ np.kron(neutral, mark)).reshape(3, 3)
                            lines[i] += (abs(basis.conj().T @ pair)**2).sum(axis=1)
                    np.testing.assert_allclose(lines.sum(axis=1), [.25, .25], atol=1e-12)
                    readings.append(np.r_[.5, lines.ravel()])
                laws.append(readings)
            np.testing.assert_allclose(*laws, atol=1e-12, rtol=0)
            rows.append((level, cell['cell'], port, laws))
    assert len(rows) == 18
    stations = []
    for seed in (241181, 241183):
        rng = np.random.default_rng(seed)
        stations.append([dict(origin=[level, address, port], counts=[
            [bank(rng, p, shots).tolist() for p in bases] for bases in laws])
            for level, address, port, laws in rows])
    return dict(shots=shots, seeds=[241181, 241183], max_operator_defect=max(defects),
                formation=FORMATION, stations=stations)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    data = json.dumps(run(), separators=(',', ':'), allow_nan=False) + '\n'
    path = HERE/'single_contact_counts.json'
    if args.write:
        path.write_text(data)
    elif data != path.read_text():
        raise SystemExit('Single-contact records differ')
