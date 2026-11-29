"""Issue a binary polarization challenge through one measured closed gateway."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path
import struct
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[6]))
from model.candidate_laws.mamenas_visser import candidate


def first_unlike():
    raw = gzip.decompress((HERE / "contacts.bin.gz").read_bytes())
    pos = 0
    for _ in range(4):
        size, edges = struct.unpack_from("<II", raw, pos)
        pos += 8
        if size == 81920:
            for left, right, bits in struct.iter_unpack(
                "<IIB", raw[pos : pos + 9 * edges]
            ):
                if bits in (1, 2):
                    return left, right, bits & 1, bits >> 1
        pos += 9 * edges
    raise ValueError("Registered challenge has no eligible gateway")


def acquire():
    left, right, a, b = first_unlike()
    eye = np.eye(6, dtype=complex)
    swap = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    minus = (np.eye(36) - swap) / 2
    arms = (eye[3 * a], (eye[3 * a] + 1j * eye[3 * a + 1]) / np.sqrt(2))
    receiver = eye[3 * b]
    rng = np.random.default_rng(2802791)
    n = 65536
    result = {}
    for name in ("native", "invariant_veto"):
        rows = []
        for sender in arms:
            joint = np.kron(sender, receiver)
            prob = candidate.probability(np.outer(joint, joint.conj()), minus)
            marks = rng.random(n) < prob
            if name == "invariant_veto":
                hits = []
                for state, sector in ((sender, a), (receiver, b)):
                    dim = eye[3 * sector : 3 * sector + 3]
                    ref = sum(np.kron(z, z) for z in dim) / np.sqrt(3)
                    q = abs(np.vdot(ref, np.kron(state, state))) ** 2
                    hits.append(rng.random(n) < q)
                marks &= ~(hits[0] & hits[1])
            rows.append({"plus": int(n - np.sum(marks)), "minus": int(np.sum(marks))})
        result[name] = rows
    return {
        "seed": 2802791,
        "trials_per_arm": n,
        "opaque_endpoints": [left, right],
        "heralds": [a, b],
        "arms": result,
        "design_sha256": hashlib.sha256(
            (HERE / "COMPARATOR.md").read_bytes()
        ).hexdigest(),
        "candidate_sha256": hashlib.sha256(
            Path(candidate.__file__).read_bytes()
        ).hexdigest(),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    opt = cli.parse_args()
    result = acquire()
    dest = HERE / "comparator.json"
    if opt.write and not dest.exists():
        dest.write_text(json.dumps(result, indent=2) + "\n")
    if result != json.loads(dest.read_bytes()):
        raise ValueError("Repeat of registered challenge differs")
    print(result["arms"])
