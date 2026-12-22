"""Test a conserved material unit under a retained SWAP, an address record and a competing service."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_04.number_closure import (
    measure as symmetry,
)
from model.candidate_laws.mamenas_visser.openwave.row_04.sphere_coincidence import (
    measure as source,
)

HERE = Path(__file__).resolve().parent
SEEDS = (474709, 474719)
STARTS = 2**20
METHODS = ("separate", "retained", "record_address", "erase_read", "erase_correct")
SERVICES = ("native", "common", "seam", "environment")
PARITY = [(symmetry.EYE + h * symmetry.SWAP) / 2 for h in (1, -1)]
MARK = np.kron(law.SECTORS[1], np.eye(6)).real
ADDRESS = [symmetry.EYE - MARK, MARK]
Z = ADDRESS[0] - ADDRESS[1]
SECTOR = np.array([2 * (a // 3) + b // 3 for a in range(6) for b in range(6)])
R = symmetry.P[1] @ PARITY[1]
Q = symmetry.P[2] @ PARITY[1]


def sector_probs(vector):
    """Four actual sharp-sector outcomes on a possibly subnormalized pair."""
    return np.bincount(SECTOR, np.abs(vector) ** 2, minlength=4)


def environment_effects(vector):
    """A covariance-preserving CPTP reset restricted to the alternating mixed sector."""
    stored = R @ vector
    out = sector_probs(vector - stored)
    out[3] += np.vdot(stored, stored).real
    return out


def pointer(v, mode):
    if mode in ("retained", "separate"):
        return [(2, v)]
    if mode == "record_address":
        return [(i, proj @ v) for i, proj in enumerate(ADDRESS)]
    minus = Z @ v
    if mode == "erase_correct":
        minus = Z @ minus
    return [(0, v / np.sqrt(2)), (1, minus / np.sqrt(2))]


def outcome(pair, rotation, gate, service, mode):
    """The original sign, optional address/phase record and terminal material sectors."""
    probs = np.zeros((2, 3, 4))
    for h, proj in enumerate(PARITY):
        v = proj @ pair
        if mode == "separate":
            v = np.linalg.norm(v) * pair
        if h:
            v = rotation @ v
        for label, branch in pointer(v, mode):
            if h and service == "environment":
                bins = environment_effects(branch)
            elif h and gate is not None:
                bins = sector_probs(gate @ branch)
            else:
                bins = sector_probs(branch)
            probs[h, label] += bins
    np.testing.assert_allclose(probs.sum(), 1, rtol=0, atol=4e-12)
    return probs


def readers():
    """Two independent two-head optical panels on the same sharp material."""
    for pair in source.MATCH:
        for edge in (pair, pair[::-1]):
            np.testing.assert_allclose(
                source.spectrum(edge)["native"], [0, 1], rtol=0, atol=3e-13
            )
    matrix = np.zeros((4, 81))
    for bits in range(4):
        stock = divmod(bits, 2) * 2
        for outcomes in np.ndindex(3, 3, 3, 3):
            prob = np.prod(
                [
                    1 - source.READY if val == 2 else source.READY * (val == bit)
                    for val, bit in zip(outcomes, stock, strict=True)
                ]
            )
            matrix[bits, np.ravel_multi_index(outcomes, (3,) * 4)] = prob
    np.testing.assert_allclose(matrix.sum(axis=1), 1)
    return matrix


def specimens():
    archive = json.loads(
        gzip.decompress((source.HERE / "formation.json.gz").read_bytes())
    )
    for level, region in archive["levels"].items():
        for c in region["cells"]:
            sectors = source.clock.rest.sphere.first_word(c)
            if sum(sectors) == 1:
                ports = [sectors.index(1)]
            elif level == "13" and c["cell"] == 0:
                ports = [1, 2, 4, 10]
            else:
                continue
            tape = source.clock.rest.sphere.steps(c)
            for a in ports:
                b = min(
                    b
                    for edge in law.LABELLING
                    if a in edge
                    for b in edge
                    if a != b and sectors[b] == 0
                )
                donor = source.clock.rest.material(tape, a, 1, np.sqrt(2))[0][:, 0]
                host = source.clock.rest.material(tape, b, 0, np.sqrt(2))[0][:, 0]
                v = np.kron(np.r_[[0] * 3, donor], np.r_[host, [0] * 3])
                yield f"{level}/{c['cell']}/{a}", tuple(sorted((a, b))), [v]
    edge = symmetry.ORDERS[0]
    yield (
        "nine_orbital_standards",
        edge,
        [symmetry.EYE[:, 6 * a + b] for a in range(3, 6) for b in range(3)],
    )


def group_checks(rotations, common, seam):
    """Check the exact hypotheses in the wired finite matrices, including the reset effect."""
    np.testing.assert_allclose(R @ R, R)
    np.testing.assert_allclose(Q @ Q, Q)
    np.testing.assert_allclose(R @ Q, 0)
    np.testing.assert_allclose([np.trace(R), np.trace(Q)], [9, 3])
    np.testing.assert_allclose((symmetry.EYE - R) @ R, 0)
    np.testing.assert_allclose(
        (symmetry.EYE - symmetry.P[1]) @ common @ R, 0, atol=3e-13
    )
    for rotation in rotations:
        u = symmetry.pair_rotation(rotation)
        for proj in (R, Q):
            np.testing.assert_allclose(u @ proj @ u.T, proj, atol=3e-13)
    # A unitary intertwining only the seam stabilizer may leak on the alternating input.
    for gate in seam.values():
        np.testing.assert_allclose(np.linalg.norm(Q @ gate @ R) ** 2, 3, atol=3e-12)
    # Directly implement every environmental Kraus vector, including coherent spectators.
    vr = np.linalg.eigh(R)[1][:, -9:]
    vq = np.linalg.eigh(Q)[1][:, -3:]
    ks = [symmetry.EYE - R, *(np.outer(b, a) / np.sqrt(3) for a in vr.T for b in vq.T)]
    np.testing.assert_allclose(sum(k.T @ k for k in ks), symmetry.EYE, atol=3e-13)
    for probe in (np.arange(36) + 1j * np.arange(36)[::-1], vr[:, 0], vq[:, -1]):
        np.testing.assert_allclose(
            sum(sector_probs(k @ probe) for k in ks),
            environment_effects(probe),
            atol=3e-11,
        )


def acquire():
    rotations = symmetry.rotations()
    common = symmetry.conversion(rotations)
    seam, _ = symmetry.seam_conversions(rotations)
    group_checks(rotations, common, seam)
    optical = readers()
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    subjects = {}
    for name, edge, stock in specimens():
        one = sum(law.seam_kraus(edge, np.sqrt(2)))
        turn = np.kron(one, one)
        records = {}
        for service, gate in zip(
            SERVICES, [None, common, seam[edge], None], strict=True
        ):
            by_mode = {}
            for mode in METHODS:
                intermediate = np.mean(
                    [outcome(v, turn, gate, service, mode) for v in stock], axis=0
                )
                by_mode[mode] = intermediate
                p = (intermediate @ optical).ravel()
                p = np.maximum(0, p) / p.sum()
                draws = [rng.multinomial(STARTS, p).tolist() for rng in rngs]
                if mode == "erase_read":
                    phase = (2 * intermediate[1]).sum(axis=-1)
                    np.testing.assert_allclose(phase, [0.5, 0.5, 0], atol=4e-13)
                records[f"{service}/{mode}"] = {
                    "negative_double": float(2 * intermediate[1, :, 3].sum()),
                    "negative_bins": (2 * intermediate[1]).round(13).tolist(),
                    "draws": draws,
                }
            np.testing.assert_allclose(
                by_mode["erase_read"].sum(axis=1),
                by_mode["record_address"].sum(axis=1),
                atol=2e-12,
            )
            np.testing.assert_allclose(
                by_mode["erase_correct"].sum(axis=1),
                by_mode["retained"].sum(axis=1),
                atol=2e-12,
            )
        subjects[name] = {"edge": list(edge), "banks": records}
    return {
        "seeds": SEEDS,
        "starts": STARTS,
        "ready": source.READY,
        "shape": [2, 3, 3, 3, 3, 3],
        "subjects": subjects,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    settings = parser.parse_args()
    raw = source.encoded(acquire())
    path = HERE / "counts.json.gz"
    if settings.write:
        path.write_bytes(gzip.compress(raw, mtime=0))
    elif gzip.decompress(path.read_bytes()) != raw:
        raise ValueError("Retained parity count banks changed")
    print(
        "Reproduced all retained and sacrificial sign, pointer and two-station optical records."
    )


if __name__ == "__main__":
    main()
