"""Test an observer-compatible protected family label on the archived singleton orbitals."""

from collections import Counter
from functools import cache
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import singleton_roles as roles
from . import spectator_work_meter as work


RESULT = Path(__file__).with_name("singleton-identity-test.json")
TOLERANCE = 1e-10
IDENTITY = np.eye(3)


def commutant(rays):
    """Each block maps an arbitrary complex 3x3 operator to its commutator."""
    projectors = np.einsum("ni,nj->nij", rays, rays)
    blocks = [np.kron(P, IDENTITY) - np.kron(IDENTITY, P) for P in projectors]
    singular = np.linalg.svd(np.concatenate(blocks), compute_uv=False)
    return int((singular <= TOLERANCE).sum()), singular


@cache
def count_rays(ports):
    """Incoming directions that give a certain native terminal no-click at each posted count."""
    return np.array([roles.sim.rotation(*ports, n)[3:, 3:].real[0] for n in range(9)])


def census():
    donor_path = roles.HERE / "archive-donors.json.gz"
    inventory = json.loads(gzip.decompress(donor_path.read_bytes()))
    enrolled = [
        d for d in inventory
        if d["marked_gateway"] and d["marked_gateway"]["receiver_in_reported_core"]
        and not d["marked_gateway"]["receiver_clear"]
    ]
    owners = sorted({int(d["owner"]) for d in enrolled} | {
        int(d["marked_gateway"]["receiver"]) for d in enrolled
    })
    lookup = {owner: i for i, owner in enumerate(owners)}
    words, _, frames = roles.first_internal(owners)
    dimensions, strict_dimensions = Counter(), Counter()
    smallest_positive, largest_zero = 4.0, 0.0
    for donor in enrolled:
        gate = donor["marked_gateway"]
        a, b = int(donor["owner"]), int(gate["receiver"])
        p, q = donor["marked_port"], gate["receiver_port"]
        ia, ib = lookup[a], lookup[b]
        assert int(words[ia]) == 1 << p and int(words[ib]) & (1 << q)
        pair = (p, q) if a < b else (q, p)
        source = frames[ia, p]
        peer = frames[ib, q, :, 0]
        # The minus probability is (1 - |<peer,u>|^2)/2. Its affine
        # complement therefore has the same commutant as the peer ray.
        rays = np.vstack((count_rays(pair), peer))
        dim, singular = commutant(rays)
        assert dim >= 1
        dimensions[dim] += 1
        smallest_positive = min(smallest_positive, float(singular[-dim - 1]))
        largest_zero = max(largest_zero, float(singular[-dim]))
        signs = np.clip((1 - (peer @ source) ** 2) / 2, 0, 1)
        remote, _, joint = roles.endpoint_probabilities(pair, source, peer, signs)
        if roles.direction(joint)[0] > TOLERANCE and np.diff(np.sort(remote)).min() > TOLERANCE:
            strict_dimensions[dim] += 1

    previous = json.loads((roles.HERE / "singleton-roles.json").read_bytes())
    assert sum(dimensions.values()) == previous["marked_core_gateway"]
    assert sum(strict_dimensions.values()) == previous["peer_click_and_three_directed_same_arrival_tag_pairs"]
    return {
        "donor_inventory_sha256": sha256(donor_path.read_bytes()).hexdigest(),
        "marked_peer_gateways": len(enrolled),
        "operator_commutant_dimensions": dict(sorted(dimensions.items())),
        "strict_three_role_gateways_by_dimension": dict(sorted(strict_dimensions.items())),
        "largest_numerically_zero_singular_value": largest_zero,
        "smallest_positive_singular_value": smallest_positive,
        "rank_threshold": TOLERANCE,
    }


def target():
    lab = work.lab
    owners, words, stocks, digest = work.enrolled()
    _, _, frames = lab.first_internal(owners)
    frame = frames[0, lab.PORTS[0]].copy()
    capture = json.loads(lab.RECEIPT.read_bytes())["capture"]
    log_likelihood = np.zeros(3)
    rays, path = [], []
    for t in range(2):
        banks = np.frombuffer(bytes.fromhex(capture[f"sign{t + 1}"]), np.uint8).reshape(2, 33)
        if t:
            stocks, replay = lab.second_internal(stocks, words, owners)
            np.testing.assert_array_equal(replay, banks[:, :30])
            for s in reversed(range(30)):
                a, b = lab.law.LABELLING[s]
                if lab.PORTS[0] in (a, b):
                    n = int(banks[0, s]).bit_count()
                    frame = lab.sim.rotation(a, b, n)[3:, 3:].real @ frame
        np.testing.assert_allclose(stocks[0, lab.PORTS[0]], frame[:, 0], atol=1e-13)
        shared_ray = frame.T @ stocks[1, lab.PORTS[1]]
        chance_minus = (1 - shared_ray**2) / 2
        n = int(banks[0, 31]).bit_count()
        assert banks[1, 31] == banks[0, 31]
        # The two copies are the same posted bank and count only once.
        log_likelihood += n * np.log(chance_minus) + (8 - n) * np.log1p(-chance_minus)
        stocks = lab.turn_gateway(stocks, n)
        frame = lab.sim.rotation(*lab.PORTS, n)[3:, 3:].real @ frame
        terminal_ray = frame[0]
        rays.extend([shared_ray, terminal_ray])
        chance_click = 1 - terminal_ray**2
        readers = np.frombuffer(bytes.fromhex(capture[f"click{t + 1}"]), "<u2").reshape(2, 2)
        bits = ((readers[0] >> lab.PORTS[0]) & 1).astype(int)
        k = int(bits.sum())
        log_likelihood += k * np.log(chance_click) + (2 - k) * np.log1p(-chance_click)
        path.append({
            "sweep": t + 1, "original_shared_negative_count": n,
            "original_source_reader_bits": bits.tolist(),
            "shared_minus_probabilities_XYZ": chance_minus.tolist(),
            "source_click_probabilities_XYZ": chance_click.tolist(),
            "cumulative_likelihood_relative_to_X": np.exp(log_likelihood - log_likelihood[0]).tolist(),
        })

    rays = np.array(rays)
    dim, singular = commutant(rays)
    # Independent diagnostic for scalar commutant: connected nonorthogonal
    # eigenlines of a commuting Hermitian operator have one eigenvalue.
    gram = rays @ rays.T
    off_diagonal = np.abs(gram[np.triu_indices(len(rays), 1)])
    return {
        "row_ports": list(zip(lab.ROWS, lab.PORTS)), "archive_excerpt_sha256": digest,
        "booking_records": path,
        "X_to_Y_Z_likelihood_ratios": np.exp(log_likelihood[0] - log_likelihood[1:]).tolist(),
        "observed_branch_operator_commutant_dimension": dim,
        "commutator_singular_values": singular.tolist(),
        "rays_smallest_spanning_singular_value": float(np.linalg.svd(rays, compute_uv=False)[-1]),
        "minimum_absolute_off_diagonal_ray_overlap": float(off_diagonal.min()),
    }


def run():
    # A fixed two-outcome reader leaves a 1+2 block algebra; a basis
    # measurement has three diagonal labels. Both are positive controls.
    same_axis, _ = commutant(np.array([IDENTITY[0]] * 4))
    coordinate_axes, _ = commutant(IDENTITY)
    assert (same_axis, coordinate_axes) == (5, 3)
    return {
        "scope": "One marked orbital at an enrolled native Mamenas–Visser gateway. Dimensions concern operators compatible with the listed reader effects.",
        "controls": {"one_repeated_axis_dimension": same_axis, "three_orthogonal_axes_dimension": coordinate_axes},
        "two_original_bookings": target(),
        "complete_first_booking_instruments": census(),
    }


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.dumps(run(), indent=2, sort_keys=True, allow_nan=False) + "\n"
    if args.write:
        RESULT.write_text(result)
    else:
        print(result, end="")
