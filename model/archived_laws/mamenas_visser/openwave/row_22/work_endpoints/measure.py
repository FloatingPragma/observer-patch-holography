"""Join the anchored exchange-work records to the two endpoint identities."""

import argparse
import gzip
import json
from math import log1p, pi
from pathlib import Path

import numpy as np
from scipy.stats import beta

from model.candidate_laws.mamenas_visser import candidate
from model.experiments.mamenas_visser_family_measurements.quarks import (
    __main__ as colour,
)

from ...observer_atlas.smart_batch.records import FAMILY, counts, digest, radius
from ..anchored_colour import measure as work
from ..shared_route_record import measure as fringe
from ..source_orientation.measure import PLANES, receiver

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json.gz"
SEEDS = (302431, 302437)
SHOTS = 2**32
TOL = 2e-12
EYE = np.eye(3)
V = np.array([12, 5, 0]) / 13
V_ORTHOGONAL = np.array([-5, 12, 0]) / 13
PIN_BASIS = np.array([V, V_ORTHOGONAL, EYE[2]]).T
PIN = np.outer(V, V)
TRACE_RAY = EYE.ravel() / np.sqrt(3)
TRACE_PAIR = np.outer(TRACE_RAY, TRACE_RAY)
SOURCES = {
    "anchors": (0, np.kron(PIN, PIN)),
    "matched_tracial": (0, np.eye(9) / 9),
    "routing_vacancy": (1, np.eye(9) / 9),
    "trace_pair": (0, TRACE_PAIR),
    "co_rotated_support": (0, np.kron(PIN, PIN)),
}
PHASES = {"twist_plus": 2 * pi / 3, "twist_minus": -2 * pi / 3}


def same(actual, expected):
    np.testing.assert_allclose(actual, expected, atol=TOL, rtol=0)


def analyze(rng, p):
    sampled = counts(rng, p, SHOTS)
    assert np.max(abs(sampled / SHOTS - p)) < radius(SHOTS)
    return sampled


def enroll(rng, sector, pair, work_probabilities, legs):
    """Resolve the endpoint sectors and polarization before the work offer."""
    joint = np.zeros((4, 4))
    basis = np.kron(PIN_BASIS, PIN_BASIS)
    if sector == 0:
        selected = basis.T @ pair @ basis
        joint[:3, :3] = np.diag(selected).real.reshape(3, 3)
        # The retained rank-one output is the original pinned product.
        project = SOURCES["anchors"][1]
        same(project @ pair @ project, selected[0, 0] * project)
    else:
        joint[3, 3] = 1
    labels = analyze(rng, joint)
    accepted = int(labels[0, 0])
    timeout = -np.expm1(legs * log1p(-((17 / 18) ** work.CAP)))
    minus = (1 - timeout) * work_probabilities
    terminal = np.column_stack((timeout, 1 - timeout - minus, minus)) / 40
    bank = counts(rng, terminal, accepted)
    if accepted:
        timeout_count, _, minus_count = bank.sum(axis=0)
        possible_minus = minus_count + timeout_count
        alpha = 0.005 / FAMILY
        low = (
            beta.ppf(alpha, minus_count, accepted - minus_count + 1)
            if minus_count
            else 0
        )
        high = (
            beta.isf(alpha, possible_minus + 1, accepted - possible_minus)
            if possible_minus < accepted
            else 1
        )
        interval = [float(40 * low), float(40 * high)]
        assert interval[0] <= work_probabilities.sum() <= interval[1]
    else:
        interval = None
    return {
        "endpoint_records": labels.tolist(),
        "accepted_work_timeout_plus_minus": bank.tolist(),
        "accepted_work_interval": interval,
    }


def pair_read(rng, sector, pair):
    """Four conjugate-basis coincidence banks on untouched endpoint copies."""
    banks = []
    for basis in colour.AXES:
        frame = np.kron(basis, basis.conj())
        law = np.zeros((4, 4))
        if sector == 0:
            law[:3, :3] = np.diag(frame.conj().T @ pair @ frame).real.reshape(3, 3)
        else:
            law[3, 3] = 1
        banks.append(analyze(rng, law))
    checks = np.stack(banks)
    points = None
    if sector == 0:
        matched = np.trace(checks[:, :3, :3], axis1=1, axis2=2)
        expectation = float(np.trace(pair @ TRACE_PAIR).real)
        computed = (matched.sum() / SHOTS - 1) / 3
        error = 4 * radius(SHOTS) / 3
        assert abs(computed - expectation) <= error
        points = {"estimate": float(computed), "allowance": error}
    return {"local_tag_banks": checks.tolist(), "trace_fidelity": points}


def sign_read(rng, mean):
    law = (1 + np.array([1, -1]) * mean) / 2
    return analyze(rng, law)


def signed(bank):
    return float((bank[0] - bank[1]) / bank.sum())


def endpoint(rng, sector, rho, edge):
    """Resolve observer sector and polarization with matched native SWAP signs."""
    parts = []
    for probe_sector in (0, 1):
        # Isotropic like-sector exchange has mean 1/3, unlike exchange zero.
        parts.append(sign_read(rng, float(sector == probe_sector) / 3))
    p0, p1 = ((1 - signed(data)) / 2 for data in parts)
    occupation = (p0 - p1) * 3 + 0.5
    assert abs(occupation - sector) <= 6 * radius(SHOTS)
    polar = []
    for plane in PLANES:
        banks = {}
        for arm in ("linear", "circular"):
            frame = receiver(*plane)[1][arm]
            # The sign mean against the pure local probe is its overlap.
            overlaps = np.diag(frame.conj() @ rho @ frame.T).real[:2]
            banks[arm] = [sign_read(rng, w) for w in overlaps]
        assert abs(
            signed(banks["circular"][0]) - signed(banks["circular"][1])
        ) <= 4 * radius(SHOTS)
        polar.append({arm: [bank.tolist() for bank in banks[arm]] for arm in banks})
    first, second = candidate.seam_kraus(edge, np.sqrt(2))
    ports = slice(3 * sector, 3 * sector + 3)
    turn = (first + second)[ports, ports]
    same(turn.imag, 0)
    same(turn.conj().T @ turn, EYE)
    same(sum(candidate.seam_kraus(edge, 0)), np.eye(6))
    overlap = {"booked": np.trace(turn @ rho), "parked": 1}
    overlap.update({k: np.exp(1j * v) for k, v in PHASES.items()})
    phase = {}
    for arm, z in overlap.items():
        quadratures = {
            axis: analyze(rng, np.asarray(fringe.detector(z, axis, False)[:2]))
            for axis in ("x", "y")
        }
        if arm in ("booked", "parked"):
            assert abs(signed(quadratures["y"])) <= 2 * radius(SHOTS)
        else:
            assert abs(signed(quadratures["y"])) >= 0.85
        phase[arm] = {x: bank.tolist() for x, bank in quadratures.items()}
    return {
        "support_seam": edge,
        "sector_banks": [bank.tolist() for bank in parts],
        "sector_estimate": occupation,
        "linear_and_circular": polar,
        "return_banks": phase,
    }


def station(seed, geom, work_by_distance, ranged_steps):
    rng = np.random.default_rng(seed)
    sites = geom["data_sites"]
    support = geom["support_sites"]
    legs = np.array([len(ps) for ps in geom["routed_vacancies"]] + [0] * 20)
    rows = []
    for distance, original in work_by_distance.items():
        data = {
            "separation": distance,
            "addresses": [sites[0], sites[distance]],
            "ranged_native_steps": ranged_steps[distance],
            "sources": {},
        }
        for name, (sector, pair) in SOURCES.items():
            expected = original if name != "co_rotated_support" else np.zeros(40)
            work_trial = enroll(rng, sector, pair, expected, legs)
            traces = pair.reshape(3, 3, 3, 3)
            rho = [traces.trace(axis1=1, axis2=3), traces.trace(axis1=0, axis2=2)]
            locations = []
            for index, marginal in zip((0, distance), rho, strict=True):
                a, b = sites[index], support[index]
                assert a // 12 == b // 12
                edge = tuple(sorted((a % 12, b % 12)))
                assert edge in candidate.LABELLING
                locations.append(endpoint(rng, sector, marginal, edge))
            readout = pair_read(rng, sector, pair)
            data["sources"][name] = {
                "work_trial": work_trial,
                "endpoints": locations,
                "fusion": readout,
            }
        rows.append(data)
    intervals = [
        r["sources"]["anchors"]["work_trial"]["accepted_work_interval"]
        for r in rows
        if r["ranged_native_steps"] == 8
    ]
    assert len(intervals) == 3
    assert all(a[1] < b[0] for a, b in zip(intervals, intervals[1:]))
    calibration = {
        name: analyze(rng, abs(PIN_BASIS.T @ ray) ** 2).tolist()
        for name, ray in (
            ("axial", EYE[0]),
            ("accepted", V),
            ("orthogonal", V_ORTHOGONAL),
        )
    }
    return {"seed": seed, "line_reader_calibration": calibration, "records": rows}


def run():
    original = json.loads((work.HERE / "records.json").read_text())
    geom = work.layout()
    same(geom["data_sites"], original["geometry"]["data_sites"])
    assert geom == original["geometry"]
    vector_file = work.HERE / "vectors.json.gz"
    assert digest(vector_file) == original["integer_vectors_sha256"]
    vectors = json.loads(gzip.decompress(vector_file.read_bytes()))
    probabilities = {}
    ranged_steps = {}
    for d in range(1, 11):
        p = work.probabilities(vectors, d)
        assert sum(p) == work.F(original["pair_work_bounds"][str(d)][1])
        assert p[20] == p[20 + d] == work.F(25, 338)
        probabilities[d] = np.array(p, float)
        ranged_steps[d] = len(geom["full_carrier_rod_paths"][str(d)]) - 1
        for source in original["stations"].values():
            time_bank = source["rod_total_offers_completed_legs"][str(d)]
            assert all(steps == ranged_steps[d] for _, steps in time_bank)
    for axis in (0, 1):
        traces = (TRACE_PAIR, SOURCES["matched_tracial"][1])
        left, right = (
            rho.reshape(3, 3, 3, 3).trace(axis1=axis, axis2=axis + 2) for rho in traces
        )
        same(left, right)
    # Check the complete instrument identity for any incoming pair.
    matched = [np.kron(b, b.conj())[:, [0, 4, 8]] for b in colour.AXES]
    same(
        sum(columns @ columns.conj().T for columns in matched),
        np.eye(9) + 3 * TRACE_PAIR,
    )
    files = (
        HERE / "DESIGN.md",
        Path(__file__),
        work.HERE / "records.json",
        vector_file,
        Path(work.__file__),
        Path(candidate.__file__),
    )
    return {
        "sha256": {p.name: digest(p) for p in files},
        "starts": SHOTS,
        "sector_tags": [
            "selected_pin_line",
            "orthogonal_line",
            "third_line",
            "other_sector",
        ],
        "native_circular_planes": PLANES,
        "stations": [
            station(seed, geom, probabilities, ranged_steps) for seed in SEEDS
        ],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    body = (json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n").encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(body, mtime=0))
    elif gzip.decompress(RECEIPT.read_bytes()) != body:
        raise ValueError("Endpoint and work counts differ from the deposited receipt")
    print(
        "Verified joint endpoint selection and work, matched trace controls, and support-seam returns."
    )


if __name__ == "__main__":
    main()
