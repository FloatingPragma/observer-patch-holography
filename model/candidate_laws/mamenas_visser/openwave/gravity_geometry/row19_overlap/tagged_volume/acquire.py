"""Acquire native source, retained handoff, calorimeter, contact survey and fork records."""

import argparse
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.spatial.transform import Rotation

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / "Lean/lean-toolchain").exists())
sys.path[:0] = [str(HERE), str(ROOT)]
import experiment as e  # noqa: E402
from model.candidate_laws.mamenas_visser import candidate  # noqa: E402
from model.executable_model import carrier  # noqa: E402
from model.experiments.mamenas_visser_formation.reference import operators  # noqa: E402
from model.executable_model.symmetry import rotations  # noqa: E402


def load(path):
    return json.loads(path.read_bytes())


def emit(path, value, write):
    def rounded(x):
        if isinstance(x, float):
            return float(f"{x:.13g}")
        if isinstance(x, dict):
            return {str(k): rounded(v) for k, v in x.items()}
        if isinstance(x, (list, tuple)):
            return [rounded(a) for a in x]
        return x

    value = rounded(value)
    if write:
        path.write_text(
            json.dumps(value, separators=(",", ":"), allow_nan=False) + "\n"
        )
    else:
        assert load(path) == value, path


def levels(edge, sector):
    w = sum(operators(*edge, 1))[
        3 * sector : 3 * (sector + 1), 3 * sector : 3 * (sector + 1)
    ]
    v = Rotation.from_matrix(w.real).as_rotvec()
    return np.linalg.eigh(1j * candidate.hat(v))[1], np.linalg.norm(v)


def audit_native(path, board):
    swap = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    ident = np.eye(36)
    totals = {
        "gibbs_two_port": 0.0,
        "transport": 0.0,
        "cold_contact": 0.0,
        "frame_moments": 0.0,
    }

    def record(name, a, b):
        totals[name] = max(totals[name], float(np.max(abs(a - b))))

    modes, _ = levels((0, 5), 0)
    for i, j in e.WORDS:
        z = np.kron(np.r_[modes[:, i], np.zeros(3)], np.r_[modes[:, j], np.zeros(3)])
        for sig in e.SIGNS:
            weight = (1 if sig == 1 else 0) if i == j else 0.5
            for active in (0, 1):
                w = sum(operators(0, 5, active))
                post = (np.kron(w, w) @ (ident + sig * swap) @ z / 2).reshape(6, 6)
                red = post.conj().T @ post
                # second marginal is the ordinary transpose of post† post.
                reduced = modes.conj().T @ red.T[:3, :3] @ modes
                expect = np.zeros((3, 3))
                expect[i, i] += weight / 2
                expect[j, j] += weight / 2
                record("gibbs_two_port", reduced, expect)
    edges = sorted({tuple(p % 12 for p in (a, b)) for a, b in zip(path[1:], path[2:])})
    rng = np.random.default_rng(19390653)
    mark = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    mark /= np.linalg.norm(mark)
    host = np.r_[np.zeros(3), (np.array([1, 1j, 1]) / math.sqrt(3))]
    basis, _ = levels((0, 1), 1)
    for a, b in edges:
        for sig in e.SIGNS:
            for active in (0, 1):
                ops = operators(a, b, active)
                w = sum(ops)
                incoming = np.array(
                    [np.kron(np.r_[z, np.zeros(3)], host) for z in mark.T]
                ).T
                for pos in (0, 1):
                    out = (
                        np.kron(ops[pos], ops[1 - pos])
                        @ (ident + sig * swap)
                        @ incoming
                        / 2
                    )
                    wm = w[:3, :3] @ mark
                    ref = (
                        np.column_stack(
                            [
                                np.kron(np.r_[z, np.zeros(3)], w @ host)
                                if pos == 0
                                else sig * np.kron(w @ host, np.r_[z, np.zeros(3)])
                                for z in wm.T
                            ]
                        )
                        / 2
                    )
                    record("transport", out, ref)
        for sig in e.SIGNS:
            z = sum(operators(a, b, 1))[3:, 3:] @ basis[:, 0]
            probs = abs(basis.conj().T @ z) ** 2
            frame = np.vstack([np.zeros((3, 3)), basis])
            v = np.kron(np.r_[np.zeros(3), z], frame[:, 0])
            rotated = sum(
                np.kron(k, k2) @ (ident + sig * swap) @ v / 2
                for k in operators(0, 1, int(sig < 0))
                for k2 in operators(0, 1, int(sig < 0))
            )
            table = abs(np.kron(frame, frame).conj().T @ rotated).reshape(3, 3) ** 2
            h = e.deposit_table(1, probs)[1:]
            off = 0 if sig == 1 else 16
            check = np.array([[h[off + 4 * i + j] for j in range(3)] for i in range(3)])
            record("cold_contact", table, check)
    for sector in (0, 1):
        coords = candidate.port_vectors()[sector]
        axes = []
        frames = []
        for perm in rotations():
            a, b = perm[0], perm[1]
            u, v = coords[[a, b]]
            axis = (u + v) / 4 + math.sqrt(2) * np.cross(u, v) / 8
            axes.append(axis / np.linalg.norm(axis))
            frames.append(levels((a, b), sector)[0])
        for j in range(3):
            record(
                "frame_moments",
                sum(np.outer(x[:, j], x[:, j].conj()) for x in frames) / 60,
                np.eye(3) / 3,
            )
        for a, b in edges:
            w = sum(operators(a, b, 1))[
                3 * sector : 3 * (sector + 1), 3 * sector : 3 * (sector + 1)
            ]
            v = Rotation.from_matrix(w.real).as_rotvec()
            if np.linalg.norm(v) > 1e-12:
                projection = np.array(axes) @ (v / np.linalg.norm(v))
                record("frame_moments", np.mean(projection**2), 1 / 3)
                record("frame_moments", np.mean(projection**4), 1 / 5)
    assert all(v < 1e-12 for v in totals.values()), totals
    return {k: float(f"{v:.5g}") for k, v in totals.items()}


def inputs():
    b = carrier.federation(0)
    route, fork = e.location(b.neighbours)
    wroot = ROOT / "model/candidate_laws/mamenas_visser/openwave"
    clock = wroot / "row_09/native_energy_transfer/results.json"
    cp = load(clock)
    gibbs = wroot / "gravity_geometry/native_signal/cap-meter.json"
    cap = load(gibbs)
    files = [
        HERE / "DESIGN.md",
        Path(candidate.__file__),
        Path(operators.__wrapped__.__code__.co_filename),
        ROOT / "model/executable_model/carriers/FEDERATION_LEVEL0.npz",
        clock,
        gibbs,
        wroot / "row_22/trail_calorimetry/PROOF.md",
    ]
    return dict(
        nodes=b.n,
        edges=b.seams,
        source_sha256={
            str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in files
        },
        route=route,
        fork=fork,
        theta=candidate.THETA,
        host_vectors=candidate.port_vectors()[1].tolist(),
        gibbs_price=-cap["zero_energy_bulk_to_middle_log_ratio"],
        gibbs_price_interval=[-x for x in reversed(cap["residual_interval"])],
        native_maximum_residual=audit_native(route, b),
        reference_gap=[cp["summary"][str(i)]["native_clock_gap"] for i in (0, 1)],
        calibrated_intervals=[
            [lab["gap_calibrations"][i]["positive_gap_interval_99"] for i in (0, 1)]
            for lab in cp["labs"]
        ],
    )


def bank(rng, p, n):
    p = np.maximum(0, np.array(p))
    assert abs(sum(p) - 1) < 1e-10
    return rng.multinomial(n, p / p.sum()).tolist()


def acquire(data):
    nb = e.adjacent(data["nodes"], data["edges"])
    path, fork = e.location(nb)
    vec = data["host_vectors"]
    angles = [
        e.angle(vec[a % 12], vec[b % 12], data["theta"])
        for a, b in zip(path[1:], path[2:])
    ]
    d = len(angles)
    labs = []
    for seed in e.LABS:
        rng = np.random.default_rng(seed)
        offer_rng = np.random.default_rng([seed, 1])
        stage_rng = np.random.default_rng([seed, 2])
        # Each offer is an independent private stock which can be recognized only after arrival.
        edges = [
            [int(rng.binomial(128, 0.5)), int(rng.binomial(128, 0.5)), 0, 0]
            for _ in data["edges"]
        ]
        range_pairs = sorted(
            set(
                [tuple(sorted((0, x))) for x in path[1:]]
                + list(combinations(sorted(fork), 2))
            )
        )
        ranges = []
        calibration = [
            int(rng.binomial(e.RANGE_N, 0.5)),
            int(rng.binomial(e.RANGE_N, 0.5)),
        ]
        for a, b in range_pairs:
            k = e.distances(nb, a)[b]
            ranges.append(
                dict(
                    pair=[a, b],
                    forward=int(rng.binomial(e.RANGE_N, 2.0**-k)),
                    reverse=int(rng.binomial(e.RANGE_N, 2.0**-k)),
                    sham=0,
                    slowed=int(rng.binomial(e.RANGE_N, 2.0 ** (-k - 1))),
                )
            )
        # A separate destructive assay on copies at each stop. Read the tagged
        # endpoints and park the receiving marker so the receiver can test an
        # opposite-sector arrival from the other actual tag on the original track.
        staged = {}
        for name, site in (("initial", 5), ("far", path[-1]), ("returned", 5)):
            k = e.distances(nb, 0)[site]
            staged[name] = [
                site,
                int(stage_rng.binomial(e.RANGE_N, 2.0**-k)),
                int(stage_rng.binomial(e.RANGE_N, 2.0**-k)),
                0,
                0,
            ]
        arms = {}
        for arm in e.ARMS:
            p = e.source(arm)
            m = sum(float(t) for t, (i, j) in zip(p, e.WORDS) if i == j)
            table = {}
            offers = {}
            for protocol in e.TYPES:
                cohorts = e.conditional(arm, protocol)
                enroll = bank(offer_rng, [float(p) for _, p, _ in cohorts], e.N)
                offers[protocol] = [
                    [key, count, bank(offer_rng, e.first_offer(u, protocol), count)]
                    for (key, _, u), count in zip(cohorts, enroll)
                ]
                by_stage = {}
                for step, back, part in [(k, 0, angles[:k]) for k in range(d + 1)] + [
                    (d, k, angles) for k in range(1, d + 1)
                ]:
                    done, lev = e.path_account(arm, protocol, part, back)
                    # The selected subscriber keeps every terminal tag and SWAP sign, including all refusal cells.
                    by_stage[f"{step}/{back}"] = bank(
                        rng, e.deposit_table(done, lev), e.N
                    )
                table[protocol] = by_stage
            groups = {}
            for protocol in ("source", "public_sign", "unlabelled", "separate"):
                cohorts = e.conditional(arm, protocol)
                # The same privately prepared source cohort is used in the co-booked assay.
                starts = bank(rng, [float(p) for _, p, _ in cohorts], e.N)
                rec = []
                for (k, _, u), count in zip(cohorts, starts):
                    # Use original starts, recording route failure before the AA measurement.
                    done = (1 - 2**-e.TIMEOUT) ** d
                    q = float((1 - u) / 2)
                    rec.append(
                        [
                            k,
                            count,
                            bank(rng, [1 - done, done * (1 - q), done * q], count),
                        ]
                    )
                groups[protocol] = rec
            pair_levels = {
                stop: [
                    bank(rng, e.deposit_table(1, [1 / 3] * 3), e.N) for _ in range(2)
                ]
                for stop in ("source", "far", "returned")
            }
            arms[arm] = dict(
                first_sign=bank(rng, [(1 + m) / 2, (1 - m) / 2], e.N),
                mobile_purity=groups,
                first_offer=offers,
                terminal=table,
                tagged_pair_contacts=pair_levels,
            )
        labs.append(
            dict(
                seed=seed,
                edges=edges,
                calibration=calibration,
                ranges=ranges,
                same_tagged_stops=staged,
                arms=arms,
            )
        )
    return dict(
        cohort_trials=e.N,
        range_trials=e.RANGE_N,
        edge_trials=128,
        timeout=e.TIMEOUT,
        stations=labs,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    params = inputs()
    emit(HERE / "instrument.json", params, args.write)
    record = acquire(load(HERE / "instrument.json"))
    emit(HERE / "records.json", record, args.write)
    print(
        "Two independent receiver stations; all original heat banks, route delays, both tag contacts and source comparisons verified."
    )
