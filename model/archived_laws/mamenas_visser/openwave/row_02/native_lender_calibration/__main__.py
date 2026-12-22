"""Test native charge loan and refund on two reciprocal archived gateways."""

import argparse
import gzip
import json
from itertools import product
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.mamenas_visser import candidate as mv
from model.experiments.mamenas_visser_formation import reader, reference

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..charge_sector_floor import __main__ as cold
from ..charged_gateway_phase import measure as gateway
from ..closed_return_cycle import __main__ as cycle

HERE = Path(__file__).parent
RECEIPT = HERE / "records.json.gz"
LEVEL = 13
ARCHIVE_DATE = "2026-11-29"
GATES = (((187, 10), (185, 8)), ((1643, 8), (1642, 10)))
DEGENERATE = ((138, 3), (185, 0))
SEEDS = (537227, 537239)
SHOTS = 2**20
TOL = cycle.split.TOL
SHAPE = (2, 2, 3, 2, 3, 3)
ARMS = ("retained", "ordinary_forward", "ordinary_refund", "cold_retained")


def signed_archive(excerpts, local, remote, cfg):
    owner, port = local
    peer, peer_port = remote
    row = excerpts[owner]
    slot, booking = next(
        (s, r) for s, r in enumerate(row["peers"]) if r["port"] == port
    )
    reciprocal = booking["peer_slot"]
    assert (booking["peer_cell"], booking["peer_port"]) == remote
    assert reader.peer(cfg, LEVEL, owner, slot) == (peer, reciprocal)
    assert reader.peer(cfg, LEVEL, peer, reciprocal) == (owner, slot)
    decoded = row["cell_bytes_hex"]
    other = excerpts[peer]["cell_bytes_hex"]
    assert bytes.fromhex(decoded["gates"])[slot] == ((peer_port << 4) | port)
    assert bytes.fromhex(other["gates"])[reciprocal] == ((port << 4) | peer_port)
    results = {}
    for tag in ("external", "external2"):
        byte = bytes.fromhex(decoded[tag])[slot]
        assert (byte ^ bytes.fromhex(other[tag])[reciprocal]) & 15 == 0
        results[tag] = [1 - 2 * ((byte >> k) & 1) for k in range(4)]
    return results


def enroll(archive, prior):
    protocol = cycle.split.electric.local.PROTOCOL
    cfg = json.loads(protocol.read_bytes())
    registry = Path(reader.__file__).with_name("manifest.json")
    if archive:
        assert (archive / "manifest.json").read_bytes() == registry.read_bytes()
        assert (archive / "protocol.json").read_bytes() == protocol.read_bytes()
        captured = {
            str(o): gateway.held.excerpt(archive, cfg, LEVEL, o)
            for pair in (*GATES, DEGENERATE)
            for o, _ in pair
        }
    else:
        captured = prior["archive_excerpts"]
    excerpts = {int(k): v for k, v in captured.items()}
    results = []
    for lender, target in (*GATES, DEGENERATE):
        for (owner, p), sector in ((lender, 1), (target, 0)):
            word = int.from_bytes(
                bytes.fromhex(excerpts[owner]["cell_bytes_hex"]["internal"])[:2],
                "little",
            )
            assert word == reference.word(reference.BASE + LEVEL, owner, 0) & 4095
            assert (word >> p) & 1 == sector
        archive_signs = signed_archive(excerpts, target, lender, cfg)
        stocks = [
            gateway.material(excerpts[o], p, sector)
            for (o, p), sector in ((target, 0), (lender, 1))
        ]
        edge = tuple(p for o, p in sorted((lender, target)))
        results.append((edge, archive_signs, stocks))
    return captured, digest(registry), results


def apparatus(edge):
    port_terms = mv.generators(*mv.port_vectors())
    gamma, delta = mv.seam_terms(*(port_terms[p] for p in edge))
    contrast = mv.CONTRAST_RANGE[1]
    h = -mv.THETA * (1j * contrast * gamma + contrast**2 * delta)
    rails = []
    frame = np.zeros((6, 6), complex)
    for sector in (0, 1):
        labels = slice(3 * sector, 3 * (sector + 1))
        values, basis = np.linalg.eigh(h[labels, labels])
        gap = float(values[1] - values[0])
        np.testing.assert_allclose(values, [-gap, 0, gap], atol=TOL, rtol=0)
        rails.append((basis, gap))
        frame[labels, labels] = basis
    turns = [sum(reference.operators(*edge, i)) for i in (0, 1)]
    np.testing.assert_allclose(expm(-1j * h), turns[1], atol=TOL, rtol=0)
    return h, rails, turns, frame


def after_offer(wave, turn, sign, retained):
    branch = (wave + sign * wave.T) / 2 if retained else wave / np.sqrt(2)
    return turn @ branch @ turn.T


def local_law(params, stocks, mode, enabled):
    _, rails, turns, frame = params
    clear, mark = (
        stocks if mode != "cold_retained" else [rail[0][:, 0] for rail in rails]
    )
    placed = np.zeros((6, 6), complex)
    placed[:3, 3:] = np.outer(clear, mark)
    probability = np.zeros(SHAPE)
    if not enabled:
        probability[0, 0, 0, 0] = (
            abs(frame[:, :3].conj().T @ placed @ frame[:, 3:].conj()) ** 2
        )
        return probability
    for f, first in enumerate(turns):
        signed = after_offer(placed, first, 1 - 2 * f, mode != "ordinary_forward")
        for moved in (0, 1):
            selected = np.zeros_like(signed)
            take = (slice(3, 6), slice(3)) if moved else (slice(3), slice(3, 6))
            selected[take] = signed[take]
            if not moved:
                probability[f, 0, 0, 0] = (
                    abs(frame[:, :3].conj().T @ selected @ frame[:, 3:].conj()) ** 2
                )
                continue
            for r, reverse in enumerate(turns):
                turned = after_offer(
                    selected, reverse, 1 - 2 * r, mode != "ordinary_refund"
                )
                probability[f, 1, r + 1, 0] = (
                    abs(frame[:, 3:].conj().T @ turned @ frame[:, :3].conj()) ** 2
                ).T
                probability[f, 1, r + 1, 1] = (
                    abs(frame[:, :3].conj().T @ turned @ frame[:, 3:].conj()) ** 2
                )
    np.testing.assert_allclose(probability.sum(), 1, atol=TOL, rtol=0)
    local_spectrum = np.outer(
        abs(rails[0][0].conj().T @ clear) ** 2, abs(rails[1][0].conj().T @ mark) ** 2
    )
    for cut in (probability[:, 0], probability[:, 1], probability[:, 1, :, 1]):
        chance = cut.sum()
        np.testing.assert_allclose(
            cut.reshape(-1, 3, 3).sum(axis=0), chance * local_spectrum, atol=TOL, rtol=0
        )
    expected_forward = 0 if mode == "ordinary_forward" else 0.5
    expected_reply = 0 if mode == "ordinary_refund" else expected_forward / 2
    np.testing.assert_allclose(
        [probability[:, 1].sum(), probability[:, 1, :, 1].sum()],
        [expected_forward, expected_reply],
        atol=TOL,
        rtol=0,
    )
    return probability


def hold_phase(rng, params):
    h, rails, turns, frame = params
    hold = expm(-1j * cold.DWELL * h)
    initial = np.outer(frame[:, 0], frame[:, 3])
    left = initial
    right = initial.T
    entries = {}
    for name, a, b in (
        ("common_native_hold", hold, hold),
        ("target_only", hold, np.eye(6)),
        ("lender_only", np.eye(6), hold),
        ("sharp_address", hold, hold),
    ):
        observed = []
        for s, turn in enumerate(turns):
            sign = 1 - 2 * s
            branch = after_offer(initial, turn, sign, True)
            branch = a @ branch @ b.T / np.sqrt(0.5)
            weights = [np.vdot(basis, branch) for basis in (left, right)]
            oriented = sign * 2 * weights[0].conjugate() * weights[1]
            if name == "sharp_address":
                oriented = 0j
            observed.append(cold.phase_records(rng, oriented))
        entries[name] = observed
    gap = rails[0][1] - rails[1][1]
    for arm, expect in (
        ("common_native_hold", 0),
        ("target_only", -gap),
        ("lender_only", gap),
    ):
        for shot in entries[arm]:
            assert abs(shot["signed_gap"] - expect) <= shot["gap_radius"]
    return entries


def fresh_preparations(rng, params, stocks):
    _, rails, _, _ = params
    projections = [
        abs(np.vdot(basis[:, 0], ray)) ** 2
        for (basis, _), ray in zip(rails, stocks, strict=True)
    ]
    p, q = projections
    return counts(rng, np.outer([1 - p, p], [1 - q, q]), SHOTS).tolist()


def work_quote(bank, clocks):
    specimen = {}
    q_clear, q_mark = [row["estimate"] for row in clocks]
    calibration = sum(row["radius"] for row in clocks)
    signed = q_mark * np.arange(3)[None, :] - q_clear * np.arange(3)[:, None]
    for leg, group, sign in (("loan", bank[:, 1], 1), ("refund", bank[:, 1, :, 1], -1)):
        population = int(group.sum())
        if population:
            weights = group.reshape(-1, 3, 3).sum(axis=0)
            report = sign * np.sum(signed * weights) / population
            error = 2 * calibration + 2 * (q_clear + q_mark) * radius(population)
            specimen[leg] = {
                "positions": population,
                "signed_orbital_credit": float(report),
                "per_started_orbital_credit": float(report * population / SHOTS),
                "per_started_radius": float(
                    2 * calibration * population / SHOTS
                    + 2 * (q_clear + q_mark) * radius(SHOTS)
                ),
                "credit_radius": float(error),
                "level_pair_counts": weights.tolist(),
            }
    return specimen


def connected_ledger(experiments):
    contrast = {}
    for leg, orientation in (("loan", 1), ("refund", -1)):
        total, bound = 0, 0
        signed_charge, current_bound = 0, 0
        for label, sign in (("00", 1), ("10", -1), ("01", -1), ("11", 1)):
            for site in experiments[label]["population_resolved_work"]:
                if leg in site:
                    quote = site[leg]
                    total += sign * quote["per_started_orbital_credit"]
                    bound += quote["per_started_radius"]
                    signed_charge += sign * orientation * quote["positions"] / SHOTS
                    current_bound += radius(SHOTS)
        assert abs(total) <= bound and abs(signed_charge) <= current_bound
        contrast[leg] = {
            "per_start_orbital_work": total,
            "work_radius": bound,
            "signed_charge_per_start": signed_charge,
            "charge_radius": current_bound,
        }
    return contrast


def station(rng, inputs):
    settings = [apparatus(edge) for edge, _, _ in inputs]
    clocks = [cold.clock_bank(rng, rails, h) for h, rails, *_ in settings]
    raw = {
        "independent_link_clocks": clocks,
        "cold_herald_counts": [
            fresh_preparations(rng, params, row[2])
            for params, row in zip(settings, inputs, strict=True)
        ],
        "signed_link_phases": [hold_phase(rng, params) for params in settings],
        "four_lot_native_work": {},
    }
    indices = list(np.ndindex(SHAPE))
    for mode in ARMS:
        experiments = {}
        for label, selection in cycle.LOTS.items():
            laws = [
                local_law(params, row[2], mode, use)
                for params, row, use in zip(settings, inputs, selection, strict=True)
            ]
            positive = [np.flatnonzero(law.ravel()) for law in laws]
            trials = counts(
                rng,
                np.outer(
                    *(law.ravel()[idx] for law, idx in zip(laws, positive, strict=True))
                ),
                SHOTS,
            )
            active = [np.zeros(np.prod(SHAPE), dtype=np.int64) for _ in laws]
            active[0][positive[0]] = trials.sum(axis=1)
            active[1][positive[1]] = trials.sum(axis=0)
            reports = [
                work_quote(side.reshape(SHAPE), clock)
                for side, clock in zip(active, clocks, strict=True)
            ]
            at_cut = np.zeros(3, dtype=np.int64)
            after = np.zeros(3, dtype=np.int64)
            for i, j in product(range(len(positive[0])), range(len(positive[1]))):
                _, a, _, r_a, _, _ = indices[positive[0][i]]
                _, b, _, r_b, _, _ = indices[positive[1][j]]
                at_cut[2 - a - b] += trials[i, j]
                after[2 - a - b + r_a + r_b] += trials[i, j]
            experiments[label] = {
                "retained_bins_by_gateway": [p.tolist() for p in positive],
                "joint_counts": trials.tolist(),
                "lender_population_at_cut": at_cut.tolist(),
                "lender_population_after_refund": after.tolist(),
                "population_resolved_work": reports,
            }
            for k, ledger in enumerate(reports):
                if "loan" in ledger:
                    gap = (
                        0
                        if mode == "cold_retained"
                        else settings[k][1][1][1] - settings[k][1][0][1]
                    )
                    assert (
                        abs(ledger["loan"]["signed_orbital_credit"] - gap)
                        <= ledger["loan"]["credit_radius"]
                    )
                if "refund" in ledger:
                    assert (
                        abs(ledger["refund"]["signed_orbital_credit"] + gap)
                        <= ledger["refund"]["credit_radius"]
                    )
        raw["four_lot_native_work"][mode] = experiments
        raw.setdefault("connected_load_contrasts", {})[mode] = connected_ledger(
            experiments
        )
    return raw


def acquire(archive, previous):
    captured, source_digest, data = enroll(archive, previous)
    live = data[:2]
    zero_edge, zero_signs, zero_stocks = data[2]
    neutral = apparatus(zero_edge)
    h, rails, _, _ = neutral
    np.testing.assert_allclose(h, np.zeros((6, 6)), atol=TOL, rtol=0)
    assert max(row[1] for row in rails) <= TOL
    for edge, _, _ in live:
        assert min(row[1] for row in apparatus(edge)[1]) > 0.1
    degenerated = {
        "from_and_to": DEGENERATE,
        "archived_signs": zero_signs,
        "no_heralded_unique_cold_line": True,
        "comparison": [
            hold_phase(np.random.default_rng(seed + 1), neutral) for seed in SEEDS
        ],
        "charge_loan_counts": [
            counts(
                np.random.default_rng(seed + 2),
                np.array([bank[:, 0].sum(), bank[:, 1].sum()]),
                SHOTS,
            ).tolist()
            for bank, seed in (
                (local_law(neutral, zero_stocks, "retained", True), seed)
                for seed in SEEDS
            )
        ],
    }
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "formation_manifest_sha256": source_digest,
        "archive_formation_label": ARCHIVE_DATE,
        "archive_excerpts": captured,
        "loan_from_and_to": GATES,
        "archived_shared_gateway_signs": [row[1] for row in live],
        "degenerate_archived_gateway_control": degenerated,
        "native_counter_size": SHOTS,
        "stations": [station(np.random.default_rng(seed), live) for seed in SEEDS],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write and not args.archive:
        parser.error("--write requires the archived sphere")
    saved = None if args.write else json.loads(gzip.decompress(RECEIPT.read_bytes()))
    data = acquire(args.archive, saved)
    raw = (json.dumps(data, separators=(",", ":"), allow_nan=False) + "\n").encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(raw, mtime=0))
    elif gzip.decompress(RECEIPT.read_bytes()) != raw:
        raise SystemExit("Native lender replay differs from archived reads")
    for lab in data["stations"]:
        print("Cold double heralds", [bank[1][1] for bank in lab["cold_herald_counts"]])
        for mode, lots in lab["four_lot_native_work"].items():
            print(
                mode,
                lots["11"]["lender_population_at_cut"],
                lots["11"]["lender_population_after_refund"],
            )
            print(
                [
                    [item["signed_orbital_credit"] for item in row.values()]
                    for row in lots["11"]["population_resolved_work"]
                ]
            )
        print(
            "Common link phases",
            [
                q["common_native_hold"][0]["signed_gap"]
                for q in lab["signed_link_phases"]
            ],
        )


if __name__ == "__main__":
    main()
