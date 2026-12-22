"""Authenticate centre bookings and compare native material and refresh work."""

import argparse
from functools import lru_cache
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from model.experiments.mamenas_visser_formation import dynamic_slice as formation

from ....observer_atlas.smart_batch.records import counts, digest, radius
from ..proper_ball.interval import Band
from ..ranged_strain_work import __main__ as calibrated
from ..word_matched_work import __main__ as matched

HERE = Path(__file__).parent
OUT = HERE / "records.json.gz"
CENTER = matched.LONG_CENTER
CLOCK = CENTER.with_name("center.clock.json")
PROTOCOL = HERE.parent / "interior_balance/level_zero_input/protocol.json"
DATES = (18, 96, 192, 384, 512, 768, 896, 1000)
SEEDS = (2640871, 2640879)
N = 2**24
EPS = 2e-10
RUNGS = np.arange(3)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def archive_replay():
    """Read the true centre tape and verify all of its original observations."""
    manifest = {
        name: checksum
        for checksum, name in (
            line.split()
            for line in CENTER.with_name("archive.sha256").read_text().splitlines()
        )
    }
    for path in (CENTER, CLOCK):
        require(digest(path) == manifest[path.name], f"Archive checksum mismatch: {path.name}")
    cfg = formation.read_protocol(PROTOCOL)
    setup = json.loads(CENTER.read_bytes())
    clock = json.loads(CLOCK.read_bytes())
    [owner] = setup["owners"]
    history = owner["history"]
    center, word = int(owner["owner"]), int(owner["sector_word"])
    require(word == clock["sector_word"] == 1024, "Mismatched clock preparation")
    require(setup["run"]["records_sha256"] == clock["source_array_hashes"], "Mismatched archive run")
    require(setup["run"]["topology_digest"] == clock["topology_digest"], "Mismatched topology")
    q = (word >> np.arange(12)) & 1
    material = np.where(q[:, None], formation.Y, formation.X).astype(complex)
    draw = formation.wide_draws(setup["run"]["level"])
    seams = formation.mv.LABELLING
    endpoints = []
    for g in clock["gateways"]:
        slot, p, s = g["slot"], g["center_port"], g["peer_port"]
        peer, other_slot = formation.peer(cfg, 202, center, slot)
        require(formation.peer(cfg, 202, peer, other_slot) == (center, slot), "Nonreciprocal gateway")
        edge = (p, s) if center < peer else (s, p)
        endpoints.append((slot, p, *edge))
    held = {}
    for i, row in enumerate(history):
        date = i + 1
        require(row["sweep"] == date, "Reordered observation window")
        order = range(len(seams)) if i % 2 == 0 else reversed(range(len(seams)))
        readings = {}
        for seam in order:
            p, s = seams[seam]
            recorded = int(row["sign_banks"][seam])
            n = recorded.bit_count()
            negative = (1 - abs(np.vdot(material[p], material[s])) ** 2) / 2
            bits = draw(i, formation.INTERNAL, seam, (center,), formation.SHOTS)[0]
            word_read = sum(int(y < negative) << k for k, y in enumerate(bits))
            require(word_read == recorded, f"Archive booking mismatch at sweep {date}, seam {seam}")
            selected = material[[p, s]].copy()
            operator = formation.rotation(p, s, n)
            material[[p, s]] = selected @ operator.T
            if date in DATES:
                readings[seam] = (recorded, selected, material[[p, s]].copy())
        for slot, p, a, b in endpoints:
            n = int(row["sign_banks"][30 + slot]).bit_count()
            material[p] = formation.rotation(a, b, n) @ material[p]
        intensity = np.clip(1 - np.sum(abs(material[:, [0, 3]]) ** 2, axis=1), 0, 1)
        levels = draw(i, formation.READER, 0, (center,), 24).reshape(2, 12)
        recorded = (levels < intensity) @ (1 << np.arange(12))
        np.testing.assert_array_equal(
            recorded, [row["click_word_A"], row["click_word_B"]]
        )
        if date in DATES:
            held[date] = readings
    require(set(held) == set(DATES), "Missing held dates")
    return (
        {
            "centre_owner": str(center),
            "sector_word": word,
            "native_internal_bits": len(history) * len(seams) * formation.SHOTS,
            "native_terminal_bits": len(history) * 24,
            "archive_source_sha256": digest(CENTER),
            "archive_clock_sha256": digest(CLOCK),
            "gateway_replay_addresses": endpoints,
        },
        q,
        held,
    )


def references(sectors):
    """Choose a fixed, separately clocked energy reference at each port."""
    output = []
    for p, q in enumerate(sectors):
        address, edge = next(
            (i, e) for i, e in enumerate(formation.mv.LABELLING) if p in e
        )
        block = slice(3 * q, 3 * (q + 1))
        internal = formation.rotation(*edge, 4)[block, block].real
        vector = Rotation.from_matrix(internal).as_rotvec()
        gap = float(np.linalg.norm(vector))
        eigenvalues, basis = np.linalg.eigh(1j * formation.mv.hat(vector / gap))
        np.testing.assert_allclose(eigenvalues, [-1, 0, 1], atol=EPS)
        np.testing.assert_allclose(
            basis.conj().T @ internal @ basis,
            np.diag(np.exp(-1j * gap * eigenvalues)),
            atol=EPS,
        )
        output.append((address, gap, basis, block))
    return output


@lru_cache(maxsize=600)
def energy_preserving_battery(seam, n, sector, native_chart):
    """Lift a native turn on its full-rung total-energy sectors."""
    p, q = formation.mv.LABELLING[seam]
    block = slice(sector * 3, (sector + 1) * 3)
    v = np.array(native_chart).reshape(3, 3)
    turn = v.conj().T @ formation.rotation(p, q, n)[block, block] @ v
    levels = 7
    scan = np.indices((3, levels))
    total = scan.sum(axis=0).ravel()
    gate = np.eye(len(total), dtype=complex)
    for k in range(2, levels):
        inds = np.flatnonzero(total == k)
        gate[np.ix_(inds, inds)] = turn
    np.testing.assert_allclose(gate.conj().T @ gate, np.eye(len(total)), atol=EPS)
    np.testing.assert_allclose(total[:, None] * gate, gate * total, atol=EPS)
    launch = np.eye(len(total))[:, 4]  # Cold material, four reserve rungs.
    next_step = gate @ launch
    np.testing.assert_allclose(gate.conj().T @ next_step, launch, atol=EPS)
    after_copy = np.zeros(len(total))
    for branch in np.flatnonzero(abs(next_step) > EPS):
        pin = np.eye(len(total))[:, branch] * next_step[branch]
        after_copy += abs(gate.conj().T @ pin) ** 2
    positions = np.flatnonzero(total == 4)
    raw = abs(next_step[positions]) ** 2
    copied = after_copy[positions]
    for readout in (raw, copied):
        require(abs(readout.sum() - 1) < EPS, "Incomplete battery readout")
    require(abs(copied[0] - np.sum(raw**2)) < EPS, "Copied-record refund mismatch")
    departure = [(r, 4 - r) for r in (0, 1, 2)]
    require([tuple(scan[:, r, 4 - r]) for r in (0, 1, 2)] == departure, "Wrong material/reserve pairing")
    return raw, copied, departure


def observed(rng, expected):
    bank = counts(rng, expected, N)
    np.testing.assert_allclose(bank / N, expected, atol=radius(N), rtol=0)
    mean = float(bank @ RUNGS / N)
    r = radius(N, width=2)
    require(abs(mean - expected @ RUNGS) <= r, "Mean outside counting allowance")
    return bank.tolist(), Band(mean - r, mean + r)


def acquire():
    archive, sectors, snapshot = archive_replay()
    refs = references(sectors)
    stations = {}
    greatest = {}
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        calibrations, energy_bands = {}, {}
        for p, (seam, gap, _, _) in enumerate(refs):
            measurements, radians = calibrated.phase_read(rng, gap)
            calibrations[p] = {
                "reference_seam": seam,
                "counts": measurements,
                "gap_interval": radians.pair(),
            }
            energy_bands[p] = radians
        tables = {}
        for date, records in snapshot.items():
            for seam, (word, before, after) in records.items():
                n = word.bit_count()
                pair = formation.mv.LABELLING[seam]
                summary = {
                    "booked_bank": word,
                    "negative_count": n,
                    "ports": pair,
                    "reads": [],
                }
                mean_work, recover_fail = [], []
                for i, p in enumerate(pair):
                    _, _, basis, block = refs[p]
                    stock = [
                        abs(basis.conj().T @ batch[i, block]) ** 2
                        for batch in (before, after)
                    ]
                    for weights in stock:
                        require(abs(weights[0] - weights[2]) < EPS, "Unequal conjugate-rung weights")
                        require(abs(weights @ RUNGS - 1) < EPS, "Native mean differs from one rung")
                    pre, post = [observed(rng, weights) for weights in stock]
                    measured = (post[1] - pre[1]) * energy_bands[p]
                    require(measured.covers(0), "Resolved work on the original material")
                    forward, copied, terminal = energy_preserving_battery(
                        seam, n, int(sectors[p]), tuple(basis.ravel())
                    )
                    reserve_debit = [4 - b for _, b in terminal]
                    require(reserve_debit == RUNGS.tolist(), "Incorrect reserve debit")
                    work_sample, work = observed(rng, forward)
                    copy_sample, residue = observed(rng, copied)
                    unread_return, returned = observed(rng, np.array([1.0, 0.0, 0.0]))
                    require(returned.covers(0), "Unread inverse failed")
                    if n == 0:
                        require(work.covers(0) and residue.covers(0), "Idle turn changed work or refund")
                    mean_work.append(work * energy_bands[p])
                    recover_fail.append(1 - copy_sample[0] / N)
                    summary["reads"].append(
                        {
                            "before_and_after_archived_energy": [pre[0], post[0]],
                            "archived_work_interval": measured.pair(),
                            "archived_readout_total_variation": float(
                                abs(stock[0] - stock[1]).sum() / 2
                            ),
                            "cold_forward_material_and_reserve_count": work_sample,
                            "cold_copied_refund_count": copy_sample,
                            "cold_unread_refund_count": unread_return,
                            "cold_forward_work_interval": mean_work[-1].pair(),
                        }
                    )
                summary["both_cold_gain_is_resolved"] = all(
                    interval.low > 0 for interval in mean_work
                )
                summary["total_cold_work_interval"] = sum(mean_work).pair()
                summary["copied_refund_failure_rates"] = recover_fail
                tables[f"{date}/{seam}"] = summary
        resolved = sum(v["both_cold_gain_is_resolved"] for v in tables.values())
        require(resolved > 0, "No resolved two-endpoint gain")
        largest = max(tables, key=lambda k: tables[k]["total_cold_work_interval"][0])
        require(tables[largest]["total_cold_work_interval"][0] > 0, "Unresolved largest debit")
        greatest[seed] = {
            "largest_resolved_debit_setting": largest,
            "both_cold_gain_resolved_settings": resolved,
        }
        stations[seed] = {"calibrations": calibrations, "held_banks": tables}
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "archive": archive,
        "starts_per_energy_bank": N,
        "starts_per_clock_bank": calibrated.STARTS,
        "work_word_order": [[r, 4 - r] for r in range(3)],
        "scope": "fixed archived words on native centre, independent work clocks and supplied reversible reservoirs",
        "greatest": greatest,
        "stations": stations,
    }


def check_receipt(stored, regenerated):
    """Allow eigensolver roundoff only in the model's total-variation diagnostic."""
    saved, fresh = json.loads(stored), json.loads(regenerated)
    field = "archived_readout_total_variation"
    for station, run in fresh["stations"].items():
        for key, bank in run["held_banks"].items():
            old = saved["stations"][station]["held_banks"][key]
            for original, repeat in zip(old["reads"], bank["reads"], strict=True):
                a, b = original[field], repeat[field]
                require(type(a) is float and type(b) is float and abs(a - b) <= 1e-12,
                        f"Changed {field} at {station}/{key}")
                original[field] = b
    # JSON comparison also distinguishes integer detector counts from floats.
    require(json.dumps(saved, sort_keys=True, allow_nan=False) ==
            json.dumps(fresh, sort_keys=True, allow_nan=False), "Changed observer or calibration record")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    encoded = (
        json.dumps(acquire(), separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    if args.write:
        OUT.write_bytes(gzip.compress(encoded, mtime=0))
    else:
        check_receipt(gzip.decompress(OUT.read_bytes()), encoded)
    print("Verified centre words, native material energetics and refresh controls.")


if __name__ == "__main__":
    main()
