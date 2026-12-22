"""Recover native comparison words from independent archived correspondents."""

import argparse
from collections import Counter
from contextlib import ExitStack
import gzip
import json
import os
from pathlib import Path

import numpy as np

from ....observer_atlas.smart_batch.records import digest
from ..controller_word_refresh import __main__ as recorded
from ..native_refresh_work import __main__ as center

HERE = Path(__file__).parent
RECEIPT = HERE / "records.json.gz"
LEVEL = 13
SWEEPS = 4
CORE_RADIUS = 1
TOTAL_OWNERS = 20 * 4**LEVEL


def usb_addresses():
    # Fixed strata over the full address space, plus the enrolled local
    # charge-lender endpoints. Select addresses before reading any byte.
    owners = {185, 187, 138, 1642, 1643}
    owners.update((2 * i + 1) * TOTAL_OWNERS // 192 for i in range(96))
    return sorted(owners)


def usb_capture(cfg, source):
    chosen = usb_addresses()
    archive_names = ("gates", "external", "external2")
    registered = Path(center.formation.__file__).with_name("manifest.json")
    assert (source / "manifest.json").read_bytes() == registered.read_bytes()
    assert (source / "protocol.json").read_bytes() == center.PROTOCOL.read_bytes()
    visiting = set(chosen)
    visiting.update(
        center.formation.peer(cfg, LEVEL, a, k)[0] for a in chosen for k in range(3)
    )
    with ExitStack() as stack:
        streams = [
            stack.enter_context((source / f"L{LEVEL}.{name}").open("rb"))
            for name in archive_names
        ]
        for f in streams:
            assert os.fstat(f.fileno()).st_size == 3 * TOTAL_OWNERS
        rows = {}
        for a in sorted(visiting):
            row = [os.pread(f.fileno(), 3, 3 * a) for f in streams]
            assert all(len(buf) == 3 for buf in row)
            rows[str(a)] = [buf.hex() for buf in row]
    return rows


def legacy_recovery(cfg, payload):
    chosen = usb_addresses()
    links = set()
    measures = {n: Counter() for n in ("first_sweep", "second_sweep")}
    for a in chosen:
        for k in range(3):
            b, t = center.formation.peer(cfg, LEVEL, a, k)
            assert center.formation.peer(cfg, LEVEL, b, t) == (a, k)
            key = tuple(sorted((a, b)))
            if key in links:
                continue
            links.add(key)
            ae, be = [list(map(bytes.fromhex, payload[str(owner)])) for owner in (a, b)]
            ga, gb = ae[0][k], be[0][t]
            assert ga == ((gb & 15) << 4) + (gb >> 4)
            for j, name in enumerate(measures, 1):
                x, y = ae[j][k], be[j][t]
                shared = (x & 15) == (y & 15)
                assert shared
                measures[name]["shared_four_bit_word_recoveries"] += int(shared)
                measures[name]["whole_same_byte"] += int(x == y)
                measures[name]["distinct_endpoint_detector_fields"] += int(
                    (x >> 4) != (y >> 4)
                )
                measures[name]["comparison_condition_was_ambiguous_by_popcount"] += int(
                    0 < (x & 15).bit_count() < 4
                )
    assert all(v["distinct_endpoint_detector_fields"] > 0 for v in measures.values())
    return {
        "level": LEVEL,
        "fixed_seed_addresses": chosen,
        "enrolled_links": len(links),
        "measurements": {n: dict(row) for n, row in measures.items()},
    }


def wide_recovery(cfg):
    with np.load(recorded.WIDE, allow_pickle=False) as wide:
        ids = tuple(map(int, wide["owners"]))
        index = {a: j for j, a in enumerate(ids)}
        banks = wide["sign_banks"]
        clicks = wide["click_words"]
    groups = Counter()
    links = []
    for a, i in index.items():
        partners = 0
        for k in range(3):
            b, t = center.formation.peer(cfg, 202, a, k)
            if b not in index:
                continue
            j = index[b]
            partners += 1
            assert center.formation.peer(cfg, 202, b, t) == (a, k)
            if a < b:
                left = banks[:, i, 30 + k]
                right = banks[:, j, 30 + t]
                np.testing.assert_array_equal(left, right)
                # Hide one working word per appointment. Read its surviving
                # peer copy and separately compare a shifted read attempt.
                links.append((i, k, j, t))
        groups[partners] += 1
    i, k, j, t = np.array(links).T
    direct = banks[:, i, 30 + k]
    peer = banks[:, j, 30 + t]
    paired = np.where(np.arange(len(links))[None, :] % 2, direct, peer)
    genuine = np.where(np.arange(len(links))[None, :] % 2, peer, direct)
    np.testing.assert_array_equal(paired, genuine)
    shifted = int(np.count_nonzero(direct[1:] == peer[:-1]))
    reset = direct ^ peer
    assert not reset.any()
    np.testing.assert_array_equal(reset ^ peer, direct)
    nominal_times = banks.shape[0]
    count = np.array([int(x).bit_count() for x in direct.ravel()])
    assert len(links) == 576 and nominal_times == 48
    assert sum(groups.values()) == len(ids)
    return (
        {
            "sha256": digest(recorded.WIDE),
            "owners": len(ids),
            "sweeps": nominal_times,
            "reciprocal_enrolled_links": len(links),
            "matched_gateway_words": int(direct.size),
            "peer_recoveries": int(np.count_nonzero(paired == genuine)),
            "unrecoverable_from_count_on_both_copy_loss": int(
                np.count_nonzero((count > 0) & (count < 8))
            ),
            "shifted_appointment_equal": shifted,
            "shifted_appointment_comparisons": int(direct[1:].size),
            "owner_counts_by_number_of_available_correspondents": dict(
                sorted(groups.items())
            ),
            "unavailable_outside_gateway_aperture_words": nominal_times
            * sum(n * (3 - k) for k, n in groups.items()),
        },
        ids,
        banks,
        clicks,
    )


def replay_selected_internal(cfg, ids, banks, clicks):
    sim = center.formation
    document = json.loads(center.CENTER.read_bytes())
    owner = int(document["run"]["center"])
    public = sim.wide_draws(202)
    ring = sim.build_slice(
        cfg, 202, owner, CORE_RADIUS + SWEEPS, sim.certified_gateways(cfg, 202)
    )
    core = sim.evolve(ring, 202, CORE_RADIUS, SWEEPS, public)
    by_address = [ids.index(a) for a in core["owners"]]
    np.testing.assert_array_equal(core["sign_banks"], banks[:SWEEPS, by_address])
    np.testing.assert_array_equal(core["click_words"], clicks[:SWEEPS, by_address])
    own = core["owners"].index(owner)
    held = np.array([v["sign_banks"] for v in document["owners"][0]["history"][:48]])
    np.testing.assert_array_equal(held, banks[:, ids.index(owner)])
    j, word = next(
        (j, int(w))
        for j, w in enumerate(core["sign_banks"][0, own, :30])
        if int(w).bit_count() == 4
    )
    minus = next(i for i in range(8) if word & (1 << i))
    plus = next(i for i in range(8) if not word & (1 << i))
    expected = {
        "same_count": word ^ (1 << minus) ^ (1 << plus),
        "above_saturation": word | (1 << plus),
    }
    states = {}
    for label, alternative in expected.items():

        def draw(sweep, family, slot, owners, num):
            result = public(sweep, family, slot, owners, num)
            if (sweep, family, slot) == (0, sim.INTERNAL, j):
                row = owners.index(owner)
                if label == "same_count":
                    result[row, [minus, plus]] = result[row, [plus, minus]]
                else:
                    # There was at least one negative on this same contact,
                    # so moving this draw below threshold is an eligible bit.
                    result[row, plus] = 0.0
            return result

        modified = sim.evolve(ring, 202, CORE_RADIUS, SWEEPS, draw)
        differences = np.argwhere(core["sign_banks"] != modified["sign_banks"])
        np.testing.assert_array_equal(differences, [[0, own, j]])
        np.testing.assert_array_equal(core["click_words"], modified["click_words"])
        assert modified["sign_banks"][0, own, j] == alternative
        edge = sim.mv.LABELLING[j]
        np.testing.assert_array_equal(
            sim.rotation(*edge, word.bit_count()),
            sim.rotation(*edge, alternative.bit_count()),
        )
        states[label] = {
            "modified_byte": alternative,
            "modified_negative_count": alternative.bit_count(),
            "all_other_replayed_words_equal": True,
            "all_detector_bits_equal": True,
        }
    return {
        "centre_archive_sha256": digest(center.CENTER),
        "source_appointment": {
            "seam": j,
            "sweep": 1,
            "original_byte": word,
            "negative_count": 4,
        },
        "core_owners": len(core["owners"]),
        "sweeps": SWEEPS,
        "archived_comparison_bits_replayed": int(core["sign_banks"].size * 8),
        "archived_terminal_bits_replayed": int(core["click_words"].size * 12),
        "paired_controls": states,
    }


def run(usb=None, stored=None):
    cfg = center.formation.read_protocol(center.PROTOCOL)
    usb_rows = usb_capture(cfg, usb) if usb else stored
    assert usb_rows is not None
    legacy = legacy_recovery(cfg, usb_rows)
    wide, ids, banks, clicks = wide_recovery(cfg)
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "registered_protocol_sha256": digest(center.PROTOCOL),
        "archived_level13_sample": usb_rows,
        "level13_recovery": legacy,
        "level202_recovery": wide,
        "local_internal_control": replay_selected_internal(cfg, ids, banks, clicks),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--archive", type=Path)
    opts = parser.parse_args()
    old = gzip.decompress(RECEIPT.read_bytes()) if RECEIPT.exists() else None
    if not opts.archive and old is None:
        parser.error("initial capture needs --archive")
    sample = None if opts.archive else json.loads(old)["archived_level13_sample"]
    receipt = (
        json.dumps(run(opts.archive, sample), separators=(",", ":"), allow_nan=False)
        + "\n"
    ).encode()
    if opts.write:
        RECEIPT.write_bytes(gzip.compress(receipt, mtime=0))
    else:
        assert receipt == old
    print("Verified reciprocal record custody and matched downstream replay.")


if __name__ == "__main__":
    main()
