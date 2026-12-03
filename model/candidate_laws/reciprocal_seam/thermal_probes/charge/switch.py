"""Switch calibrated charge on one booked weak half and compare the receivers' records."""

import argparse
import ctypes
from hashlib import file_digest, sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import numpy as np

from model.candidate_laws.reciprocal_seam_history.source import stage_sources

from ...coupled.native import BOUNDARY_HASH
from ...experiments.neutral_current.native_preparation import (
    LEGACY_KERNEL_HASH as KERNEL_HASH, TABLE_HASH,
    build_table,
    replay_source,
)
from ...particles.source_intervention import journals


HERE = Path(__file__).resolve().parent
V3 = HERE.parents[1]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def file_hash(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


class SwitchedSource:
    """Add a local preparation to the native detector; retain its actual copy and booking code."""

    def __init__(self, work, table):
        require(file_hash(table) == TABLE_HASH, "Unexpected detector table")
        coupled = stage_sources(work)
        kernel = coupled / "coupled_run.cpp"
        require(
            file_hash(kernel) == KERNEL_HASH
            and file_hash(coupled / "boundary_closure.hpp") == BOUNDARY_HASH,
            "Unexpected production kernel",
        )
        source = replay_source(kernel.read_text())
        source = source.replace(
            "struct Run {",
            "static Id switched_owner;\nstatic int prepared_Z;\nstruct Run {",
        )
        marker = """unsigned self=choice(seed,k,54+2*arm,2);
                double correlate=table.corr(chart,trial,own,held,arm);
                bool equal=outcome(seed,k,55+2*arm,(1+correlate)/2);
                r[35+arm]=self|((equal?self:1-self)<<1);"""
        require(source.count(marker) == 1, "Weak terminal measurement has changed")
        source = source.replace(
            marker,
            """if(prepared_Z>=0 && a==switched_owner){
                    // Local replacement of the ACTIVE half only. The untouched
                    // held half has reduced density I/2 on either arm.
                    double R=-table.corr(chart,trial,own,2,arm);
                    double prob=(1.0+(2*prepared_Z-1)*R)/2.0;
                    unsigned active_plus=outcome(seed,k,54+2*arm,prob);
                    unsigned held_plus=choice(seed,k,55+2*arm,2);
                    r[35+arm]=active_plus|(held_plus<<1);
                }else{"""
            + marker
            + "}",
        )
        source += """
extern "C" void set_weak_source(Id owner,int z){switched_owner=owner;prepared_Z=z;}
extern "C" int eval_held_bits(Key seed,Key key){
    return choice(seed,key,55,2)+2*choice(seed,key,57,2);
}
extern "C" int eval_weak_click(const char* table_path, Key seed,Key key,unsigned chart,
        unsigned trial,unsigned axis,unsigned arm,unsigned z){
    static const Table table(table_path);
    double p=(1.0-(2*int(z)-1)*table.corr(chart,trial,axis,2,arm))/2.0;
    return outcome(seed,key,54+2*arm,p);
}
"""
        source_path, binary = work / "charge_run.cpp", work / "charge_run.so"
        source_path.write_text(source)
        subprocess.run(
            [
                "c++",
                "-O2",
                "-std=c++17",
                "-fPIC",
                "-shared",
                "-I",
                            source_path,
                "-o",
                binary,
            ],
            check=True,
        )
        self.lib = ctypes.CDLL(str(binary))
        self.lib.set_weak_source.argtypes = [ctypes.c_uint32, ctypes.c_int]
        self.lib.set_weak_source.restype = None
        self.lib.eval_held_bits.argtypes = [ctypes.c_uint64, ctypes.c_uint64]
        self.lib.eval_held_bits.restype = ctypes.c_int
        self.lib.replay_preparation.argtypes = [
            ctypes.c_char_p,
            ctypes.c_uint32,
            ctypes.c_uint64,
            *([ctypes.c_void_p] * 5),
        ]
        self.lib.replay_preparation.restype = ctypes.c_int
        self.lib.eval_weak_click.argtypes = [
            ctypes.c_char_p,
            ctypes.c_uint64,
            ctypes.c_uint64,
            *([ctypes.c_uint] * 5),
        ]
        self.lib.eval_weak_click.restype = ctypes.c_int
        self.table = bytes(table)

    def run(self, graph, reverse, mouths, seed, settings, owner, mode):
        self.lib.set_weak_source(owner, mode)
        out = np.empty((len(graph), 48), dtype="u1")
        arrays = (graph, reverse, mouths, settings, out)
        require(
            self.lib.replay_preparation(
                self.table, len(out), seed, *(x.ctypes.data for x in arrays)
            )
            == 0,
            "Kernel replay failed",
        )
        return out

    def clicks(self, seed, key, chart, trial, axis, z):
        return [
            self.lib.eval_weak_click(self.table, seed, key, chart, trial, axis, arm, z)
            for arm in (0, 1)
        ]


def eligible(rows, graph):
    selected = np.flatnonzero(
        (rows[:, 2] == 2) & (rows[:, 22] == 1) & ((rows[:, 34] & 3) == 2)
    )
    return selected[
        graph[selected, rows[selected, 3]] != graph[selected, rows[selected, 23]]
    ]


def complete_sphere(native, work, scheduler, level, witness):
    seed = 2026120113
    receipt = next(
        x
        for x in json.loads((V3 / "runs/manifest.json").read_text())["runs"]
        if x["level"] == level
    )
    path = V3 / "runs" / receipt["archive"]
    require(file_hash(path) == receipt["archive_sha256"], "Sphere archive differs")
    with np.load(path, allow_pickle=False) as data:
        graph, reverse, mouths = [
            np.ascontiguousarray(data[k], dtype=d)
            for k, d in (("neighbors", "<u4"), ("reverse", "u1"), ("mouths", "u1"))
        ]
        reference, history = data["primary_rows"], data["first_receipts"]
    n = len(graph)
    geometry = SimpleNamespace(graph=graph, reverse=reverse)
    config = np.full((n, 4), -1, dtype=np.int16)

    def replay(settings, source, arm):
        return native.run(graph, reverse, mouths, seed, settings, source, arm)

    baseline = replay(config, 0, -1)
    require(
        np.array_equal(baseline, reference)
        and np.array_equal(journals(geometry, baseline, scheduler, work)[0], history),
        "Baseline differs from the archived whole sphere",
    )
    studies = []
    for source in map(int, eligible(baseline, graph)):
        route, forming = int(baseline[source, 23]), int(baseline[source, 3])
        receiver, partner = map(int, (graph[source, route], graph[source, forming]))
        back = int(reverse[source, route])
        for background in ("archived_preparation", "one_formed_pair"):
            settings = config.copy()
            if background == "one_formed_pair":
                settings[:, 0] = 1
                settings[[source, partner], 0] = reference[[source, partner], 0]
            settings[source, 1] = 0  # parked native pulse in every arm
            untreated, off, on, sham = (
                replay(settings, source, bit) for bit in (-1, 1, 0, 1)
            )
            require(np.array_equal(sham, off), "Neutral preparation failed sham")
            if level == 1 and source == 25 and background == "archived_preparation":
                witness.update(neutral=off, charged=on)
            require(
                untreated[source, 2] == 2
                and untreated[source, 22] == 1
                and untreated[source, 3] == forming
                and untreated[source, 23] == route,
                "Route changed in control",
            )
            reads = [int(rows[receiver, 37 + back]) for rows in (off, on)]
            require(
                [w & 1 for w in reads] == [1, 0],
                "Local calibrated positive control failed",
            )
            for bit, rows, word in zip((1, 0), (off, on), reads):
                clicks = native.clicks(seed, source, int(rows[source, 24]), 0, 2, bit)
                require(
                    [int(rows[source, k]) & 1 for k in (35, 36)] == clicks
                    and word == 16 + 2 * clicks[0] + clicks[1],
                    "One-booking evaluator differs from full local run",
                )
            require(
                off[partner, 46] == on[partner, 46],
                "Disconnected partner's reading changed",
            )
            changed = np.any(on != off, axis=1)
            changed_rows = np.flatnonzero(changed).tolist()
            require(
                changed_rows == sorted([source, receiver]),
                "Unexpected material response",
            )

            h_off = journals(geometry, off, scheduler, work)[0]
            h_on = journals(geometry, on, scheduler, work)[0]
            require(
                np.array_equal(h_off, h_on),
                "A sealed journal detected the charge switch",
            )
            tags = h_off[:, source]
            visible = tags != 65535
            hops = tags >> 4
            shell = {}
            for distance in np.unique(hops[visible]):
                group = visible & (hops == distance)
                shell[int(distance)] = {
                    "receivers": int(group.sum()),
                    "changed_material_rows": int((group & changed).sum()),
                    "native_clock_appointments": int((group & (off[:, 22] == 1)).sum()),
                    "changed_clock_hands": int(
                        np.count_nonzero(off[group, 33] != on[group, 33])
                    ),
                }
            require(
                int(hops[receiver]) == 1,
                "Booked positive control outside first enrolled shell",
            )
            # A separate conserved sharp-load control swaps the original complementary loads.
            # Compare tagged source receipts even if the formation pairing changes elsewhere.
            load_sham = settings.copy()
            load_sham[[source, partner], 0] = reference[[partner, source], 0].tolist()
            sharp = replay(load_sham, source, -1)
            h_sharp = journals(geometry, sharp, scheduler, work)[0]
            if level == 1 and source == 25 and background == "archived_preparation":
                witness["sharp_swap_receipts"] = h_sharp
                witness["sharp_swap_rows"] = sharp
            require(
                np.array_equal(visible, h_sharp[:, source] != 65535)
                and np.array_equal(h_sharp[visible, source] >> 4, hops[visible])
                and np.all(
                    ((h_sharp[visible, source] >> 2) & 3) != ((tags[visible] >> 2) & 3)
                ),
                "Fixed-load propagation control failed",
            )
            studies.append(
                {
                    "source": source,
                    "forming_partner": partner,
                    "booked_receiver": receiver,
                    "background": background,
                    "pre_terminal_formed_pairs": int(
                        np.count_nonzero(off[:, 2] == 2) // 2
                    ),
                    "source_receiver_codes_neutral_then_charged": [0, -1],
                    "receiver_words": reads,
                    "source_active_corrected_bits": [
                        int(x[source, 36]) & 1 for x in (off, on)
                    ],
                    "source_active_raw_bits": [
                        int(x[source, 35]) & 1 for x in (off, on)
                    ],
                    "source_chart": int(off[source, 24]),
                    "held_partner_bits_in_both_arms": int(off[partner, 46]),
                    "changed_material_owners": changed_rows,
                    "changed_sham_material_owners": int(
                        np.any(sham != off, axis=1).sum()
                    ),
                    "changed_complete_journals": int(
                        np.any(h_on != h_off, axis=1).sum()
                    ),
                    "sealed_receivers": n,
                    "reachable_source_receivers": int(visible.sum()),
                    "receivers_reading_changed_sharp_load_control": int(
                        np.count_nonzero(h_sharp[:, source] != tags)
                    ),
                    "unreachable_material_changes": int(
                        np.count_nonzero(~visible & changed)
                    ),
                    "distance_shells": shell,
                }
            )
    require(studies, "Sphere has no eligible weak stock")
    return {
        "level": level,
        "seed": seed,
        "native_archive_sha256": receipt["archive_sha256"],
        "owners": n,
        "bookings": studies,
    }


def all_deliveries(data, changed_book=None):
    """Re-issue registered outgoing detector observations to their actual receiving slots."""
    rows, graph, reverse = [
        data[name] for name in ("rows.u8", "neighbors.u32", "reverse.u8")
    ]
    copies = np.full((len(rows), 5), 255, dtype="u1")
    for start in range(0, len(rows), 1 << 18):
        block = rows[start : start + (1 << 18)]
        sources = start + np.flatnonzero(block[:, 22] == 1)
        records = rows[sources]
        formed = records[:, 2] == 2
        receiver = graph[sources, records[:, 23]]
        incoming_slot = reverse[sources, records[:, 23]]
        raw = np.where(formed, records[:, 35] & 1, records[:, 31])
        corrected = np.where(formed, records[:, 36] & 1, records[:, 32])
        if changed_book is not None:
            source, new_clicks, held_bits = changed_book
            raw[sources == source], corrected[sources == source] = new_clicks
        copies[receiver, incoming_slot] = np.where(formed, 16, 8) + 2 * raw + corrected
        donors, r = sources[formed], records[formed]
        held = graph[donors, r[:, 3]]
        outcome = (r[:, 35] >> 1) + (r[:, 36] & 2)
        if changed_book is not None:
            outcome[donors == changed_book[0]] = held_bits
        copies[held, 3], copies[held, 4] = r[:, 34] >> 2, outcome
    return copies


def regional_delivery_test(data, receipt, native, bookings):
    journal = V3 / "runs/level202-r3000" / receipt["journal"]
    require(
        file_hash(journal) == receipt["journal_file_sha256"], "Central journal changed"
    )
    rows, graph, keys, core = [
        data[k] for k in ("rows.u8", "neighbors.u32", "keys.u64", "core-mask.u8")
    ]
    with np.load(journal, allow_pickle=False) as archive:
        codes = archive["port_and_load"]
        offsets = np.cumsum(archive["offset_delta"], dtype="<u8")
        ranks = np.cumsum(archive["version_delta"], dtype="<i4")
    addresses = keys[bookings]
    where = np.searchsorted(offsets, addresses)
    seen = np.flatnonzero(
        (where < len(offsets))
        & (offsets[np.minimum(where, len(offsets) - 1)] == addresses)
    )
    pick = seen[np.argmin(ranks[where[seen]])]
    origin = int(bookings[pick])
    j = int(where[pick])
    dest = int(graph[origin, rows[origin, 23]])
    rank = int(ranks[j])
    require(
        int(codes[j] % 4) == int(rows[origin, 0]) and rank > 1,
        "Unexpected central witness",
    )
    central_key = int(receipt["observer_native_address"]) - int(
        receipt["key_offset_base"]
    )
    centre = int(np.searchsorted(keys, central_key))
    require(
        keys[centre] == central_key and core[centre] == 1, "Central observer missing"
    )
    del offsets, ranks, codes
    actual = all_deliveries(data)
    mask = core != 0
    require(
        np.array_equal(actual[mask, :3], rows[mask, 37:40])
        and np.array_equal(actual[mask, 3:], rows[mask, 45:47]),
        "Reassembled original detector copies differ",
    )
    registered_receipts = int(np.count_nonzero(actual[mask, :3] != 255))
    registered_held = int(np.count_nonzero(actual[mask, 4] != 255))
    del actual
    seed, key, chart = receipt["base_seed"], int(keys[origin]), int(rows[origin, 24])
    held_bits = native.lib.eval_held_bits(seed, key)
    off, on = [
        all_deliveries(
            data, (origin, native.clicks(seed, key, chart, 0, 2, z), held_bits)
        )
        for z in (1, 0)
    ]
    changed = np.flatnonzero(mask & np.any(on != off, axis=1))
    require(changed.tolist() == [dest], "Unexpected extra receiving station")
    return {
        "reporting_observers_checked": int(mask.sum()),
        "original_incoming_active_copies_rebuilt": registered_receipts,
        "original_held_partner_copies_rebuilt": registered_held,
        "visible_eligible_origins": len(seen),
        "selected_source_key_offset": key,
        "selected_receiver_key_offset": int(keys[dest]),
        "central_key_offset": central_key,
        "central_version_of_source_sharp_report": rank,
        "central_observed_sharp_load_in_both_arms": int(rows[origin, 0]),
        "core_receivers_with_changed_incoming_or_held_copy": int(len(changed)),
        "central_incoming_and_held_bytes_off": off[centre].tolist(),
        "central_incoming_and_held_bytes_on": on[centre].tolist(),
        "central_journal_input_preserved": "Both source initial load and enrollment are identical between charge treatments.",
    }


def safe_zone(native, folder):
    from ...openwave.row_09.witnessed_pair import read_inputs

    receipt = json.loads((V3 / "runs/level202-r3000/level202-central.json").read_text())
    data, digests = read_inputs(folder, receipt)
    rows, graph, reverse, keys, core = [
        data[k]
        for k in ("rows.u8", "neighbors.u32", "reverse.u8", "keys.u64", "core-mask.u8")
    ]
    select = np.flatnonzero(
        (core == 1)
        & (rows[:, 2] == 2)
        & (rows[:, 22] == 1)
        & ((rows[:, 34] & 3) == 2)
        & (rows[:, 29] == 0)
    )
    source_counts = [0, 0]
    differences = [0, 0]
    corrected_failures = 0
    example = None
    bookings = []
    for a in map(int, select):
        route, formation = int(rows[a, 23]), int(rows[a, 3])
        b, h = map(int, (graph[a, route], graph[a, formation]))
        if b == h or core[b] != 1 or core[h] != 1:
            continue
        bookings.append(a)
        back = int(reverse[a, route])
        require(int(graph[b, back]) == a, "Nonreciprocal source")
        observed = int(rows[b, 37 + back])
        require(
            observed == 16 + 2 * (int(rows[a, 35]) & 1) + (int(rows[a, 36]) & 1)
            and rows[h, 46] == ((int(rows[a, 35]) >> 1) + (int(rows[a, 36]) & 2)),
            "Original measurement copies differ",
        )
        source_counts[observed & 1] += 1
        off, on = [
            native.clicks(receipt["base_seed"], int(keys[a]), int(rows[a, 24]), 0, 2, z)
            for z in (1, 0)
        ]
        for arm in (0, 1):
            differences[arm] += int(off[arm] != on[arm])
        corrected_failures += int([off[1], on[1]] != [1, 0])
        if example is None:
            example = {
                "source_key_offset": int(keys[a]),
                "partner_key_offset": int(keys[h]),
                "receiver_key_offset": int(keys[b]),
                "actual_receiver_word": observed,
                "predicted_receiver_words_neutral_charged": [
                    16 + 2 * x[0] + x[1] for x in (off, on)
                ],
            }
    require(
        sum(source_counts) > 0 and corrected_failures == 0,
        "Safe-zone charge control failed",
    )
    return {
        "input_sha256": digests,
        "earliest_possible_halo_version": receipt["first_halo_version"],
        "scope": "Conditional new trials on certified original idle bookings. Multi-hop responses on this slice follow from the unchanged service rules.",
        "distinct_certified_idle_receiver_Z_bookings": sum(source_counts),
        "archived_charged_neutral_outcomes": source_counts,
        "new_preparation_changed_raw_corrected_receiver_counts": differences,
        "failed_corrected_control_count": corrected_failures,
        "example": example,
        "regional_delivery": regional_delivery_test(data, receipt, native, bookings),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("safe_zone_material", type=Path)
    cli.add_argument("--tables", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    with TemporaryDirectory() as scratch:
        work = Path(scratch)
        witness = {}
        table = args.tables or build_table(work)
        native = SwitchedSource(work, table)
        s = work / "scheduled"
        subprocess.run(
            ["c++", "-O3", "-std=c++17", V3 / "runs/scheduled.cpp", "-o", s], check=True
        )
        result = {
            "law": "Reciprocal Seam v3",
            "preparation": "Local replacement of active weak half by a Z eigenstate. Held half remains maximally mixed.",
            "kernel_sha256": KERNEL_HASH,
            "boundary_sha256": BOUNDARY_HASH,
            "table_sha256": TABLE_HASH,
            "complete_spheres": [
                complete_sphere(native, work, s, level, witness) for level in (1, 3)
            ],
            "level202_conditional_bookings": safe_zone(native, args.safe_zone_material),
            "level1_witness_array_sha256": {
                name: sha256(array.tobytes()).hexdigest()
                for name, array in witness.items()
            },
        }
    record = json.dumps(result, indent=2) + "\n"
    if args.verify:
        require(
            record == (HERE / "results.json").read_text(),
            "Thermal probe receipt differs",
        )
        with np.load(HERE / "level1-switched-rows.npz", allow_pickle=False) as saved:
            require(
                all(
                    np.array_equal(saved[name], data) for name, data in witness.items()
                ),
                "Source switch witness differs",
            )
    else:
        np.savez_compressed(HERE / "level1-switched-rows.npz", **witness)
        print(record, end="")
