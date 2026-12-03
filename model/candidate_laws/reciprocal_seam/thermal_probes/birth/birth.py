"""Charge-balanced preparation at an actual strict pair birth on each complete small sphere."""

import argparse
import ctypes
from collections import Counter
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import numpy as np

from model.candidate_laws.reciprocal_seam_history.source import stage_sources
from ..charge.switch import (
    BOUNDARY_HASH,
    KERNEL_HASH,
    TABLE_HASH,
    V3,
    build_table,
    file_hash,
    replay_source,
    require,
)
from ...particles.source_intervention import journals

HERE = Path(__file__).resolve().parent


class BirthInstrument:
    def __init__(self, work, table):
        coupled = stage_sources(work)
        kernel = coupled / "coupled_run.cpp"
        require(
            file_hash(kernel) == KERNEL_HASH
            and file_hash(coupled / "boundary_closure.hpp") == BOUNDARY_HASH
            and file_hash(table) == TABLE_HASH,
            "Unexpected native source or table",
        )
        source = replay_source(kernel.read_text())
        born = "++strict;status=1;x[1]=y[1]=1;x[2]=y[2]=2;x[3]=s;y[3]=t;"
        record = "x[4+s]=before|(other<<2)|(status<<4);"
        axes = "r[34]=own+4*held;"
        start = "unsigned self=choice(seed,k,54+2*arm,2);"
        read = """if (a == target_active && launch_active >= 0) {
                    if (partner != target_held || formed_count != 1 || launch_active + launch_held != 1)
                        throw std::runtime_error("Prepared original pair not present at readout");
                    // Native singlet correlation equals minus the active rotation's
                    // own,Z entry. The parked original partner has identity evolution.
                    double R = -table.corr(chart,trial,own,2,arm);
                    double p1 = (1.0+(2*launch_active-1)*R)/2.0;
                    double p2 = held == 2 ? launch_held : 0.5;
                    r[35+arm] = outcome(seed,k,54+2*arm,p1) | (outcome(seed,k,55+2*arm,p2)<<1);
                    continue;
                }"""
        replacements = [
            (
                "struct Run {",
                (HERE / "balanced_birth.hpp").read_text() + "\nstruct Run {",
            ),
            (born, born + "witness_birth(a,b);"),
            (record, "witness_later(a,b,status);" + record),
            (axes, "if (a == target_active && force_zz) { own=2; held=2; }" + axes),
            (start, read + "\n" + start),
        ]
        for key, value in replacements:
            require(source.count(key) == 1, "Kernel hook changed: " + key)
            source = source.replace(key, value)
        path = work / "birth.cpp"
        binary = work / "birth.so"
        path.write_text(source)
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-O2",
                "-shared",
                "-fPIC",
                "-I",
                str(coupled),
                str(path),
                "-o",
                str(binary),
            ],
            check=True,
        )
        self.lib = ctypes.CDLL(str(binary))
        self.table = bytes(table)
        self.lib.configure_birth.argtypes = [
            ctypes.c_uint32,
            ctypes.c_uint32,
            ctypes.c_int,
            ctypes.c_int,
        ]
        self.lib.configure_birth.restype = None
        self.lib.read_birth.argtypes = [ctypes.c_void_p]
        self.lib.read_birth.restype = None
        self.lib.replay_preparation.argtypes = [
            ctypes.c_char_p,
            ctypes.c_uint32,
            ctypes.c_uint64,
            *([ctypes.c_void_p] * 5),
        ]
        self.lib.replay_preparation.restype = ctypes.c_int

    def replay(self, graph, reverse, mouths, seed, settings, active, held, z, zz):
        self.lib.configure_birth(active, held, z, zz)
        rows = np.empty((len(graph), 48), dtype="u1")
        args = (graph, reverse, mouths, settings, rows)
        require(
            self.lib.replay_preparation(
                self.table, len(graph), seed, *(a.ctypes.data for a in args)
            )
            == 0,
            "Native replay failed",
        )
        audit = np.zeros(3, dtype="<u4")
        self.lib.read_birth(audit.ctypes.data)
        return rows, audit.tolist()


def later(rows, graph, a, b):
    r = rows[a]
    depths = r[8:14:2].astype(int) + 256 * r[9:14:2].astype(int)
    slot = int(np.where(graph[a] == b)[0][0])
    formed = int(depths[slot])
    require(formed > 0 and r[4 + slot] >> 4 == 1, "No native birth")
    return formed, [int(graph[a, s]) for s in np.argsort(depths) if depths[s] > formed]


def sphere(native, work, exe, spec):
    path = V3 / "runs" / spec["archive"]
    require(file_hash(path) == spec["archive_sha256"], "Native archive mismatch")
    with np.load(path, allow_pickle=False) as a:
        g, rev, mouths = [
            np.ascontiguousarray(a[k], dtype=d)
            for k, d in (("neighbors", "<u4"), ("reverse", "u1"), ("mouths", "u1"))
        ]
        original, receipt = a["primary_rows"], a["first_receipts"]
    geom = SimpleNamespace(graph=g, reverse=rev)
    inputs = np.full((len(g), 4), -1, dtype="<i2")

    def run(active, held, z, zz):
        return native.replay(g, rev, mouths, spec["seed"], inputs, active, held, z, zz)

    base, _ = run(2**32 - 1, 2**32 - 1, -1, False)
    require(np.array_equal(base, original), "Native run changed without instrument")
    checked, commits = journals(geom, base, exe, work)
    require(
        np.array_equal(checked, receipt), "Scheduler differs from registered histories"
    )
    del checked
    forms = np.flatnonzero((base[:, 22] == 1) & (base[:, 2] == 2))
    candidates = forms[g[forms, base[forms, 23]] != g[forms, base[forms, 3]]]
    pools = Counter()
    by_distance = Counter()
    examples = []
    untouched_rows = 0
    first = True
    for active in map(int, candidates):
        held, third = map(
            int, (g[active, base[active, 3]], g[active, base[active, 23]])
        )
        back = int(rev[active, base[active, 23]])
        inputs[active, 1] = 0  # Park the clocked port stroke, in every comparison.
        control, trace = run(active, held, -1, True)
        neutral, t1 = run(active, held, 1, True)
        charged, t2 = run(active, held, 0, True)
        sham, t3 = run(active, held, 1, True)
        require(
            np.array_equal(neutral, sham) and trace == t1 == t2 == t3,
            "Replication failed",
        )
        depth, live1 = later(base, g, active, held)
        depth2, live2 = later(base, g, held, active)
        require(
            depth == depth2 and trace == [1, len(live1), len(live2)],
            "Actual birth or contact chronology mismatch",
        )
        require(
            control[active, 34] == 10
            and ((control[active, 36] & 1) != (control[active, 36] >> 1)),
            "Ordinary singlet ZZ control fails",
        )
        output_bits = []
        for rows in (neutral, charged):
            word = int(rows[third, 37 + back])
            passive = int(rows[held, 46])
            joint = int(rows[active, 36])
            pair = (word & 1, passive >> 1)
            require(
                pair == (joint & 1, joint >> 1)
                and sum(pair) == 1
                and rows[held, 45] == 2,
                "Discrepant total charge or receiver copies",
            )
            require(
                np.array_equal(rows[:, :22], base[:, :22])
                and np.array_equal(rows[:, 22:29], base[:, 22:29])
                and np.array_equal(rows[:, 33], control[:, 33]),
                "Changed enrollment, primary loads, booking or clock hand",
            )
            output_bits.append(list(pair))
        require(
            output_bits == [[1, 0], [0, 1]],
            "A direct receiver failed to distinguish the orientations",
        )
        changed = np.any(neutral != charged, axis=1)
        require(
            np.flatnonzero(changed).tolist() == sorted((active, held, third)),
            "Unexpected changed material",
        )
        # The complete material fields above include every input to the enrolled
        # journal. Once per level execute each switched arm all the way to every seal;
        # on later births compare every scheduler input to those already executed.
        require(
            np.array_equal(neutral[:, 0], base[:, 0])
            and np.array_equal(neutral[:, 7], base[:, 7])
            and np.array_equal(charged[:, 0], base[:, 0])
            and np.array_equal(charged[:, 7], base[:, 7]),
            "Changed journal input",
        )
        if first:
            for rows in (neutral, charged):
                rec, nc = journals(geom, rows, exe, work)
                require(
                    np.array_equal(rec, receipt) and nc == commits,
                    "Switched history differs",
                )
                del rec
            first = False
        distances = receipt[:, active]
        reachable = distances != 65535
        hops = distances >> 4
        independ = (base[:, 22] == 1) & (
            ~np.isin(np.arange(len(g)), (active, held, third))
        )
        remote = reachable & (hops >= 2)
        probes = remote & independ
        require(not changed[probes].any(), "Remote material changed")
        for d in np.unique(hops[probes]):
            by_distance[int(d)] += int(np.count_nonzero(probes & (hops == d)))
        pools.update(
            {
                "birth_count": 1,
                "births_with_later_enrolled_contact": int(bool(live1 or live2)),
                "later_direct_contacts_on_pair_ends": len(live1) + len(live2),
                "reachable_remote_station_trials": int(remote.sum()),
                "reachable_remote_independent_bookings": int(probes.sum()),
                "changed_independent_remote_bookings": int(changed[probes].sum()),
                "remote_independent_weak_Z_bookings": int(
                    (probes & (base[:, 2] == 2) & ((base[:, 34] & 3) == 2)).sum()
                ),
                "changed_complete_journals": 0,
            }
        )
        untouched_rows += int((~changed).sum())
        examples.append(
            {
                "active": active,
                "held": held,
                "third": third,
                "strict_contact_dependency_rank": depth,
                "subsequent_enrolled_other_stations_active_then_held": [live1, live2],
                "corrected_active_receiver_and_held_Q_over_e": [
                    [q - 1 for q in pair] for pair in output_bits
                ],
                "farthest_independently_booked_receiver": int(hops[probes].max())
                if probes.any()
                else None,
            }
        )
        inputs[active, 1] = -1
    require(examples, "No independent received stock on this whole sphere")
    return {
        "level": spec["level"],
        "owners": len(g),
        "sealed_observers_per_scheduled_run": len(g),
        "productive_commits_per_scheduled_run": commits,
        "full_untreated_and_switched_journal_replays": 3,
        "complete_history_digest_input": spec["archive_sha256"],
        "formed_source_bookings_total": len(forms),
        "counts_across_distinct_bookings": dict(pools),
        "unchanged_station_records_across_switches": untouched_rows,
        "independent_remote_bookings_by_enrolled_distance": dict(
            sorted(by_distance.items())
        ),
        "births": examples,
    }


def charge_conservation():
    # Ordered basis UU, UL, LU, LL. Rotations within the one-charged sector
    # take the native original singlet to the two requested product inputs.
    charge = np.diag([0, -1, -1, -2])
    singlet = np.array([0, 1, -1, 0]) / np.sqrt(2)
    for sign, target in [(1, [0, 1, 0, 0]), (-1, [0, 0, -1, 0])]:
        pulse = np.eye(4)
        pulse[1:3, 1:3] = np.array([[1, -sign], [sign, 1]]) / np.sqrt(2)
        require(
            np.allclose(pulse.T @ pulse, np.eye(4), atol=1e-15, rtol=0)
            and np.array_equal(charge @ pulse, pulse @ charge)
            and np.allclose(pulse @ singlet, target, atol=1e-15, rtol=0),
            "Birth preparation violates the registered total code charge",
        )
    return {
        "full_two_stock_basis_Q_over_e": [0, -1, -1, -2],
        "singlet_to_orientations_rotation_angles": ["+pi/4", "-pi/4"],
        "commutator_with_total_Q_exact_zero": True,
    }


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--tables", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    specs = json.loads((V3 / "runs/manifest.json").read_text())["runs"]
    with TemporaryDirectory() as scratch:
        work = Path(scratch)
        table = args.tables or build_table(work)
        native = BirthInstrument(work, table)
        exe = work / "scheduled"
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                str(V3 / "runs/scheduled.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        result = {
            "preparation": "At the enrolled strict formation callback, prepare (upper,lower) or (lower,upper) on the two new stocks. Total calibrated Q/e equals -1.",
            "counterfactual_apparatus": "Charge-conserving joint preparation with parked port pulse and registered weak Z analyzers at both ends; primary Book, routing, detector copies and versioned journal are native.",
            "kernel_sha256": KERNEL_HASH,
            "table_sha256": TABLE_HASH,
            "boundary_sha256": BOUNDARY_HASH,
            "preparation_unitary": charge_conservation(),
            "complete_spheres": [sphere(native, work, exe, s) for s in specs],
        }
    serial = json.dumps(result, indent=2) + "\n"
    if args.verify:
        require(
            serial == (HERE / "results.json").read_text(),
            "Different birth-probe result",
        )
    else:
        print(serial, end="")


if __name__ == "__main__":
    main()
