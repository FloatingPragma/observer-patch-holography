"""Recount all selected Level 1 paths from the separate full-preparation reader."""

from itertools import combinations
import json
import os
import shutil
from tempfile import TemporaryDirectory
from pathlib import Path
import unittest
from unittest.mock import patch

from model.candidate_laws.reciprocal_seam.coupled.coupled_decode import decode_record
from model.candidate_laws.reciprocal_seam.coupled.native import calibrated_table
from model.candidate_laws.reciprocal_seam.experiments.neutral_current.native_preparation import (
    NativePreparation,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.causal_stationarity.guard_reference import (
    native_paths,
)


def joined_paths(graph):
    """Pair disjoint outer edges, joining their inner ends directly or via a common owner."""
    neighbors = [set(map(int, row)) for row in graph]
    edges = [(a, b) for a, peers in enumerate(neighbors) for b in sorted(peers) if a < b]
    paths = []
    for left, right in combinations(edges, 2):
        used = {*left, *right}
        if len(used) != 4:
            continue
        for outer_a, a in (left, left[::-1]):
            for b, outer_b in (right, right[::-1]):
                joins = [()] if b in neighbors[a] else []
                joins.extend((center,) for center in (neighbors[a] & neighbors[b]) - used)
                for middle in joins:
                    path = (outer_a, a, *middle, b, outer_b)
                    paths.append(min(path, path[::-1]))
    if len(set(paths)) != len(paths):
        raise ValueError("A path appeared twice")
    return paths


def read_calendar(graph, rows, schema):
    """Make each owner's independently decoded chronological list of completed services."""
    appointments = []
    encounters = []
    for a, row in enumerate(rows):
        observed = decode_record(row.tobytes(), schema=schema, round_cut=1)["book_receipts"]
        by_peer = {int(graph[a, r["slot"]]): r for r in observed if r and r["status"] != "abstained"}
        encounters.append(by_peer)
        appointments.append(tuple(sorted(by_peer, key=lambda b: by_peer[b]["book_dependency_depth"])))
    for a, by_peer in enumerate(encounters):
        for b, r in by_peer.items():
            peer = encounters[b][a]
            if (r["status"], r["book_dependency_depth"], r["self_prepared_or_carried_load"]) != (
                    peer["status"], peer["book_dependency_depth"], peer["peer_prepared_or_carried_load"]):
                raise ValueError("Two endpoints gave incompatible primary records")
    return appointments, encounters


def classify(path, appointments):
    at = [appointments[a] for a in path]
    if any(b not in at[i] for i, b in enumerate(path[1:])):
        return None
    if len(path) == 5 and (at[0][0], at[1][0], at[-2][0], at[-1][0]) == (
            path[1], path[0], path[-1], path[-2]):
        return "births_first"
    # End owners must meet only their path neighbor up through the birth.
    # At inner owners both required contacts must precede all off-path contacts.
    if at[0][0] != path[1] or at[-1][0] != path[-2]:
        return None
    if any(set(at[i][:2]) != {path[i-1], path[i+1]} for i in range(1, len(path)-1)):
        return None
    if at[1][0] != path[2] or at[-2][0] != path[-3]:
        return None
    return "shared_guard" if len(path) == 5 else "direct_guard"


class NativePathTests(unittest.TestCase):
    def test_bad_seed_ranges_are_rejected_before_native_setup(self):
        invalid = [(-1, 4), (0, -4), (0, 0), (0, 3), (2**64, 4), (2**64-3, 4),
                   (0, 2**64), (1.5, 4), (False, 4), (0, True)]
        with patch.object(native_paths, "TemporaryDirectory", side_effect=AssertionError("native setup")):
            for first, trials in invalid:
                with self.subTest(first=first, trials=trials), self.assertRaises(ValueError):
                    native_paths.acquire(first=first, trials=trials)

    def test_calendar_depends_on_competing_contacts_and_length(self):
        path = (0, 1, 2, 3, 4)
        booked = [(1,), (2, 0), (1, 3), (2, 4), (3,)]
        self.assertEqual(classify(path, booked), "shared_guard")
        self.assertEqual(classify(path[::-1], booked), "shared_guard")
        booked[2] = (1, 7, 3)
        self.assertIsNone(classify(path, booked))
        booked[1], booked[3] = (0, 2), (4, 2)
        self.assertEqual(classify(path, booked), "births_first")
        self.assertEqual(classify((0, 1, 2, 3), [(1,), (2, 0), (1, 3), (2,)]), "direct_guard")
        self.assertIsNone(classify((0, 1, 2, 3), [(1,), (0,), (1, 3), (2,)]))

    @unittest.skipUnless(os.name == "posix" and shutil.which("c++"), "POSIX native C++ preparation")
    def test_full_native_preparation_seed_blocks_against_path_sampler(self):
        first, trials = 2031000064, 64
        sampled = native_paths.acquire(first=first, trials=trials)
        schema = json.loads((native_paths.KERNEL / "row_schema.json").read_bytes())
        with TemporaryDirectory() as directory:
            scratch = Path(directory)
            run = NativePreparation(scratch, calibrated_table(scratch), level=1, seed=first)
            paths = joined_paths(run.graph)
            blocks = [{k: [0]*7 for k in ("shared_guard", "births_first", "direct_guard")}
                      for _ in range(4)]
            for i in range(trials):
                run.seed = first+i
                rows = run.untreated if i == 0 else run.run({})
                appointments, encounters = read_calendar(run.graph, rows, schema)
                for path in paths:
                    arm = classify(path, appointments)
                    if arm is None:
                        continue
                    ends = [encounters[path[1]][path[0]], encounters[path[-2]][path[-1]]]
                    strict = tuple(r["status"] == "strict" for r in ends)
                    if all(strict):
                        x, y = [r["self_prepared_or_carried_load"] // 2 for r in ends]
                        index = 3 + 2*x + y
                    else:
                        index = {(False, False): 0, (True, False): 1, (False, True): 2}[strict]
                    blocks[i//(trials//4)][arm][index] += 1
        self.assertEqual(sampled["blocks"], blocks)
        for arm in blocks[0]:
            expected = [sum(x) for x in zip(*(block[arm] for block in blocks))]
            self.assertEqual(sampled["totals"][arm], expected)
            self.assertGreater(sum(expected), 0)
        self.assertEqual(sampled["totals"]["direct_guard"][4:6], [0, 0])
