"""Compare the arrival of a unit sharp disturbance with the return of its source reference.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import sympy as sp

from ....experiments.neutral_current.native_preparation import NativePreparation, build_table
from ....thermal_probes.material.switch import contacts, trace
from ..exact_release import verify as verify_native_write
from ..read_pairs import RUNS, check


HERE = Path(__file__).resolve().parent


def remote_bell_effect():
    # The remote receiver has seven levels, with a five-level single sector.
    # Contract the full Bell effect against the source reference's I/5.
    d = 5
    dimension = 7
    projection = sp.zeros(d * dimension)
    for i in range(d):
        for j in range(d):
            projection[dimension*i+i+1, dimension*j+j+1] = sp.Rational(1, d)
    effect = sum((projection[r*dimension:(r+1)*dimension, r*dimension:(r+1)*dimension]
                  for r in range(d)), sp.zeros(dimension)) / d
    check(effect == sp.diag(0, *[sp.Rational(1, 25)]*d, 0), "Incorrect independent return")
    check(projection * projection == projection and projection.trace() == 1,
          "Incorrect Bell calibration")
    # After a calibrated whole-stock swap, each original code label is at
    # the receiver and its partner remains at the source reference.
    accepted = sum(projection[dimension*i+i+1, dimension*j+j+1]
                   for i in range(d) for j in range(d)) / d
    check(accepted == 1, "Delivered source stock failed the full-swap calibration")
    return effect


def control(inputs, source, schedule):
    """Replay both complete sharp histories with strict exchange in place of repair."""
    sham = inputs.astype(int).copy()
    trial = sham.copy()
    trial[source] = 1
    first_split = None
    active = {source}
    for depth, left, right in schedule:
        for arm in (sham, trial):
            if {arm[left], arm[right]} == {0, 2}:
                arm[left], arm[right] = arm[right], arm[left]
        for site in (left, right):
            if sham[site] != trial[site]:
                active.add(site)
            else:
                active.discard(site)
        if len(active) != 1 and first_split is None:
            first_split = {"depth": depth, "contact": [left, right],
                           "differences": [[i, int(trial[i]-sham[i])] for i in sorted(active)]}
    return first_split


def uniform_background(native, schedule, background, probe):
    """Compile each release, then compare the full free batch with strict exchange."""
    owners = range(len(native.graph))
    settings = {i: (background, -1, -1, -1) for i in owners}
    native_farthest, control_farthest = Counter(), Counter()
    for source in owners:
        distance = {source: 0}
        frontier = {source}
        radius = 0
        while frontier:
            radius += 1
            following = {int(j) for i in frontier for j in native.graph[i]} - distance.keys()
            distance.update({j: radius for j in following})
            frontier = following
        settings[source] = (probe, -1, -1, -1)
        trial = native.run(settings)
        settings[source] = (background, -1, -1, -1)
        observed = contacts(lambda i: (list(map(int, native.graph[i])), trial[i]))
        lookup = {i: {d: (b, x, y) for d, b, x, y, _ in observed(i)} for i in owners}
        swapped = trial[:, 0].copy()
        far, control_far = 0, 0
        for d, a, b in schedule:
            peer, x, y = lookup[a][d]
            check(peer == b, "Different service order on the uniform sphere")
            post = (1, 1) if {x, y} == {0, 2} else (x, y)
            if {swapped[a], swapped[b]} == {0, 2}:
                swapped[a], swapped[b] = swapped[b], swapped[a]
            for owner, value in zip((a, b), post, strict=True):
                if value != background:
                    far = max(far, distance[owner])
                if swapped[owner] != background:
                    control_far = max(control_far, distance[owner])
        check(far <= int(background != 1), "Native compact release broke the support bound")
        native_farthest[far] += 1
        control_farthest[control_far] += 1
    return {"background": background, "local_insertion": probe, "sources": len(owners),
            "farthest_nonbackground_load_native": {str(k): v for k,v in sorted(native_farthest.items())},
            "farthest_nonbackground_load_strict_exchange":
                {str(k): v for k,v in sorted(control_farthest.items())}}


def run(work, table):
    verify_native_write()
    effect = remote_bell_effect()
    spec = next(s for s in json.loads((RUNS/"manifest.json").read_text())["runs"] if s["level"] == 1)
    archive = RUNS/spec["archive"]
    check(sha256(archive.read_bytes()).hexdigest() == spec["archive_sha256"], "Archive differs")
    native = NativePreparation(work, table, level=1, seed=spec["seed"], release="20261201-coupled-v2")
    base = native.untreated
    with np.load(archive, allow_pickle=False) as arrays:
        check(np.array_equal(arrays["primary_rows"], base), "Untreated records differ")
    def events(rows):
        return contacts(lambda i: (list(map(int, native.graph[i])), rows[i]))
    old = events(base)
    schedule = sorted((d, a, b) for a in range(len(base)) for d, b, *_ in old(a) if a < b)
    totals, returns = Counter(), Counter()
    cases = []
    witness = None
    single_arrivals = []
    first_split = None
    for source in map(int, np.flatnonzero(base[:, 0] != 1)):
        trial = native.run({source: (1, -1, -1, -1)})
        altered = events(trial)
        delta = 1 - int(base[source, 0])
        check(np.array_equal(base[:, 7:22], trial[:, 7:22]), "Enrollment, booking or ballot changed")
        path, changed = trace(old, source, delta)
        target = path[-1]
        # Check the full pair of histories against reciprocal observed loads.
        expected = {(d, a, b): new for d, a, b, _, _, _, new, *_ in changed}
        for d, a, b in schedule:
            left = next(e for e in altered(a) if e[0] == d)
            origin = next(e for e in old(a) if e[0] == d)
            check(left[1] == b and left[2:4] ==
                  (expected.get((d, a, b), origin[2]), expected.get((d, b, a), origin[3])),
                  "An enrolled sharp difference differs from the receiver records")
        final = trial[:, 1].astype(int)-base[:, 1]
        check(list(np.flatnonzero(final)) == [target] and int(final[target]) == delta,
              "Sharp comparison failed at release")
        check(trial[source, 1] == 1 and trial[source, 2] == 1, "Source lost its held preparation")
        moved = target != source
        load = int(trial[target, 1])
        accept = str(effect[1, 1] if load == 1 else 0) if moved else "1"
        returns[accept] += 1
        split = control(base[:, 0], source, schedule)
        totals["split_in_changed_law"] += int(split is not None)
        if split and first_split is None:
            first_split = {"source": source, **split}
        cases.append({"source": source, "delta": delta, "path": path,
                      "destination_load_sham_trial": [int(base[target, 1]), load],
                      "destination_Bell_accept": accept,
                      "changed_law_splits": split is not None,
                      "trial_primary_row_sha256": sha256(trial[:, :22].tobytes()).hexdigest()})
        totals["moving"] += int(moved)
        totals["stationary"] += int(not moved)
        if moved and load == 1:
            single_arrivals.append({"source": source, "target": target, "comparisons": [list(e) for e in changed]})
        if moved and witness is None:
            witness = {"source": source, "target": target, "sign": delta,
                       "comparisons": [list(e) for e in changed]}
    return {"law": "20261201-versioned-v3", "level": 1, "seed": spec["seed"],
            "archive_sha256": spec["archive_sha256"], "native_kernel_sha256": native.kernel_hash,
            "original_native_rows_sha256": native.untreated_hash, "enrolled_contacts": len(schedule),
            "owners": len(base), "signed_preparations": len(cases), "counts": dict(totals),
            "ideal_destination_Bell_accept_histogram": dict(returns),
            "witness_columns": ["depth", "holder_before", "peer", "slot", "sham_pre_home",
                                "sham_pre_peer", "trial_pre_home", "sham_post_home",
                                "sham_post_peer", "trial_post_home", "trial_post_peer"],
            "first_moving_case": witness, "moving_single_arrivals": single_arrivals, "first_control_split": first_split, "cases": cases,
            "uniform_single_preparation": [uniform_background(native, schedule, background, probe)
                for background, probe in ((0, 2), (2, 0), (1, 0), (1, 2))]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        receipt = run(work, args.table or build_table(work))
    if args.verify:
        check(receipt == json.loads((HERE/"results.json").read_text()), "Saved result differs")
        print("Verified all signed preparations, reciprocal loads, reference effects and changed-law trials.")
    else:
        print(json.dumps(receipt, indent=2))
