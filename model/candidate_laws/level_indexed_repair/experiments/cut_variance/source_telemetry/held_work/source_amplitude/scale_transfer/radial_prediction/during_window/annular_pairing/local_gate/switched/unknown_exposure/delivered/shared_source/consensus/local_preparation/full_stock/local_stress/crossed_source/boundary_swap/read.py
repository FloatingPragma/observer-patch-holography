"""Reconstruct forty local boundary books and the original survey comparison."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CONSENSUS = HERE.parents[4]
SURVEY = CONSENSUS / "boundary_survey"
reader = run_path(str(SURVEY / "read.py"))
capacity = run_path(str(HERE.parents[1] / "capacity.py"))


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def couriers(arm, mask, actual, reference, sites, gates, region):
    observations = {}
    for name, pair in actual.items():
        for donor in ("0", "2"):
            row = pair[donor] or pair["0"]
            sec = row["homes"]
            assert sorted(map(int, sec)) == sorted(gates)
            changes = row["counterChanges"]
            count = {
                k: {int(h): v for h, v in (reference[k] | d).items()}
                for k, d in changes.items()
            }
            assert set(count) == {"startCredits", "startVersions", "startOrdinals"}
            for h in gates:
                opening, credit, tape, funds = sec[str(h)]
                assert opening + len(bytes.fromhex(tape)) == count["startVersions"][h]
                assert credit == count["startCredits"][h]
                assert all(
                    opening <= v <= count["startVersions"][h] and a for v, a in funds
                )
            if name == "early":
                assert all(not v for v in changes.values())
                assert set(row["calls"]) == set(reference["calls"])
                assert all(w is None for w in row["calls"].values())
            else:
                assert set(row["calls"]) == {"91/open", "207/open"}
            vectors = {}
            for key, measured in row["calls"].items():
                at, shutter = key.split("/")
                caller = int(at)
                withheld = None if shutter == "open" else int(shutter)
                sync = (
                    dict(count["startCredits"]),
                    {h: s.copy() for h, s in count["startOrdinals"].items()},
                    dict(count["startVersions"]),
                )
                windows = measured if measured is not None else reference["calls"][key]
                assert len(windows) == 2
                total = [0] * len(gates)
                for i, w in enumerate(windows, 1):
                    v, stopped, _ = reader["window"](
                        sites, region, gates, caller, withheld, w, sync
                    )
                    assert sum(v) + stopped == 48
                    total = [a + b for a, b in zip(total, v, strict=True)]
                    if withheld:
                        assert stopped == 48
                    else:
                        assert stopped == 0
                    vectors[key, i * 48] = total.copy()
            observations[name, donor] = (sec, vectors)
    return observations


def run():
    archive, old = load(HERE / "books.json.gz"), load(SURVEY / "books.json.gz")
    assert len(archive) == len(old) == 32
    snapshots = json.loads((HERE / "continuations.json").read_text())
    assert snapshots.keys() == archive.keys()
    for kinds in snapshots.values():
        assert kinds["early"] == {
            "openingDifferences": [],
            "continuationDifferences": [],
            "ungated": {"openingDifferences": [], "continuationDifferences": []},
        }
        assert not kinds["deferred"]["openingDifferences"]
        assert kinds["deferred"]["continuationDifferences"] == [
            "credit",
            "debit",
            "direct",
            "front",
            "funding_log",
            "hand",
            "known",
            "sent",
            "stock",
            "tape",
        ]
    totals = Counter()
    held_meters, examples, boundaries = {}, {}, {}
    for key, sites, cuts, gates, _, _, _ in reader["cases"]():
        if key not in archive:
            continue
        _, m, arm = key.split("/")
        mask = int(m)
        observed = couriers(arm, mask, archive[key], old[key], sites, gates, cuts[8][0])
        e0, e2 = observed["early", "0"], observed["early", "2"]
        assert e0 == e2
        totals["matchedBoundaryPrefixes"] += len(gates)
        totals["matchedEarlyPulseWindowsPerDonor"] += len(e0[1])
        d0, d2 = observed["deferred", "0"], observed["deferred", "2"]
        changed = sorted(h for h in gates if d0[0][str(h)] != d2[0][str(h)])
        boundaries[key] = changed
        totals["deferredPairsWithDifferentBoundaryBook"] += bool(changed)
        for dose in (48, 96):
            vectors = [
                e0[1][f"{caller}/open", dose]
                for caller in (91, 207, 229, 187, 231, 4, 43)
            ]
            held_meters[arm, mask, dose] = reader["shape"](vectors, dose)
        for d, deferred in ((0, d0), (2, d2)):
            totals[f"deferred{d}VsEarlyDifferentBoundaryBook"] += deferred[0] != e0[0]
        diffs = []
        for caller in (91, 207):
            for dose in (48, 96):
                k = f"{caller}/open", dose
                delta = [b - a for a, b in zip(d0[1][k], d2[1][k], strict=True)]
                totals[f"deferredSwapChanges{caller}At{dose}"] += any(delta)
                if any(delta):
                    diffs.append(
                        [
                            caller,
                            dose,
                            [[h, n] for h, n in zip(gates, delta, strict=True) if n],
                        ]
                    )
        if diffs and arm not in examples:
            examples[arm] = dict(placement=mask, differences=diffs)
    assert totals["matchedBoundaryPrefixes"] == 1280
    assert totals["matchedEarlyPulseWindowsPerDonor"] == 512
    assert totals["deferredPairsWithDifferentBoundaryBook"] == 24
    assert totals["deferredSwapChanges91At48"] == 32
    one = json.loads((HERE.parents[1] / "readings.json").read_text())
    two = json.loads((HERE.parent / "readings.json").read_text())
    response = {}
    for tier in (48, 96):
        arms = {}
        for arm in ("baseline", "annulus"):
            f1 = one[arm]["directions"]["compensated"]["weights"]
            f2 = two[arm]["secondProgramme"]["perUnitT"][
                "originalPlacementCountChanges"
            ]
            mix = [12 * u + 7 * v for u, v in zip(f1, f2, strict=True)]
            arms[arm] = [
                capacity["project"](
                    [held_meters[arm, m, tier][k] for m in range(16)], mix
                )
                for k in ("area", "volume")
            ]
        ratio = capacity["divide"](arms["annulus"][0], arms["baseline"][0])
        response[str(tier)] = {
            arm: [capacity["show"](interval) for interval in slopes]
            for arm, slopes in arms.items()
        }
        response[str(tier)]["annularToBaselineAreaSlope"] = capacity["show"](ratio)
    return dict(
        counts=totals,
        deferredSwapChangesAt=boundaries,
        deferredPulseExamples=examples,
        detectorAreaAndVolumeSlopes=response,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    output = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    target = HERE / "readings.json"
    if args.record:
        target.write_text(output)
    assert target.read_text() == output
    print(
        "Verified forty local boundary records and the paid aperture responses for both mounting donors."
    )
