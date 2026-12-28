"""Check the four source and guide controls from bilateral compact payment words."""
import argparse
from collections import Counter
import gzip
from itertools import pairwise
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from matter.neutral_pair.read import append_books, read  # noqa: E402

ROUTE = [369, 374, 371, 380, 357, 358, 353, 304]
PARTNERS = [(1843, 332), (1895, 1890)]
DETOURS = Counter({(1841, 328): 2, (328, 1841): 2, (1841, 1846): 1, (1846, 1841): 1})


def subset(mode):
    return int(mode[4:]) if mode.startswith("mask") else 7


def verify_case(archive, key, length, hold, cue, mode, roster):
    row = archive["trials"][key]
    prefix = {}
    release = Counter()
    for frame in row["release"]:
        legs, _ = read(frame, roster, prefix)
        prefix = append_books(prefix, frame)
        release += legs
    _, flight = read(prefix, roster)
    transfer, _ = read(row["transfer"], roster, prefix)
    prior = append_books(prefix, row["transfer"])
    tasks, final = read(row["tasks"], roster, prior)
    funding = subset(mode)
    selected = bool(funding & 1)
    reached = selected and (hold is None or cue)
    endpoint, witness = ROUTE[length : length + 2]
    expected_tasks = [
        edge for index, edge in enumerate(PARTNERS, 1) if funding & (1 << index)
    ]
    if reached:
        expected_tasks.append((endpoint, witness))
    assert tasks == Counter(expected_tasks)
    for payer, receiver in expected_tasks:
        assert final[payer][0][:4] == (False, receiver, 2, 1)
        assert final[receiver][0][:4] == (True, payer, 1, 1)
    stop = length if hold is None else hold
    for i, leg in enumerate(pairwise(ROUTE[:length + 1])):
        assert release[leg] == int(selected and i < stop)
    next_legs = list(pairwise(ROUTE[stop:length + 1])) if selected and cue else []
    assert transfer == Counter(next_legs)
    for u, v in PARTNERS:
        assert all(u not in leg and v not in leg for leg in transfer)
    if mode in {"mask7", "early", "late"}:
        hub = flight[1841]
        assert len(hub) == 6
        if mode == "mask7":
            assert [r[0] for r in hub] == [True] * 3 + [False] * 3
        first_issue = next(entry for entry in hub if not entry[0])
        assert first_issue[3] == (3 if mode == "mask7" else 1)
    return release


def score():
    archive = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert archive["route"] == ROUTE and archive["sites"]["inputs"] == [335, 1845, 1801]
    modes = [f"mask{i}" for i in range(8)] + ["early", "late"]
    output = {"verifiedExposures": 0, "uninterrupted": {}, "sixContactExample": {}}
    seen = set()
    for priority in (0, 1):
        roster = archive["rosters"][str(priority)]
        for length in (1, 3, 6):
            assert archive["distances"][str(length)] == [length + 4] * 2
            for hold in [None, 0] + ([length // 2] if length > 1 else []):
                for cue in ((0,) if hold is None else (0, 1)):
                    releases = {}
                    for mode in modes:
                        key = f"{priority}/{length}/{hold}/{cue}/{mode}"
                        seen.add(key)
                        releases[mode] = verify_case(
                            archive, key, length, hold, cue, mode, roster
                        )
                    joint = releases["mask7"]
                    assert joint == releases["early"] == releases["late"]
                    resets = sum((releases[f"mask{i}"] for i in (1, 2, 4)), Counter())
                    assert resets == joint + DETOURS
                    if hold is None and priority == 0:
                        output["uninterrupted"][str(length)] = dict(
                            catcher=ROUTE[length],
                            witness=ROUTE[length + 1],
                            distancesToCompanions=archive["distances"][str(length)],
                            jointTransfers=joint.total(), serialTransfers=releases["early"].total(),
                            resetSoloTransfers=resets.total(), grantsAfterReleaseBeforeTasks=0
                        )
                    if length == 6 and priority == 0:
                        row = archive["trials"][f"0/6/{hold}/{cue}/mask7"]
                        transfer, _ = read(row["transfer"], roster, append_books(*row["release"]))
                        output["sixContactExample"][f"{hold}/{cue}"] = dict(
                            jointTransfers=joint.total(), afterCue=transfer.total(),
                            taskReceipts=[332, 1890] + ([304] if hold is None or cue else [])
                        )
    assert seen == set(archive["trials"]) and len(seen) == 260
    output["verifiedExposures"] = len(seen)
    return output


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    result = score()
    output = json.dumps(result, indent=2, sort_keys=True) + "\n"
    path = HERE / "readings.json"
    if args.record:
        with path.open("x") as file:
            file.write(output)
    assert path.read_text() == output
    print(f"{result['verifiedExposures']} preparations verified using only local payment records.")
