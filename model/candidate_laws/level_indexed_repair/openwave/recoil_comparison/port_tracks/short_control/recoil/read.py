"""Reconstruct paid passages, local clocks, post-flight challenges and the crossed control."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
reader = runpy.run_path(str(HERE.parents[1] / "read.py"))
read, follow, join = reader["read"], reader["follow"], reader["append_books"]

SCIENCE = {
    "blank": [],
    "local": [4159, 4156, 4147],
    "A": [4129, 4134, 4133, 4156, 4147],
    "B": [4156, 4159, 4156, 4147],
    "C": [4154, 4159, 4156, 4147],
}


def paid_path(words, roster, prior):
    return follow(words, roster, prior)[0] if words else []


def loaded_trial(trial, roster, prior):
    path = paid_path(trial["probe"], roster, prior)
    post = join(prior, trial["probe"])
    assert trial["load"]["0"] == {}
    counts, views = read(trial["load"]["1"], roster, post)
    success = bool(path and path[-1] == 4152)
    assert counts == Counter({(4152, 4141): 1} if success else {})
    if success:
        assert views[4141] == [(True, 4152, 1, 1, (4152, 0, 1))]
    return dict(path=path, taskAt4141=int(success))


def audit():
    raw = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    reports = {}
    for priority, group in raw.items():
        roster, arms = group["roster"], group["arms"]
        assert sorted(arms) == sorted(SCIENCE)
        held = {}
        for name, shot in arms.items():
            primer = 4154 if name == "B" else 4156
            assert paid_path(shot["primer"], roster, {}) == [primer, 4159]
            science = paid_path(shot["science"], roster, shot["primer"])
            assert science == SCIENCE[name]
            history = join(shot["primer"], shot["science"])
            total, source = read(history, roster)
            assert all(
                b // 8 == 0 for tape in history.values() for b in bytes.fromhex(tape)
            )
            incoming = [entry[1] for entry in source[4159] if entry[0]]
            assert incoming[0] == primer
            if name != "blank":
                assert source[4147] == [(True, 4156, 1, 1, (4156, 2, 1))]
            assert shot["capture"]["0"] == {}
            capture, captured = read(shot["capture"]["1"], roster, history)
            assert capture == Counter({(4147, 4684): 1} if science else {})
            if science:
                assert captured[4684] == [(True, 4147, 1, 1, (4147, 2, 1))]
            probes = {
                site: loaded_trial(trial, roster, history)
                for site, trial in shot["probes"].items()
            }
            assert {v["taskAt4141"] for v in probes.values()} == {
                int(name in ("local", "B", "C"))
            }
            row = dict(receiptsAt4159=incoming, science=science, paidProbes=probes)
            if name in ("B", "C"):
                feedback = shot["feedback"]
                assert feedback["site"] == (4159 if incoming[0] == 4154 else 4684)
                feedback_result = loaded_trial(feedback, roster, history)
                assert feedback_result["taskAt4141"] == int(name == "B")
                assert source[4159][-1] == (False, 4156, 3, 2, (4159, 1, 1))
                assert [q[3] for q in source[4159] if q[0]] == [1, 2]
                row["feedback"] = feedback_result
                held[name] = (history, total)
            reports.setdefault(name, {})[priority] = row
        b, c = held["B"], held["C"]
        assert b[1] == c[1] and b[1].total() == 4
        assert b[0].keys() == c[0].keys()
        assert {u for u in b[0] if b[0][u] != c[0][u]} == {"4159"}
        assert group["differingBooks"] == [4159]
        for arm, incoming in (("B", [4154, 4156]), ("C", [4156, 4154])):
            assert reports[arm][priority]["receiptsAt4159"] == incoming
        for key in ("probes", "capture"):
            assert arms["B"][key] == arms["C"][key]
    report = {}
    for name, pair in reports.items():
        assert pair["reversed"] == pair["standard"]
        report[name] = pair["standard"]
    return report


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Verification requires assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    result = json.dumps(audit(), indent=2, sort_keys=True) + "\n"
    path = HERE / "readings.json"
    if args.record:
        with path.open("x") as out:
            out.write(result)
    assert path.read_text() == result
    print(
        "Both priorities agree on every matched flight, probe, and task on 4141’s first credit."
    )
