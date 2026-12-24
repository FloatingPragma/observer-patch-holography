"""Audit the scope of the front comparison and its numerical resolution."""

from pathlib import Path
import json
from flint import fmpq as Q
import numpy as np
import pytest
from ..hinge.screen import Screen
from ..hinge import law
from . import blind, after, patch, enclosure, phase_trial, stream
from .agreement import switched


def reference(name, control):
    here = Path(__file__).parent
    if control:
        here = here.parent / "hinge_pairs"
    return json.loads((here / f"{name}.json").read_text())


@pytest.fixture(scope="module")
def bank():
    return blind.catalogue(Screen(3), 63)


def test_bank(bank):
    assert len(bank) == 259
    for (d, name, h), (x, err) in bank.items():
        assert not any(blind.compatible(-x, err, y, r) for y, r in bank.values())
        # Sufficient at every gain >= 1. Two rounded words in the same bin
        # can differ by at most one bin before rounding.
        for (t, other, j), (y, r) in bank.items():
            if d != t:
                assert not blind.compatible(x, err + Q(1, 4), y, r)
            if name == "ratio" and h != j and {h, j} != {5, 10}:
                assert not blind.compatible(x, err + Q(1, 1 << 25), y, r)
    assert blind.compatible([Q(0)], Q(0), [Q(0)], Q(0))
    assert not blind.compatible([Q(0)], Q(0), [Q(1)], Q(0))


@pytest.mark.parametrize("control", [False, True])
def test_full_catalogue_receipts(control, bank):
    report = reference("blind", control)
    name = "fixed" if control else "ratio"
    assert len(report["trials"]) == 126
    assert {r["source"] for r in report["trials"]} == {
        h for t, l, h in bank if l == name
    }
    missed = unique = 0
    for r in report["trials"]:
        matches = r["matches"]
        d, h = r["distance"], r["source"]
        assert [d, name, h] in matches
        assert {k[0] for k in matches} == {d}
        unique += len(matches) == 1
        if [d, "quiet", -1] in matches:
            missed += 1
            assert np.array_equal(bank[d, name, h][0], bank[d, "quiet", -1][0])
        if not control and len(matches) > 1:
            assert {k[2] for k in matches} == {5, 10}
    assert (unique, missed) == ((34, 18) if control else (124, 0))


@pytest.mark.parametrize("control", [False, True])
def test_detector_records(control, bank):
    # Replay representative records at each build. CLI replays every switch.
    s = Screen(3)
    for name in ("blind", "stream"):
        ref = reference(name, control)
        pilot, sha = phase_trial.execute(s, law.opening(s, ref["seed"]), 1, 0, control)
        assert sha == ref["pilot"]
        base, _ = patch.prepare(s, pilot[0], 63, 10)
        rows = ref["trials"]
        quiet = next(
            r["source"]
            for r in reference("blind", True)["trials"]
            if [r["distance"], "quiet", -1] in r["matches"]
        )
        for src in (5, 10, 73, 134, quiet):
            row = next(r for r in rows if r["source"] == src)
            op = switched(s, base, [src])
            d = row["distance"]
            n = d if name == "blind" else 9
            if control:
                raw, digest = phase_trial.execute(s, op, n, 0, True)
                err = Q(0)
            else:
                raw, digest, err = enclosure.release(s, op, n)
            assert digest == row["sha256"]
            x = raw[:, 63, 0]
            key = (d, "fixed" if control else "ratio", src)
            assert key in blind.decode(bank, x[:2], x[d - 1], err)
            if name == "stream":
                data = [stream.quantize(v, Q(1), err) for v in x[2:]]
                events = stream.detect(bank, x[:2], data)
                if src != quiet or not control:
                    assert events[0]["offset"] == d - 3
                    assert list(key) in events[0]["matches"]


def test_exact_cancellations(bank):
    full = after.extend(bank, Screen(3), 63, 0)
    added = set(full) - set(bank)
    assert added == {(6, "fixed", h) for h in (13, 29, 45)} | {
        (7, "fixed", h) for h in (15, 31, 47)
    }
    for t, name, source in added:
        predicted, r = full[t, name, source]
        assert r == 0
        assert not blind.compatible(predicted, 0, full[t, "quiet", -1][0], 0)


def test_late_errors_are_retained():
    rows = reference("stream", True)
    delay = missing = wrong = 0
    for row in rows["trials"][1:]:
        assert row["wide"] == 0 and len(row["events"]) == 1
        event = row["events"][0]
        if event is None:
            missing += 1
        elif event["offset"] + 3 != row["distance"]:
            delay += 1
            if event["matches"]:
                assert row["source"] not in [h for _, _, h in event["matches"]]
                wrong += 1
    assert (delay, missing, wrong) == (6, 12, 3)


@pytest.mark.parametrize(
    "control,rotate", [(True, False), (False, False), (True, True)]
)
def test_visible_arrival(control, rotate):
    report = reference("rotated" if rotate else "stream", control)
    fixes = {r["source"]: r["events"] for r in report["revisions"]}
    assert report["trials"][0]["events"] == [None]
    count = 0
    for row in report["trials"][1:]:
        assert row["wide"] == 0
        events = fixes.get(row["source"], row["events"])
        assert len(events) == 1
        event = events[0]
        if event is not None:
            count += 1
            label = "fixed" if control else "ratio"
            assert [event["offset"] + 3, label, row["source"]] in event["matches"]
            assert {t for t, _, _ in event["matches"]} == {event["offset"] + 3}
    assert count == (27 if rotate else 114 if control else 126)
    if rotate:
        if stream.survey(True, True) != report:
            pytest.fail("Changed rotated pulse trial")
