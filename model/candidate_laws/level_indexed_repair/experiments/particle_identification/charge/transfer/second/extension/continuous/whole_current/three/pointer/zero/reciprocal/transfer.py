"""Restore original units for a hidden interior source from a single changed reference."""

from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
base = run_path(str(HERE / "guard.py"))
cold = base["cold"]
labels = "CWMJKLRT"
menu = ("B", "U", "D", "UD", "UUD", "UDD")
mounts = {"K": ("K", 32674404), "W": ("W", 32674377), "RW": ("R", 33360993)}


def acquire(original):
    engine = run_path(str(HERE / "acquire.py"))
    prior = cold["prior"]["r"]["load"](HERE.parents[1] / "books.json.gz")
    archive = {}
    for name, attachment in mounts.items():
        m = engine["Mount"](
            True,
            "pulse",
            prior,
            attachment=attachment,
            second=mounts["W"] if name == "RW" else None,
        )
        setup, ready, _ = m.trial(m.start, "".join(m.sites), commission=True)
        case = dict(
            sites=m.sites,
            priority=m.roster,
            doors=dict(zip(m.workers, m.start, strict=True)),
            setup=setup,
            shots={},
        )
        for key in ("W",) + (() if name == "RW" else menu):
            word = original["shots"][key]["recipe"]
            case["shots"][key], _, _ = m.trial(ready, word)
        if name == "W":
            case["shots"]["outer"], _, _ = m.trial(ready, "AAA")
        archive[name] = case
        print("acquired", name, flush=True)
    return archive


def calibrate(shared, original, changed):
    """Only the shared roster and two W measurements enter this operation."""
    delta = {k: changed[k] - original[k] for k in shared}
    residual = {
        k: 3 * delta[k] - sum(delta[j] for j in others) for k, others in shared.items()
    }
    active = [k for k, v in residual.items() if v]
    if not active:
        assert not any(delta.values())
        return None, dict.fromkeys(shared, 0)
    if len(active) != 1:
        raise ValueError(tuple(sorted(active)))
    (anchor,) = active
    gain = {k: v / changed[anchor] for k, v in delta.items()}
    return anchor, gain


def restore(reading, anchor, gain):
    """A held notebook vector suffices, with no source name, amount or exterior record."""
    if anchor is None:
        return {k: reading[k] for k in gain}
    return {k: reading[k] - v * reading[anchor] for k, v in gain.items()}


def observe(books, repetitions):
    """Eight ordered local journals and a repetition count, with no recipe or exterior books."""
    measured = {}
    for label, book in books.items():
        totals = [book.count(port) for port in range(3)]
        assert len(set(totals)) == 1
        measured[label] = Fraction(totals[0], repetitions)
    return measured


def check(original, new):
    assert set(new) == {"R", "K", "W", "RW"}
    names = original["sites"]
    rename = {u: k for k, u in names.items()}
    shared = {
        k: [rename[v] for v in cold["chart"](u) if v in rename]
        for k, u in names.items()
    }

    def prepare(case):
        hand = {int(u): h for u, h in case["doors"].items()}
        assert case["setup"]["recipe"] == labels + (
            "A" if "A" in case["sites"] else ""
        ) + ("E" if "E" in case["sites"] else "")
        return cold["decode"](case, case["setup"], hand, commissioning=True)

    def read(case, key, ready):
        row = case["shots"][key]
        assert row["recipe"] == original["shots"][key]["recipe"]
        local_books = {k: bytes.fromhex(row["books"][str(u)]) for k, u in names.items()}
        reading = observe(local_books, row["repetitions"])
        # Independently unblind the full archive to verify bilateral transfers.
        checked = cold["decode"](case, row, ready)
        assert all(checked[k] == v for k, v in reading.items())
        return reading

    ready = prepare(original)
    reference = read(original, "W", ready)
    targets = {word: read(original, word, ready) for word in menu}
    assert len({tuple(row[k] for k in labels) for row in targets.values()}) == len(menu)
    for mount, case in new.items():
        assert all(case["sites"][k] == names[k] for k in labels)
        assert all(
            case["doors"][str(u)] == original["doors"][str(u)] for u in names.values()
        )
        ready = prepare(case)
        changed = read(case, "W", ready)
        if mount == "RW":
            try:
                calibrate(shared, reference, changed)
            except ValueError as exc:
                assert exc.args == (("R", "W"),)
            else:
                raise AssertionError("Two independent contacts accepted as one")
            print("Two live attachments: W alone detects both changed contacts.")
            continue
        anchor, gain = calibrate(shared, reference, changed)
        assert anchor == mount
        resolved = 0
        for word in menu:
            actual = read(case, word, ready)
            # The label and original comparison do not enter this decoder.
            recovered = restore(actual, anchor, gain)
            assert recovered == targets[word]
            resolved += sum(actual[k] != targets[word][k] for k in labels)
        assert resolved == len(labels) * len(menu)
        print(
            mount,
            "located using W only;",
            resolved,
            "of",
            resolved,
            "changed held readings restored.",
        )
        if mount == "W":
            outer = case["shots"]["outer"]
            assert outer["recipe"] == "AAA"
            exterior = cold["decode"](case, outer, ready)
            parent = cold["decode"](case, case["shots"]["W"], ready)
            assert all(exterior[k] == parent[k] for k in labels)
            assert exterior["A"] == parent["A"] + 1
            print(
                "Three exterior inputs and one at the parent give identical eight-work readings."
            )
    anchor, gain = calibrate(shared, reference, reference)
    assert anchor is None and all(
        restore(row, anchor, gain) == row for row in targets.values()
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--acquire"]):
        raise SystemExit(
            "Enable assertions. --acquire repeats the new native receipts."
        )
    cases = base["archive"](HERE / "books.json.gz")
    archive = HERE / "transfer.json.gz"
    if sys.argv[1:]:
        data = acquire(cases["eight"])
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        if sys.argv[1:] == ["--record"]:
            with archive.open("xb") as stream:
                stream.write(gzip.compress(raw, mtime=0))
        assert raw == gzip.decompress(archive.read_bytes())
    check(cases["eight"], {"R": cases["nine"], **base["archive"](archive)})
