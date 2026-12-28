"""Ask one remote station about one original source, then hear the paid yes/no."""

import argparse
from copy import copy
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
sys.path.insert(0, str(LAW))
from engine import MUTABLE, Settlement, prepare

PRIMARY = LAW / "experiments/third_direction/five-readings.json"
COLLECTOR = 7
DESTINATION = HERE / "collector-books.json.gz"


def fresh(initial):
    run = copy(initial)
    for name in MUTABLE:
        setattr(run, name, getattr(initial, name).copy())
    return run


def first_response(words):
    for entry, w in enumerate(words.tolist(), 1):
        if 3 <= w % 8 <= 5 and w >> 3 & 6:
            return entry
    return None


def local_mark(run, reporter, entry, source, enabled, original):
    run.mask[source] = 1
    while len(run.words(reporter)) < entry:
        assert not run.settled
        run.advance(1)
    words = run.words(reporter)
    assert 3 <= words[entry - 1] % 8 <= 5 and all(w % 8 >= 3 for w in words[entry:])
    assert np.array_equal(words & 7, original.words(reporter)[: len(words)] & 7)
    retained = np.bitwise_or.reduce(words[:entry] >> 3, initial=np.uint8(0))
    if enabled:
        run.mask[reporter] |= 2 if retained else 4
    return bytes(words[:entry])


def run_arm(initial, original, reporter, entry, source, enabled):
    run = fresh(initial)
    prefix = local_mark(run, reporter, entry, source, enabled, original)
    target_prefix = original.words(COLLECTOR)
    while not run.settled:
        local = run.words(COLLECTOR)
        reply = first_response(local)
        if reply or not enabled and len(local) >= 800:
            break
        run.advance(1)
    local = run.words(COLLECTOR)
    assert np.array_equal(local & 7, target_prefix[: len(local)] & 7)
    reply = first_response(local)
    if enabled:
        assert reply, (reporter, entry, source)
        local = local[:reply]
    else:
        assert reply is None
    return dict(remote=prefix.hex(), collector=local.tobytes().hex())


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    primary = json.loads(PRIMARY.read_text())
    cuts = sorted(
        (row["receiver"], row["entry"]) for row in primary["readings"]["witnesses"]
    )
    assert COLLECTOR not in {r for r, _ in cuts} | set(primary["sources"])
    opening = prepare(3, placement=1, seed=1477, stock=4)
    assert list(opening.sources) == primary["sources"]
    source_masks = np.zeros_like(opening.mask)
    for bit, home in enumerate(opening.sources):
        source_masks[home] = 1 << bit
    assert np.array_equal(opening.mask, source_masks)
    original = Settlement(opening).advance()
    initial = Settlement(replace(opening, mask=np.zeros_like(opening.mask)))
    cases = []
    for r, e in cuts:
        arms = [run_arm(initial, original, r, e, s, True) for s in opening.sources]
        cases.append(
            dict(
                reporter=r,
                entry=e,
                original=original.words(r)[:e].tobytes().hex(),
                answers=arms,
            )
        )
    blanks = [
        run_arm(
            initial,
            original,
            cases[i]["reporter"],
            cases[i]["entry"],
            opening.sources[i % 5],
            False,
        )
        for i in (0, len(cases) - 1)
    ]
    out = dict(
        level=3,
        seed=1477,
        placement=1,
        stock=4,
        collector=COLLECTOR,
        sources=list(opening.sources),
        cases=cases,
        blankCases=[0, len(cases) - 1],
        blanks=blanks,
    )
    payload = json.dumps(out, separators=(",", ":")).encode()
    if args.write:
        DESTINATION.write_bytes(gzip.compress(payload, mtime=0))
    else:
        assert gzip.decompress(DESTINATION.read_bytes()) == payload
    print(
        f"{len(cases)} remote cuts, {sum(len(c['answers']) for c in cases)} native replies, "
        f"{len(blanks)} silent controls, collector {COLLECTOR}."
    )


if __name__ == "__main__":
    main()
