"""Hold out each register with three working neighbours on complete L0 to L3 spheres."""

import argparse
from dataclasses import replace
from itertools import product
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[7]))
from opening import prepare
from engine import Settlement
from continuation import advance_reserved, reserve

mounted = runpy.run_path(str(HERE.parent / "acquire.py"))["lab"]["mounted"]
decode = runpy.run_path(str(HERE / "decode.py"))["decode"]


def counts(bank, h):
    a = bank.a
    sent, received = [], []
    for v in a.near[h]:
        # Only the three neighbours' compact journals enter this prediction.
        word = bank.words(int(v)) & 7
        out, = np.flatnonzero(a.near[v] == h)
        payer, = np.flatnonzero(a.priority[v] == h)
        sent.append(int(np.count_nonzero(word == out)))
        received.append(int(np.count_nonzero(word == 3 + payer)))
    return sent, received


def trial(level, varied, reverse):
    opening = prepare(level)
    if varied:
        n = len(opening.stock)
        rng = np.random.default_rng(9071 + level)
        stock = rng.integers(1, 8, size=n, dtype=np.int32)
        stock[~opening.active] = 0
        opening = replace(opening, stock=stock)
    bank = Settlement(opening).advance(reverse=reverse)
    assert bank.settled
    eligible = [int(h) for h in np.flatnonzero(opening.active)
                if opening.sink not in opening.near[h]]
    totals = {h: counts(bank, h) for h in eligible}
    forecast = {h: decode(*values) for h, values in totals.items()}
    ask = [h for h in eligible if forecast[h][1] is None]
    probe = reserve(bank, ask)
    advance_reserved(probe, ask, limit=0)
    assert mounted(probe, ask[::-1] if reverse else ask) == 0
    for h in ask:
        answers = []
        for j, v in enumerate(opening.near[h]):
            slot, = np.flatnonzero(opening.priority[v] == h)
            entries = probe.words(int(v))[len(bank.words(int(v))):]
            answers.extend([j] * int(np.count_nonzero((entries & 7) == 3 + slot)))
        reply, = answers
        forecast[h] = decode(*totals[h], reply)
    probe.advance(reverse=reverse)
    assert probe.settled

    # Release the original local readings only after every prediction is frozen.
    for h, prediction in forecast.items():
        local = next(bank.journal(h))
        assert prediction == (local["stock"], local["hand"])
    return dict(level=level, varied=varied, sites=len(eligible), queried=len(ask),
                passive=len(eligible) - len(ask), history=bank.fingerprint())


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions")
    records = []
    for level, varied in product(range(4), (False, True)):
        result = trial(level, varied, False)
        assert trial(level, varied, True) == result
        print(result, flush=True)
        records.append(result)
    file = HERE / "whole.json"
    if args.record:
        with file.open("x", encoding="utf-8", newline="\n") as stream:
            json.dump(records, stream, indent=2)
            stream.write("\n")
    assert json.loads(file.read_text(encoding="utf-8")) == records
    release = json.loads((HERE.parents[7] / "fixtures/release.json").read_text(encoding="utf-8"))
    by_name = {r["run"]: r["history"] for r in release["runs"]}
    for index in (0, 1):
        assert records[index * 2]["history"] == by_name[f"LIR-01-WHOLE-L{index}"]
