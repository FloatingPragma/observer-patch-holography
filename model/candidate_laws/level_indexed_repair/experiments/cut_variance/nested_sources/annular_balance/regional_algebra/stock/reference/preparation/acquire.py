"""Acquire 256 preselected reporting preparations on bounded opening 1525."""

from argparse import ArgumentParser
from array import array
from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CUT = next(p for p in HERE.parents if p.name == "cut_variance")
SELECTOR = 12
MODES = ("primary", "offset", "partition", "held")


def read_frames(witness_words, priority, closer):
    counts = []
    count = 0
    for word in witness_words:
        op = int(word) & 7
        assert op >= 3
        payer = priority[op - 3]
        if payer == SELECTOR:
            count += 1
        else:
            assert payer == closer
            counts.append(count)
            count = 0
    assert len(counts) == 4 and count == 0
    if any(c not in (1, 2) for c in counts):
        return []
    bits = [c - 1 for c in counts]
    return [3 * bits[0], *(h for h, b in zip((9, 4, 6), bits[1:]) if b)]


def run():
    law = run_path(str(CUT / "acquire.py"))
    pay = run_path(str(CUT / "source_telemetry/held_work/measure.py"))["pay"]
    base = law["Settlement"](
        law["prepare"](202, seed=1525, stock=4, reverse_priority=True)
    ).advance()
    assert base.settled and (base.stock[base.a.active] == 1).all()
    witness = int(base.near[SELECTOR, 0])
    closer = next(int(h) for h in base.near[witness] if h != SELECTOR)
    chosen = [int(w) & 7 for w in base.words(SELECTOR) if int(w) & 7 >= 3]
    assert len(chosen) >= 257
    prior = {
        str(h): base.words(h).tobytes().hex()
        for h in [SELECTOR, *map(int, base.near[SELECTOR])]
    }
    touched = set()
    rows = {}
    for mode in MODES:
        trials = []
        for n in range(64):
            start = 4 * n + int(mode == "offset")
            bits = [
                slot == 3 + int(mode == "partition")
                for slot in chosen[start : start + 4]
            ]
            funds = {SELECTOR: 24, closer: 12}
            report = law["reserve"](base, funds)
            law["advance_reserved"](report, funds, limit=0)
            acts = array("i")
            for position, bit in enumerate(bits):
                if not (mode == "held" and position == 2):
                    acts.extend([SELECTOR] * (3 + 3 * int(bit)))
                acts.extend([closer] * 3)
            pay(report, acts)
            observer = report.words(witness)[len(base.words(witness)) :]
            grants = read_frames(observer, base.priority[witness], closer)
            tape = law["paid_words"](base, report)
            del report
            experiment = law["settle"](base, grants)
            source = law["paid_words"](base, experiment)
            assert experiment.settled and (experiment.stock[base.a.active] == 1).all()
            touched.update(map(int, set(tape) | set(source)))
            trials.append(dict(report=tape, source=source))
            del experiment
        rows[mode] = trials
        print("Recorded", mode, flush=True)
    starts = {}
    for h in sorted(touched):
        counts = Counter(int(w) & 7 for w in base.words(h))
        starts[str(h)] = [counts.get(i, 0) for i in range(6)]
    return dict(witness=witness, closer=closer, prior=prior, starts=starts, trials=rows)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    opt = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    raw = json.dumps(run(), separators=(",", ":"), sort_keys=True).encode()
    file = HERE / "books.json.gz"
    if opt.record:
        file.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("Verified all 256 paid messages and source trials.")
