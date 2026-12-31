"""Calibrate D on separate payments and run the two new clock budgets."""

import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from random import Random
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
J = run_path(str(HERE / "joint.py"))
P = run_path(str(HERE.parents[4] / "duration/free_turns/weighed_pulses.py"))
D, H = 33360925, 33360926


def pulses():
    sites = {D}
    law = P["P"]
    for _ in range(3):
        sites |= {v for u in sites for v in law.chart(u) if not law.drain(v // 2)}
    for seed in range(700, 708):
        r = Random(seed)
        setting = {u: (r.randrange(1, 5), r.randrange(3)) for u in sorted(sites)}
        setting[D] = 14 + r.randrange(6), 0
        yield str(seed), setting


def flights(width, sense, compensate):
    parent, ref = J["F"]["rig"](width, sense)
    panels = {}
    for a, b in product(range(2), repeat=2):
        guide, setup = J["P"]["guide"](parent, a, b)
        trials = {}
        adjustments = {}
        for grant in ((2, 3) if compensate else (0, 1)):
            start = J["F"]["clone"](guide)
            h = start.ids[H]
            assert start.b.stock[h] == 0
            if compensate:
                before = start.b.credit + start.b.debit
                jobs = []
                door = grant-1
                start.face(H, J["F"]["adj"](H)[door], jobs)
                assert start.b.hand[h] == door
                adjustments[str(grant)] = dict(jobs=jobs, books=start.pages(before))
            elif grant:
                start.funds(H, 1)
            assert start.b.stock[h] == int(bool(grant))
            for n, i, mode, flip in product((25, 28), range(3), ("plain", "vacant"), range(2)):
                key = f"{grant}/{n}/{i}/{mode}/{flip}"
                trials[key] = J["run"](start, n, i, mode, flip, width == 9)
        panels[f"{a}/{b}"] = dict(setup=setup, trials=trials)
        if compensate:
            panels[f"{a}/{b}"]["turns"] = adjustments
    return dict(panels=panels, **ref)


def main(record, compensate):
    data = {} if compensate else {"training": P["collect"](pulses)}
    for sense in (1, -1):
        for width in (9, 10):
            result = flights(width, sense, compensate)
            assert data.setdefault(str(sense), result) == result
            print(sense, width, flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / ("compensate.json.gz" if compensate else "rate.json.gz")
    if record:
        with file.open("xb") as writer:
            writer.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record", "--compensate"}:
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    main("--record" in sys.argv, "--compensate" in sys.argv)
