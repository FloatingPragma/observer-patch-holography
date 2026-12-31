"""Calibrate D on separate payments and run the two new clock budgets."""

import argparse
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from random import Random
from runpy import run_path


HERE = Path(__file__).resolve().parent
J = run_path(str(HERE / "joint.py"))
P = run_path(str(HERE.parents[4] / "duration/free_turns/weighed_pulses.py"))
D, H, K = 33360925, 33360926, 33360898


def pulses(center=D, first=700):
    sites = {center}
    law = P["P"]
    for _ in range(3):
        sites |= {v for u in sites for v in law.chart(u) if not law.drain(v // 2)}
    for seed in range(first, first+8):
        r = Random(seed)
        setting = {u: (r.randrange(1, 5), r.randrange(3)) for u in sorted(sites)}
        setting[center] = 14 + r.randrange(6), 0
        yield str(seed), setting


def flights(width, sense, stage):
    settings = {"rate": (0, 1), "compensate": (2, 3), "divert": (4,)}
    budgets = (25, 26, 28, 29) if stage == "divert" else (25, 28)
    parent, ref = J["F"]["rig"](width, sense)
    panels = {}
    for a, b in product(range(2), repeat=2):
        guide, setup = J["P"]["guide"](parent, a, b)
        trials = {}
        adjustments = {}
        for grant in settings[stage]:
            start = J["F"]["clone"](guide)
            h = start.ids[H]
            assert start.b.stock[h] == 0
            if grant >= 2:
                before = start.b.credit + start.b.debit
                jobs = []
                door = min(grant-1, 2)
                start.face(H, J["F"]["adj"](H)[door], jobs)
                assert start.b.hand[h] == door
                if stage == "divert":
                    assert start.b.stock[start.ids[K]] == 0
                    start.face(K, 32674309, jobs)
                    start.park(K)
                    jobs.append(["park", K])
                    assert start.price_state([K]) == {str(K): [0, 2]}
                adjustments[str(grant)] = dict(jobs=jobs, books=start.pages(before))
            elif grant:
                start.funds(H, 1)
            assert start.b.stock[h] == int(bool(grant))
            for n, i, mode, flip in product(budgets, range(3), ("plain", "vacant"), range(2)):
                key = f"{grant}/{n}/{i}/{mode}/{flip}"
                trials[key] = J["run"](start, n, i, mode, flip, width == 9)
        panels[f"{a}/{b}"] = dict(setup=setup, trials=trials)
        if stage != "rate":
            panels[f"{a}/{b}"]["turns"] = adjustments
    return dict(panels=panels, **ref)


def supplementary():
    yield next(P["probes"]())  # Earlier reference purchase 194.
    yield from pulses()


def main(record, stage):
    if stage == "reverse":
        data = P["collect"](supplementary, reverse_at=J["T"])
    else:
        data = {"training": P["collect"](pulses)} if stage == "rate" else {}
        for sense in (1, -1):
            for width in (9, 10):
                result = flights(width, sense, stage)
                assert data.setdefault(str(sense), result) == result
                print(sense, width, flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / (stage + ".json.gz")
    if record:
        with file.open("xb") as writer:
            writer.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="create a missing archive")
    choice = parser.add_mutually_exclusive_group()
    for name in ("compensate", "divert", "reverse"):
        choice.add_argument("--"+name, dest="stage", action="store_const", const=name, default="rate")
    args = parser.parse_args()
    main(args.record, args.stage)
