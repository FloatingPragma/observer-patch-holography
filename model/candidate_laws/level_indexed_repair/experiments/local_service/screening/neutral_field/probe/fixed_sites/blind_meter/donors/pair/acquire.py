"""Run matched native source and probe continuations from one common prescan."""

import argparse
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
native = runpy.run_path(str(BASE / "acquire.py"))
sys.path.insert(0, str(BASE))
from meter import reports  # noqa: E402


def acquire(reverse):
    init = native["prepare"](
        0, seed=6253, placement=1, stock=4, reverse_priority=reverse
    )
    bank = native["Settlement"](init).advance()
    sites = set(range(38))
    assert (
        bank.settled
        and sum(init.active) == 38
        and all(init.active[:38])
        and (bank.stock[:38] == 1).all()
    )
    doors = [[38 if v == init.sink else int(v) for v in row] for row in bank.near[:38]]
    sealed = dict(
        opening=native["books"](bank, [0] * 38),
        preparedHands=init.hand[:38].tolist(),
        sources={},
    )
    public = dict(
        doors=doors, priority=bank.priority[:38].tolist(), before=[], after={}
    )

    def probe(state):
        return native["funded"](state, {26: 1})

    covered = set()
    while covered != sites:
        bank, tape = probe(bank)
        public["before"].append(tape)
        covered.update(reports([tape], sites, True))
    grants = {"A": {33: 1}, "B": {}, "C": {35: 1, 37: 1}}
    arms = {}
    for label, g in grants.items():
        arms[label], hidden = native["funded"](bank, g)
        sealed["sources"][label] = dict(grants=g, words=hidden)
        public["after"][label] = []
    seen = {label: set() for label in grants}
    while any(v != sites for v in seen.values()):
        assert len(public["after"]["A"]) < 3**6
        for label, state in arms.items():
            arms[label], tape = probe(state)
            public["after"][label].append(tape)
            seen[label].update(reports([tape], sites, True))
    return public, sealed


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    outputs = [{}, {}]
    for reverse in (False, True):
        for out, data in zip(outputs, acquire(reverse), strict=True):
            out["reversed" if reverse else "standard"] = data
    for name, data in zip(("books", "sealed"), outputs, strict=True):
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        path = HERE / (name + ".json.gz")
        if args.record:
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
    print("Three matched continuations under each priority.")
