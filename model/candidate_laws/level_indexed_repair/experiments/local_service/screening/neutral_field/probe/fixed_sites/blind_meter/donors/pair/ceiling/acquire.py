"""Test a complete turn against its two surviving payments on the parent prescan."""

import argparse
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
paired = runpy.run_path(str(HERE.parent / "acquire.py"))
native = paired["native"]


def acquire(reverse, p):
    init = native["prepare"](
        0, seed=6253, placement=1, stock=4, reverse_priority=reverse
    )
    root = native["Settlement"](init).advance()
    for tape in p["before"]:
        root, words = native["funded"](root, {26: 1})
        assert words == tape
    base = root.credit + root.debit
    arms, hidden, public = {}, {}, {}
    for arm, grants in (("A", {35: 3}), ("B", {22: 1, 28: 1}), ("C", {})):
        bank = native["reserve"](root, grants)
        native["advance_reserved"](bank, grants, limit=0)
        if arm == "A":
            while bank.debit[35] == root.debit[35]:
                assert not bank.settled
                bank.advance(limit=1)
        front = native["books"](bank, base)
        moment = bank.credit + bank.debit
        bank.advance()
        assert bank.settled and (bank.stock[:38] == 1).all()
        hidden[arm] = dict(
            grants=grants, front=front, remainder=native["books"](bank, moment)
        )
        arms[arm] = bank
        public[arm] = []
    sites = set(range(38))
    seen = {arm: set() for arm in arms}
    while any(g != sites for g in seen.values()):
        assert len(public["A"]) < 3**6
        for arm, bank in arms.items():
            arms[arm], words = native["funded"](bank, {26: 1})
            public[arm].append(words)
            seen[arm].update(paired["reports"]([words], sites, True))
    return public, hidden


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    prior = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    artifacts = [{}, {}]
    for reverse in (False, True):
        name = "reversed" if reverse else "standard"
        for out, data in zip(artifacts, acquire(reverse, prior[name]), strict=True):
            out[name] = data
    for name, data in zip(("books", "source"), artifacts, strict=True):
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        path = HERE / (name + ".json.gz")
        if args.record:
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
    print("Six continuations share the parent's measured pre-source openings.")
