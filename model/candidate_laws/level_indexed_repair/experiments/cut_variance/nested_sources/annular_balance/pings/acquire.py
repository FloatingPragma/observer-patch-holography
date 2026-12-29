"""One fresh unmasked unit per enrolled home on each previously cleared source bank."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path
import numpy as np

HERE = Path(__file__).resolve().parent


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def acquire(cut):
    native = run_path(str(cut / "acquire.py"))
    readings = run_path(str(cut / "nested_sources/read.py"))
    old = load(cut / "books-202-1500.json.gz")
    sites = {int(h): v for h, v in old["sites"].items()}
    bounds = list(readings["rims"](sites, old["sink"]))
    shell = bounds[5][0] - bounds[3][0]
    enrol = sorted(shell | {h for r in (3, 4, 5) for e in bounds[r][1] for h in e})
    assert len(enrol) == 70 and len(shell) == 35
    parent = native["Settlement"](
        native["prepare"](202, seed=1500, stock=4, reverse_priority=True)
    ).advance()
    pairs = native["switches"](parent)
    states = []
    archives = {}
    for mask in (2, 3):
        grants = native["grants"](mask, pairs, "location")
        state = native["settle"](parent, grants)
        states.append(state)
        spent = native["paid_words"](parent, state)
        assert spent == old["modes"]["location"]["runs"][str(mask)]["words"]
        assert all(state.stock[h] == 1 for h in sites)
        for h, row in sites.items():
            tape = bytes.fromhex(spent.get(str(h), ""))
            codes = [x & 7 for x in tape]
            assert int(state.credit[h]) == row["credit"] + sum(c >= 3 for c in codes)
            assert int(state.debit[h]) == row["debit"] + sum(c < 3 for c in codes)
            assert [int(x) for x in state.sent[h]] == [
                row["sent"][k] + codes.count(k) for k in range(3)
            ]
            assert int(state.hand[h]) == (row["hand"] + sum(c < 3 for c in codes)) % 3
        fresh = {}
        for h in enrol:
            run = native["settle"](state, [h])
            assert np.array_equal(run.stock[:-1], state.stock[:-1])
            assert run.stock[-1] == state.stock[-1] + 1
            fresh[h] = native["paid_words"](state, run)
        archives[mask] = fresh
        print(
            "Verified cleared preparation",
            mask,
            "and",
            len(fresh),
            "independent native launches.",
            flush=True,
        )
    a, b = states
    for key in ("stock", "near", "priority", "mask"):
        assert np.array_equal(getattr(a, key), getattr(b, key))
    assert np.flatnonzero(a.hand != b.hand).tolist() == [0]
    assert np.flatnonzero(a.credit != b.credit).tolist() == [3]
    assert np.flatnonzero(a.debit != b.debit).tolist() == [0]
    assert np.argwhere(a.sent != b.sent).tolist() == [[0, 0]]
    return dict(opening=1500, launches=enrol, annulus=sorted(shell), arms=archives)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--cut", type=Path)
    cli.add_argument("--record", action="store_true")
    a = cli.parse_args()
    if not __debug__:
        cli.error("Run with assertions.")
    cut = a.cut or next(p for p in HERE.parents if p.name == "cut_variance")
    raw = json.dumps(
        acquire(cut.resolve()), sort_keys=True, separators=(",", ":")
    ).encode()
    target = HERE / "books.json.gz"
    if a.record:
        target.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
