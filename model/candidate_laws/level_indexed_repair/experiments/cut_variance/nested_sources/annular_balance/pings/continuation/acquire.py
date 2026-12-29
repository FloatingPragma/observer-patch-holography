"""Native check of every differing two-launch flight and the minimal tied control."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path
import numpy as np

HERE = Path(__file__).resolve().parent


def run(cut):
    checker = run_path(str(HERE / "read.py"))
    old, sites, ann, hands, _, doors, _, previous = checker["setup"](cut)
    sink = old["sink"]
    walk = checker["move"]
    kit = run_path(str(cut / "acquire.py"))
    bare = kit["Settlement"](
        kit["prepare"](202, seed=1500, stock=4, reverse_priority=True)
    ).advance()
    pairs = kit["switches"](bare)
    prep = []
    for mask in (2, 3):
        bank = kit["settle"](bare, kit["grants"](mask, pairs, "location"))
        assert (
            kit["paid_words"](bare, bank)
            == old["modes"]["location"]["runs"][str(mask)]["words"]
        )
        assert np.all(bank.mask[bank.a.active] == 31) and np.all(
            bank.stock[bank.a.active] == 1
        )
        prep.append(bank)
    results = {}
    positive = 0
    controls = 0
    for u in sorted(ann):
        first = []
        state = []
        firstWords = None
        for i, b in enumerate(prep):
            f = kit["settle"](b, [u])
            actual = kit["paid_words"](b, f)
            predicted, updated = walk(u, hands[i], sites, doors, sink)
            assert actual == predicted == previous["arms"][str(2 + i)][str(u)]
            assert all(int(f.hand[h]) == k for h, k in updated.items())
            assert int(f.stock[sink]) == int(b.stock[sink]) + 1
            assert np.all(f.mask[f.a.active] == 31) and np.all(f.stock[f.a.active] == 1)
            if firstWords is not None:
                assert actual == firstWords
            firstWords = actual
            first.append(f)
            state.append(updated)
        outputs = {}
        for v in sorted(ann):
            expectation = [walk(v, h, sites, doors, sink)[0] for h in state]
            diff = expectation[0] != expectation[1]
            if not diff and (u, v) != (59, 73):
                continue
            positive += diff
            controls += not diff
            follow = {}
            for i, b in enumerate(first):
                settled = kit["settle"](b, [v])
                words = kit["paid_words"](b, settled)
                assert words == expectation[i]
                assert np.all(settled.stock[settled.a.active] == 1)
                assert int(settled.stock[sink]) == int(b.stock[sink]) + 1
                follow[str(2 + i)] = words
            outputs[v] = follow
        if outputs:
            results[u] = dict(first=firstWords, second=outputs)
        print(
            "First launch",
            u,
            "fully replayed second-launch pairs",
            len(outputs),
            flush=True,
        )
    assert positive == 143 and controls == 1
    return results


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--cut", type=Path)
    p.add_argument("--record", action="store_true")
    a = p.parse_args()
    if not __debug__:
        p.error("Run with assertions.")
    cut = a.cut or next(p for p in HERE.parents if p.name == "cut_variance")
    raw = json.dumps(run(cut.resolve()), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "native-books.json.gz"
    if a.record:
        dest.write_bytes(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(dest.read_bytes())
