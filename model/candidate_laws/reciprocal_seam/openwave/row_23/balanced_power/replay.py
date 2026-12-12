"""Acquire joint work and column returns with the physical compensation intact."""

import argparse
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PAIR = HERE.parent / "spatial_pair"
sys.path.insert(0, str(PAIR))
from elastic import DIV, Run, c1, counts, measure, profiles, read  # noqa: E402

sys.path.pop(0)


def collect(ldc, manifest):
    data, source = read()
    f, pairs, provenance = measure.preparation(ldc, manifest)
    assert all(source[k] == v for k, v in json.loads(json.dumps(provenance)).items())
    inst = measure.Instrument(f, pairs)
    D, modes, _, groups = profiles(data["seams"])
    assert np.max(abs(f.Gm - D)) < 1e-12
    probe = D @ modes
    trials = []
    for k, bank in enumerate(data["banks"]):
        run = Run(inst, bank["compensators"])
        for i in range(len(pairs)):
            ref = Run(inst, bank["compensators"], absent=i)
            for bits in product((0, 1), repeat=2):
                words = [bits[:i] + (side,) + bits[i:] for side in (0, 1)]
                bare = ref.electrics[words[0]]
                # Read the omitted circuit with the same spectator words.
                work = np.stack([(bare - run.electrics[w]) @ probe / 3 for w in words])
                weights = np.column_stack([np.ones(2), work])
                states = [run.states[w] for w in words]
                gram = np.array([[inst.inner(a, b) for b in states] for a in states])
                entry = dict(bank=k, receiver=i, outside_words=list(bits))
                for label in ("coherent", "marked"):
                    y = c1(gram, weights, label == "marked")
                    totals = np.stack(
                        [y[:, :, 1:][:, :, g].sum(axis=2) for g in groups], axis=2
                    )
                    entry[label] = dict(
                        probabilities=counts(y[:, :, 0]), work_by_band=counts(totals)
                    )
                trials.append(entry)
    return dict(
        design_sha256=measure.sha(HERE / "DESIGN.md"),
        source_sha256=measure.sha(PAIR / "records.json"),
        divisions=DIV,
        trials=trials,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive-only", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = collect(measure.LDC, None if args.archive_only else measure.MANIFEST)
    path = HERE / "returns.json"
    if args.write:
        with path.open("x") as f:
            f.write(json.dumps(result, separators=(",", ":")) + "\n")
    else:
        assert json.loads(path.read_text()) == result
