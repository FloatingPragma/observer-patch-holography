"""Check the frozen work reader against independent field, charge and clock reports."""

from collections import Counter
import json

import numpy as np

from ... import replay
from .. import dates, guides, trees
from . import inverse

HERE = replay.HERE / "dimer/work"


def panels():
    raw = json.loads((HERE / "meters.json").read_bytes())
    assert raw["copies"] == inverse.COPIES and raw["commit"] == replay.VERSION
    assert raw["manifest"] == guides.route.lens.stream.PIN
    sequence = [h for tree in trees.trees() for h in (tree.line(), tree)]
    for h, row in zip(sequence, raw["inputs"], strict=True):
        assert tuple(row["parents"]) == h.parents and tuple(row["homes"]) == h.homes
        yield h, row["cases"]


def predictions(tree, case):
    choices = {k: inverse.candidates(bank) for k, bank in case.items()}
    reference = choices["alternating"]
    if reference is None or len(reference) != 1:
        raise ValueError("unresolved charge or date")
    q, t = next(iter(reference))
    return choices, (q, t), {s: inverse.locate(tree.parents, bank, q, t)
                              for s, bank in case.items()}


def evaluate():
    held = json.loads((HERE / "held.json").read_bytes())
    err = inverse.allowance()
    for (tree, cases), answers in zip(panels(), held, strict=True):
        for case, key in zip(cases, answers, strict=True):
            choices, pair, predicted = predictions(tree, case)
            assert pair == (key["charge"], key["lists"])
            if not tree.leaves:
                assert dates.read(tree.path, key["clock"]) == pair[1]
            for source, options in choices.items():
                a, w, cost, spread = predicted[source]
                readings = key["results"][source]
                deviation = abs(a-np.array(readings["home"])/inverse.COPIES)
                field = float(np.diff(readings["price"])[0])/inverse.COPIES
                scale = readings["span"]/18
                yield dict(size=len(tree.homes), source=source, launch=key["launch"],
                           pair=pair, options=options, cost=cost, field=field*scale,
                           discrepancy=abs(cost-field*scale), budget=spread+2*err*scale,
                           largest=deviation.max(), width=w.max()+err,
                           violations=int((deviation > w+err).sum()))


def sensitivity(power):
    """Expand intervals around the same rates. No new draws."""
    error = inverse.allowance(2**power)
    return [sum(len(inverse.candidates(c["alternating"], error=error) or ()) == 1
                for c in cases) for _, cases in panels()]


if __name__ == "__main__":
    rows = list(evaluate())
    for source in ("alternating", "deposited", "zero", "removed"):
        bank = [r for r in rows if r["source"] == source]
        print(source, "number of alternatives", Counter(len(r["options"]) for r in bank),
              "home comparisons", sum(r["size"] for r in bank),
              "misses", sum(r["violations"] for r in bank),
              "largest error", round(float(max(r["largest"] for r in bank)), 7))
    for k in (24, 32, 40, 44, 48, 50):
        print(k, sensitivity(k))
