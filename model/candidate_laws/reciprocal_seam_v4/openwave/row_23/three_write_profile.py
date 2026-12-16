"""Recover the six ordered site means from terminal odd probabilities alone."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np

from . import neutral_stress as stress

n = stress.nb
OUT = Path(__file__).with_suffix(".json")
SOURCE = OUT.parent.parent / "row_26/layer_current.json"
# (completed writes, left endpoints numbered 1..5)
SETTINGS = ((0, (1, 5)), (0, (2, 4)), (1, (1, 3, 5)), (2, (2, 4)), (3, (1, 5)))
PANEL = tuple((t, i) for t, links in SETTINGS for i in links)


def infer(p):
    """p[t,i] is the odd probability on (i,i+1) after t writes."""

    def half(i, j, k, end):
        return (
            2 * p[0, i],
            p[0, j] + 2 * p[1, i],
            p[0, j] - p[0, k] + p[1, 3] - p[1, end] + p[2, k] + 2 * p[3, end],
        )

    return np.stack(half(1, 2, 4, 5) + half(5, 4, 2, 1)[::-1])


def classes():
    """Collapse the identical effects on either side of each active turn."""
    u = n.ID
    blocks = {}
    ranks = []
    q, _, _ = stress.frame(1)
    for t, gate in enumerate((n.B, n.A, n.B, n.A)):
        for i, effect in enumerate(n.pull(u, n.P), 1):
            key = (t - 1, i) if t and (i + t) % 2 else (t, i)
            if key in blocks:
                assert np.array_equal(effect, blocks[key])
            else:
                blocks[key] = effect
        rows = [n.ID, *blocks.values()]
        rank = n.flat(rows, 2**16).rank()
        assert rank == len(rows)
        ranks.append([rank, n.flat([*rows, *q], 2**16).rank()])
        u = gate @ u
    return blocks, ranks


def joint_rank(blocks):
    """Higher products of disjoint odd projectors on each fresh terminal copy."""
    extra = [n.ID]
    for t in range(4):
        for size in (2, 3):
            for subset in combinations(range(1, 6), size):
                if any(i + 1 in subset for i in subset):
                    continue
                x = n.ID
                for i in subset:
                    x = x @ blocks[(t, i) if (t, i) in blocks else (t - 1, i)]
                extra.append(x)
    return [n.flat(rows, 2**16).rank() for rows in (extra, [*extra, *blocks.values()])]


def report():
    blocks, ranks = classes()
    q, j, _ = stress.frame(1)
    assert np.array_equal(infer(blocks), q)
    eye = dict(zip(PANEL, np.eye(len(PANEL), dtype=int), strict=True))
    coeff = infer(eye)
    assert np.all(np.any(coeff, axis=0))
    flow = coeff[2] - coeff[3] - eye[0, 2] + eye[0, 4]
    assert np.array_equal(
        flow @ np.stack([blocks[k] for k in PANEL]).reshape(11, -1), j[2].ravel()
    )
    archive = json.loads(SOURCE.read_text())
    rows = {}
    for arm in ("plus", "minus"):
        p = {(t, i): archive["stops"][t][arm]["odd"][i - 1] for t, i in PANEL}
        result = infer(p)
        assert np.array_equal(result, archive["stops"][0][arm]["q"])
        rows[arm] = dict(
            odd=list(p.values()), q=result.tolist(), J34=float(flow @ list(p.values()))
        )
    return dict(
        manifest=archive["manifest"],
        entries=archive["entries"],
        settings=[[t, [f"{i}{i + 1}" for i in indices]] for t, indices in SETTINGS],
        ranks_with_one_and_with_profile=ranks,
        products_then_singles=joint_rank(blocks),
        coefficients=coeff.tolist(),
        current_34=flow.tolist(),
        error_factors=dict(
            q=abs(coeff).sum(1).tolist(),
            Q=int(abs(coeff.sum(0)).sum()),
            J34=int(abs(flow).sum()),
        ),
        trial=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
