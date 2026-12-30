"""Check common transit durations on the complete, timed four-guide records."""

from pathlib import Path
from runpy import run_path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "clock_read.py"))["G"]
UNIT = 1_000_000


def witness(raw, price, minimum_gap):
    logs, parents = C["signed"](raw, False)
    # Each received payment is dated relative to its actual sender.
    ids = {event: i for i, event in enumerate(parents.values())}
    assert len(ids) == len(parents)
    lo, hi, minimum = [], [], []
    fixed = {}
    for u, word in logs.items():
        previous = None
        ordinal = 0
        for j, (direction, peer, _) in enumerate(word):
            receipt = direction == "in"
            event = u, j
            sender = parents[event] if receipt else event
            node = ids[sender]
            offset = price if receipt else 0
            if previous is not None:
                prior, prior_offset = previous
                lo.append(prior)
                hi.append(node)
                minimum.append(minimum_gap + prior_offset - offset)
            if u == 1950 and receipt and peer == 1945:
                fixed[node] = ordinal * UNIT - offset
                ordinal += 1
            previous = node, offset
    a, b, gap = map(np.asarray, (lo, hi, minimum))
    rows = np.arange(len(a))
    matrix = coo_matrix(
        (np.r_[np.ones(len(a)), -np.ones(len(a))], (np.tile(rows, 2), np.r_[a, b])),
        shape=(len(a), len(ids)),
    ).tocsr()
    bounds = np.full((len(ids), 2), [-np.inf, np.inf])
    for i, t in fixed.items():
        bounds[i, :] = t
    fit = linprog(
        np.zeros(len(ids)), A_ub=matrix, b_ub=-gap, bounds=bounds, method="highs"
    )
    if not fit.success:
        raise ValueError(fit.message)
    dates = np.rint(fit.x).astype(np.int64)
    assert (
        all(dates[i] == t for i, t in fixed.items())
        and (dates[b] - dates[a] >= gap).all()
    )
    return len(ids), len(fixed)


def main():
    data = C["load"](HERE / "reports.json.gz")
    for sector, target in ((2, 1603), (4, 1603), (2, 189), (4, 189)):
        label = f"256/0/0/{sector}/{target}"
        for price in (100000, 490000):
            print(label, price, witness(data[label], price, 1), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
