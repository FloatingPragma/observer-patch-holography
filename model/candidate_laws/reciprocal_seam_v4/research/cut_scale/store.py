"""Compare the two live contact prices on the charged pendant path."""

import argparse
import json
from math import hypot
from pathlib import Path

import numpy as np

from ...dynamics import RATE, WORK_PER_PHASE, Sector
from ...source import check_chart

# Exact integer coordinates in (1/18, h, r), with h=3π/2 and r²=h²+(2/9)².
OLD = np.array([[5, 0, 0], [9, 1, -1], [9, 1, 1]])
NEW = np.array([[5, 0, 0], [13, 0, 0], [5, 2, 0]])
H = WORK_PER_PHASE * RATE
BASIS = np.array([1 / 18, H, hypot(H, 2 / 9)])


def contacts():
    path = Sector(((16, 12), (0, 16)), {0: 5, 16: 1, 12: 1}, (-1, -2))
    # Reorder the words by the location of the lower, x,y,z = 0,16,12.
    order = [path.words.index(w) for w in ((5, 1, 1), (1, 1, 5), (1, 5, 1))]
    return [
        WORK_PER_PHASE * path._generator(layer)[np.ix_(order, order)]
        for layer in path.layers
    ]


def instrument():
    old, new = contacts()
    a, left = np.linalg.eigh(old)
    b, right = np.linalg.eigh(new)
    np.testing.assert_allclose(a, OLD @ BASIS, atol=1e-13, rtol=0)
    np.testing.assert_allclose(b, NEW @ BASIS, atol=1e-13, rtol=0)
    overlap = right.T @ left
    # Only x to z is forbidden. Each row carries one orthogonal record.
    pairs = [(i, j) for i in range(3) for j in range(3) if (i, j) != (0, 1)]
    work = np.array([OLD[i] - NEW[j] for i, j in pairs])
    columns = np.zeros((3, len(pairs), 3))
    for k, (i, j) in enumerate(pairs):
        columns[:, k, i] = overlap[j, i] * right[:, j]
    return pairs, work, columns, overlap


def report(mounted=False):
    chart = check_chart(mounted)
    pairs, work, columns, overlap = instrument()
    return dict(
        source=chart,
        basis=["1/18", "3π/2", "sqrt((3π/2)^2+(2/9)^2)"],
        old=OLD.tolist(),
        new=NEW.tolist(),
        store_receipts=[
            dict(
                old=i,
                new=j,
                exact=work[k].tolist(),
                change=round(float(work[k] @ BASIS), 10),
                probability=round(float(overlap[j, i] ** 2), 10),
            )
            for k, (i, j) in enumerate(pairs)
        ],
        immediate_x_readback=dict(
            unchanged=1,
            sharp_store=round(float(np.linalg.norm(columns[0, :, 0]) ** 2), 10),
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    record = report(parser.parse_args().mounted)
    Path(__file__).with_name("result.json").write_text(
        json.dumps(record, indent=2, ensure_ascii=False) + "\n"
    )
