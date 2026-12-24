"""Count matched signed transfers with different changes of the internal labels."""

import argparse
import json
from pathlib import Path

import numpy as np

from ....chime import sphere
from .report import measure
from .rule import BOOKINGS, FOLLOWUP, inventory


def contrasts(info, tape, signs):
    """Rows are strict loss, first use and later odd. Columns are gain -1, 0, 1."""
    words, use, unused = inventory(info, sphere._codes(info))
    a, b, x = (words // q % 3 for q in (27, 9, 3))
    strict = abs(a - b) == 2
    later = (abs(a - b) == 1) & ~use
    rows = np.array(
        [np.bincount((x - a)[take] + 1, minlength=3) for take in (strict, use, later)]
    )
    if rows.shape != (3, 3) or rows[0, 1]:
        raise ValueError("Unexpected change at loss or odd meeting")
    opening = np.asarray(info["initial_loads"])
    if rows[1].sum() + unused != (opening == 1).sum() + 2 * rows[0].sum():
        raise ValueError("Opportunity count disagrees with losses")
    return rows


def compare(first, second):
    results = {}
    for key, path, bookings in (
        ("initial", first, BOOKINGS),
        ("followup", second, FOLLOWUP),
    ):
        data = measure(path, bookings, analysis=contrasts)
        counts = np.stack(list(data["bookings"].values()))
        results[key] = dict(
            manifest=data["manifest"],
            totals=counts.sum(axis=0).tolist(),
            minima=counts.min(axis=0).tolist(),
        )
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", type=Path)
    parser.add_argument("second", type=Path)
    args = parser.parse_args()
    print(json.dumps(compare(args.first, args.second), indent=2))
