"""Read the uses from both endpoints and score hidden moves through consent."""

import argparse
from collections import Counter
from fractions import Fraction
from functools import partial
from hashlib import sha256
import json
from math import comb
from pathlib import Path

import numpy as np

from ....chime import sphere
from .. import work_packets
from ..read import count, delivery
from ..run import HANDS
from ..work_read import log_probability
from .rule import BOOKINGS, inventory, verify


def equilibrium(n, excess=None):
    """Probability of consent at one check with the seven-label opening weights."""
    if n < 1:
        raise ValueError("Empty preparation")
    if excess is None:
        return Fraction(2 * 6**n - 5**n, 7**n)
    d = abs(excess)
    if d > n:
        raise ValueError("Impossible total")
    # k minority, k+d majority, n-d-2k singles.
    states = sum(
        comb(n, k) * comb(n - k, k + d) * 5 ** (n - d - 2 * k)
        for k in range((n - d) // 2 + 1)
    )
    return Fraction(comb(n, d) * 5 ** (n - d), states)


def score(info, tape):
    count(info)
    words, use, unused = inventory(info, sphere._codes(info))
    a, b, x = (words // q % 3 for q in (27, 9, 3))
    mean = (tape["lo"] + tape["hi"]) / 2
    n = len(info["initial_loads"])
    excess = sum(map(int, info["initial_loads"])) - n
    data = dict(
        writes=int(info["passes"]),
        unused=unused,
        excess=excess,
        stationary_check=float(equilibrium(n, excess)),
    )
    if int(use.sum()) + unused != n - abs(excess):
        raise ValueError("Supply differs from conserved total")
    for tag, total in (("vacancy", 1), ("double", 3)):
        take = a + b == total
        moved = (x != a)[take]
        first = use[take]
        field = ((b - a) * mean)[take]
        work = log_probability(moved, 1 + field)
        fair = -np.log(2)
        reverse = log_probability(moved, 1 - field)
        if not np.isfinite(work + reverse).all():
            raise ArithmeticError("Invalid prediction")
        data[tag] = dict(
            eligible=len(first),
            first=int(first.sum()),
            first_moves=int(moved[first].sum()),
            later_moves=int(moved[~first].sum()),
            fair=float((work[first] - fair).sum()),
            continuous=float((fair - work[~first]).sum()),
            reversed=float((work[first] - reverse[first]).sum()),
        )
    return data


def measure(root, bookings=BOOKINGS, *, analysis=None):
    names = [f"L{l}-{s}-{h}-first" for l, s in bookings for h in HANDS]
    raw = (root / "manifest.json").read_bytes()
    digest, ledger = sha256(raw).hexdigest(), json.loads(raw)
    if set(names) != ledger.keys():
        raise ValueError("Unexpected first use bookings")
    rows = {}
    totals = {}
    overall = Counter()
    for l, s in bookings:
        key = f"L{l}-{s}"
        hands = []
        for h in HANDS:
            name = f"{key}-{h}-first"
            hands.append(
                delivery(
                    root / "records" / name,
                    ledger[name],
                    l,
                    s,
                    receive=partial(work_packets.receive, contacts=verify),
                )
            )
        (info, tape, _), (control, other, _) = hands
        if info != control or tape.keys() != other.keys():
            raise ValueError("Different ordinary histories")
        for column in tape:
            np.testing.assert_array_equal(tape[column], other[column], strict=True)
        if analysis is not None:
            rows[key] = analysis(*hands[0])
            continue
        row = score(*hands[0][:2])
        rows[key] = row
        for tag in ("vacancy", "double"):
            totals.setdefault(f"L{l}-{tag}", Counter()).update(row[tag])
            overall.update(row[tag])
    if analysis is not None:
        return dict(manifest=digest, bookings=rows)
    return dict(manifest=digest, by_group=totals, overall=overall, bookings=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(
        json.dumps(measure(args.root), indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
