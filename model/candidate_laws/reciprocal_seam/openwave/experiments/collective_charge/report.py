"""Material detector and conditional charge selection, with independently varied writes."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from . import detector
from .algebra import algebra, totals


def changed_swap(c, eta):
    # A deliberately changed gain, for the material detector control only.
    table = (0, c, c, c, -eta, eta - 1, -1)

    def swap(left, right, old):
        return SimpleNamespace(
            left=right,
            right=left,
            flux=old + table[right] - table[left],
            amplitude=1,
            collar=None,
        )

    return swap


def report():
    first = algebra()
    record = detector.detector()
    controls = []
    for c, eta in (
        (F(37, 147), F(0)),
        (F(181, 723), F(0)),
        (F(1, 3), F(1, 2)),
        (F(1, 6), F(1, 2)),
    ):
        with patch.object(detector, "swap_term", changed_swap(c, eta)):
            assert detector.detector() == record
        controls.append(
            dict(
                colour=str(c),
                weak_upper=str(-eta),
                weak_lower=str(eta - 1),
                same_detector=True,
                alternate_double_colour_swap=str(-1 - c),
            )
        )
    # Counting each of the two invariant summands of every mixed component
    # as a separate chiral copy is a hypothesis to test, not a selection rule.
    from .algebra import SECTORS

    whole = {f"{i}{j}": int(i > 0 and j > 0) + 1 for i, j in SECTORS if i or j}
    sums = totals(whole, F(2, 3))
    assert sums[-1] == 15 and sums[2] != 0
    return dict(
        design_hashes={
            n: sha256((detector.HERE / n).read_bytes()).hexdigest()
            for n in ("DESIGN.md", "APERTURE.md")
        },
        algebra=first,
        material=record,
        altered_table_controls=controls,
        all_mixed_summands=dict(
            copies=whole, traces_at_balance=list(map(str, sums[:5])), doublets=sums[-1]
        ),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path)
    p.add_argument("--create", action="store_true")
    a = p.parse_args()
    if not __debug__:
        p.error("Keep assertions enabled.")
    if a.archive:
        detector.mount(a.archive)
    got = report()
    target = detector.HERE / "receipt.json"
    if a.create:
        with target.open("x") as f:
            f.write(json.dumps(got, indent=2) + "\n")
    else:
        assert got == json.loads(target.read_bytes())
    print(
        "Verified polynomial identity, explicit exceptions, four-site rank and controls."
    )
