"""Finite hidden-entropy budget from the positively identified late crossing."""

from argparse import ArgumentParser
from fractions import Fraction
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def lower_product(atoms, weights, groups):
    # For each change retain the common remainder, remove the losses, then add gains.
    pre, post = weights
    ratio = Fraction(1)
    for i in range(len(atoms)):
        a, b = pre[i], post[i]
        if a > b:
            ratio *= Fraction(a**a, b**b)
    for s in set(groups):
        ix = [i for i, y in enumerate(groups) if y == s]
        rem = sum(min(pre[i], post[i]) for i in ix)
        end = sum(post[i] for i in ix)
        ratio *= Fraction(rem**rem, end**end)
    return ratio


def run():
    source = run_path(str(HERE.parent / "read.py"))
    certify = run_path(str(HERE.parent / "mixed.py"))["certify"]
    marker = run_path(str(HERE / "flights.py"))["run"]()["marksByPlacement"]
    atoms, _, _ = source["acquire_menu"]()["annulus"]
    w = [
        [source["GATES"][g][0] + sign * source["GATES"][g][1] for _, g in atoms]
        for sign in (0, 1)
    ]
    moved = sum(max(0, a - b) for a, b in zip(*w, strict=True))
    assert sum(w[0]) == sum(w[1]) == 1536 and moved == 18
    # The first-window clocked records used as the optional second retained answer
    # distinguish exactly the same parity partition as the already checked 48 paths.
    early = run_path(str(HERE.parent / "paid_exits.py"))["run"]()["readings"]
    assert early["fortyCounts"]["placementClasses"] == [
        list(range(i, 16, 2)) for i in (0, 1)
    ]
    outputs = {}
    for name, parity, floor in (
        ("lateMarker", False, 3217391250),
        ("bothMarks", True, 7715539581),
    ):
        groups = [(marker[m]["catcher"], m % 2 if parity else 0) for m, _ in atoms]
        ratio = lower_product(atoms, w, groups)
        reduced = ratio / 2**moved
        lo, hi = certify(reduced.numerator, reduced.denominator, 1536)
        assert Fraction(floor, 10**12) < lo < hi < Fraction(floor + 1, 10**12)
        # If each losing atom has three distinct extra bits, and its label disjoint
        # from everything else, the observable still agrees but the sign can reverse.
        # Remaining atoms share a pure state inside each recorded sector.
        blocks = [[i] for i in range(len(atoms)) if w[0][i] > w[1][i]]
        for s in set(groups):
            pooled = [
                i for i in range(len(atoms)) if groups[i] == s and w[0][i] <= w[1][i]
            ]
            if pooled:
                blocks.append(pooled)
        classical = source["entropy_product"](blocks, *w)
        assert classical / 8**moved < 1
        outputs[name] = dict(
            movedAdmissions=moved,
            oneBitBoundLowerNats=floor / 10**12,
            threeBitCounterexample=True,
        )
    return outputs


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    options = cli.parse_args()
    if not __debug__:
        cli.error("Enable verification assertions.")
    text = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    path = HERE / "weighted.json"
    if options.record:
        path.write_text(text)
    assert path.read_text() == text
    print(
        "Verified two one-bit directional bounds at fixed grant marginals and the hidden-bit controls."
    )
