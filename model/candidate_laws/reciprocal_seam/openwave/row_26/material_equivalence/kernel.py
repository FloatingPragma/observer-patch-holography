"""Verify the material source map against the pinned Collider binary and reader."""

import argparse
from fractions import Fraction
import json
from pathlib import Path
import subprocess

from ....electric import repair_terms, swap_term

HERE = Path(__file__).resolve().parent


def verify(collider):
    rows = []
    for left in range(7):
        for right in range(7):
            for name, terms in (("repair", repair_terms(left, right)),
                                ("exchange", (swap_term(left, right),))):
                branches = []
                for term in terms:
                    amplitude = 2*Fraction(term.amplitude)
                    if amplitude.denominator != 1:
                        raise ValueError("The material branch has a non-half-integral amplitude")
                    coin, collar = (None, None) if term.collar is None else term.collar
                    branches.append([term.left, term.right, term.flux, coin, collar, int(amplitude)])
                rows.append(dict(operation=name, left=left, right=right, branches=branches))
    subprocess.run(["node", str(HERE / "kernel.mjs"), str(collider)],
                   input=json.dumps(rows).encode(), check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider", type=Path, required=True)
    verify(parser.parse_args().collider)
