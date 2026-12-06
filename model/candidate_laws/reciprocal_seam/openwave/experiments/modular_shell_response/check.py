"""Reproduce the shell-scaling and modular-source comparisons."""

import argparse
import json
from pathlib import Path

from ...receipts import matches
from ...row_26.guard_reconstruction.sphere_transfer import DEFAULT
from . import guards, shells, sky, population, rings, projection

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=DEFAULT)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Verification requires enabled assertions.")
    modular = guards.read(args.archive)
    result = dict(
        release="20261203-electric-seams-v1",
        modular=modular,
        gravity=shells.read(args.archive),
        astronomical_target=sky.read(),
        independent_sources=population.read(args.archive, modular),
        deep_outer_rings=rings.read(),
        projected_shell_control=projection.check(),
    )
    output = Path(__file__).with_name("result.json")
    if args.write:
        output.write_text(json.dumps(result, indent=2) + "\n")
    elif not matches(output, result):
        raise SystemExit("Modular or shell readings differ.")
    print(
        "Verified the source tables, electric histories, ordinary energy controls, annular responses and held clocks."
    )
