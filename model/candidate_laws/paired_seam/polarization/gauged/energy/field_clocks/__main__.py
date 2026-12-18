"""Compare the new field interaction, the earlier rule and the full square."""

import argparse
from dataclasses import asdict
import json

from ......reciprocal_seam_v5.spheres import PINS
from ..law import Repair
from ..order import WEAK
from ..settling.movement.ring.experiment import report
from ..settling.process import check, settle, start
from ..settling.words import carrier
from .experiment import survey
from .law import MATCHED, faces
from .release import release
from .signal.experiment import verify
from .signal.partners import comparison as partners
from .signal.spectrum import comparison as spectrum
from .signal.timed import comparison as timed
from .weigh import comparison


def challenge(net, repair, verbose):
    history = settle(net, start(net, [(0, 1, 0)]), repair, False)
    receipt = check(net, history, repair)
    final = history.final
    row = {"repair": repair, "receipt": receipt, "counter": final[0].counter,
           "clocks": survey(net, final, repair, verbose=verbose)}
    if verbose:
        row["history"] = history
    if repair.coupling:
        row["two_faces"] = release(net, final, repair)
        row["signal"] = verify(net, final, repair, verbose=verbose)
        row["untagged"] = [timed(net, final, repair, end=end, exposure=t, verbose=verbose)
                           for end, t in ((0, 1.87), (2, 2.05))]
        row["separated"] = verify(net, final, repair, shared=False, verbose=verbose)
        row["weigh"] = comparison(net, final, repair, faces(net)[0], verbose=verbose)
        row["spectrum"] = spectrum(net, final, repair, verbose=verbose)
        row["partners"] = partners(net, final, repair, verbose=verbose)
        row["transport"] = report(net, final, repair, field_kernel=MATCHED, verbose=verbose)
    return row


def sphere(level, verbose=False):
    net = carrier(level)
    rules = (Repair(), WEAK, Repair(branch="global"), Repair(0.))
    return {"level": level, "sha256": PINS["levels"][str(level)]["archive"],
            "comparisons": [challenge(net, r, verbose) for r in rules]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--level", type=int, choices=range(1, 5))
    parser.add_argument("--records", action="store_true", help="Include histories and phase means")
    args = parser.parse_args()
    levels = (args.level,) if args.level else range(1, 5)
    result = {"source": "Paired Seam, matched field interaction. Calculated on deposited wiring.",
              "release": PINS["release"], "seed": PINS["seed"], "preparation": [(0, 1, 0)],
              "spheres": [sphere(i, args.records) for i in levels]}
    print(json.dumps(result, default=asdict, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
