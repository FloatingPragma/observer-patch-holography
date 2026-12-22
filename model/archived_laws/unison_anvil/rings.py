"""Do the mutual pressure directions and the direct returns fit one chart?"""

import json
from pathlib import Path
import sys
import numpy as np
from functools import partial
from collections import Counter
from ..unison_tally.meters import require, OPEN, OTHER
from ..unison_return_field.replay import delivered
from .law import LAWS, settings
from .ledger import rows_at
from .pressure import estimate


def rings(near):
    # The least address comes first. Traverse only in the order
    # with the lower address after that first home.
    def extend(path):
        start, last = path[0], path[-1]
        if len(path) == 5:
            if start in near[last] and path[1] < last:
                yield path
            return
        for nxt in near[last]:
            if nxt > start and nxt not in path:
                yield from extend(path + [nxt])

    for h in range(len(near)):
        yield from extend([h])


def classify(angles):
    # Sufficient tests with margins strictly inside the analytic bounds.
    def distance(target):
        return max(max(abs(x.l - target), abs(x.h - target)) for x in angles)

    if distance(0) < 0.02:
        return "four"
    if distance(-0.5) < 0.02:
        return "negative"
    return "undecided"


def read(info, tape, name, arm, *, mode):
    near = info["neighbors"]
    lab = tape["lab"]
    solutions = {}
    c = Counter()
    examples = []
    for ring in rings(near):
        c["rings"] += 1
        for h in ring:
            if h in solutions:
                continue
            bank = rows_at(lab[:, h], mode)
            solutions[h] = None
            estimate(bank[1:], Counter(), h, [], mode, solutions)
        if any(solutions[h] is None for h in ring):
            continue
        c["complete"] += 1
        angles = []
        observations = []
        chords = []
        for n, h in enumerate(ring):
            a = ring[n - 1]
            b = ring[(n + 1) % 5]
            i, j = near[h].index(a), near[h].index(b)
            mark, z = solutions[h]
            angle = z[1 + (i if (i + 1) % 3 == j else j)]
            angles.append(angle)
            opening = int(lab[:, h, OPEN].max())
            unit = int(lab[:, h, OTHER].max()) - opening

            def echo(k):
                return int(lab[:, h, 4 + k].max()) - opening

            require(unit > 0 and echo(a) == echo(b) == 2 * unit, "both direct echoes")
            chords.extend(
                [echo(ring[(n + 2) % 5]) / (2 * unit), echo(ring[n - 2]) / (2 * unit)]
            )
            observations.append(
                dict(
                    home=h, opening=opening, unit=unit, mark=mark, cosine=angle.values()
                )
            )
        status = classify(angles)
        c[status] += 1
        if status != "undecided":
            reference = 0 if status == "four" else -0.5
            c["regular"] += int(all(x.admits(reference) for x in angles))
        c["two_echoes"] += int(min(chords) == max(chords) == 2)
        examples.append(
            dict(ring=ring, observations=observations, status=status, chords=chords)
        )
    return dict(counts=dict(c), examples=examples), {}


if __name__ == "__main__":
    root = Path(sys.argv[1])
    mode = sys.argv[2]
    for panel in sys.argv[3:] or ("pilot", "test"):
        data = {}
        for name, key, spec, a, b in delivered(
            root / panel, LAWS[mode], settings(panel), partial(read, mode=mode)
        ):
            data[name + key] = a
            print(name, key, a["counts"], flush=True)
        (root / panel / "rings.json").write_text(
            json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
