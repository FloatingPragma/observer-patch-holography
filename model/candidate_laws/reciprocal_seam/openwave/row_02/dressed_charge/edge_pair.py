"""Direct separated-copy Ramsey test on two disjoint Level 202 camera regions."""

import json
from pathlib import Path
import sys

import mpmath as mp

from . import charged_edge as edge, edge_camera as camera, edge_clock as clock

A, B = "row9", "face"
PANELS = (((A, 45),), ((B, 45),), ((A, 45), (B, 45)), ((A, 49), (B, 45)),
          ((A, 41), (B, 45)))


def registers(folder):
    tables, footprints, ids = {}, {}, set()
    for name in (A, B):
        raw = json.loads((folder/(name+".json")).read_bytes())
        ids.add(tuple(raw[k] for k in ("release", "run", "key_offset_base",
                                        "material_sha256", "journal_sha256")))
        footprints[name] = {}
        tables[name] = camera.replay(folder, name, footprints[name])
    if len(ids) != 1:
        raise ValueError("The releases or address frames differ")
    for left, right in PANELS[2:]:
        seen = []
        for name, n in (left, right):
            owners, incident, path, hand = footprints[name][n]
            if not (path | hand) <= incident or len(path) != n-1:
                raise ValueError("A release contact is missing")
            seen.append(owners | frozenset(i for pair in incident for i in pair))
        if seen[0] & seen[1]:
            raise ValueError("The two apertures share an owner or boundary")
    return tables


def combined(a, b):
    """The common random wait acts on the SUM, before averaging."""
    return ((x+y, p*q) for x, p in a for y, q in b)


def bounds(panel):
    """Independent bracket from the two bidiagonal inverses."""
    return tuple(map(sum, zip(*(edge.certificate((n-1)//4) for _, n in panel), strict=True)))


def readout(folder):
    tables = registers(folder)
    sessions = []
    with mp.workdps(80):
        for j, panel in enumerate(PANELS):
            spectra = [clock.entrance(tables[name][n]["measured12"]) for name, n in panel]
            lines = spectra[0] if len(panel) == 1 else combined(*spectra)
            record = clock.sample(clock.averages(lines), 2026120310+j)
            lo, hi = bounds(panel)
            if not record["phase"][0] <= lo <= hi <= record["phase"][1]:
                raise ArithmeticError("The receiver missed the certified phase")
            sessions.append(dict(panel=panel, **record))
    single = sessions[0]["phase"]
    prediction = tuple(2*v for v in single)
    ratios = []
    for row in sessions[1:]:
        lo, hi = row["phase"]
        ratios.append((lo/single[1], hi/single[0]))
    if not (ratios[0][0] <= 1 <= ratios[0][1] and ratios[1][0] <= 2 <= ratios[1][1]
            and ratios[2][1] < 2 < ratios[3][0]):
        raise ArithmeticError("The length controls did not resolve the predicted contrast")
    return dict(predicted_pair=prediction, ratios=ratios, samples=sessions)


if __name__ == "__main__":
    print(json.dumps(readout(Path(sys.argv[1])), allow_nan=False))
