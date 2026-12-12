"""Separate a common rescaling from a local current in a measured optical doublet."""

import cmath
import json
import math
from pathlib import Path

import numpy as np

from ..line import Survey, shell
from ...measure import receipt, require

HERE = Path(__file__).resolve().parent
RUN = "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"


def compare_windows(data):
    # Each station compares phasors at its own early and late appointments.
    def read(values, trial, station):
        def z(k):
            return complex(*values[k][trial][station])

        return z(1) / z(0)

    raw = data["two_windows"]
    control = data["control_high"]
    scale = data["links"] * math.acos(2 / 3)
    rows = {}
    for station, face in enumerate(data["ports"][2:]):
        pairs = []
        for mode in range(2):
            low = read(raw, 2 * mode + 1, station)
            high = read(raw, 2 * mode, station)
            planted = read(control, mode, station)
            pairs.append([2 * cmath.phase(x / low) / scale for x in (high, planted)])
        (bright, injected), (dark, shifted) = pairs
        rows[str(face)] = dict(
            common=dark,
            selective=bright - dark,
            mean=(bright + dark) / 2,
            control_common=shifted,
            control_selective=injected - shifted,
        )
    return rows


def apertures(s, modes):
    # The rows of C U, before normalizing the columns by their area norms.
    couplings = np.array(
        [sum(sign * modes[face] for face, sign in pair) for pair in s.full.sides]
    )
    pentagons = sorted(f for f, d in s.dual.degree() if d == 5)
    rim = set().union(*(s.full.curl[f] for f in pentagons))
    owners = {o for e in rim for o in s.full.seams[e]}
    active = {i for i, edge in enumerate(s.full.seams) if owners.intersection(edge)}
    spokes = active - rim
    require(len(pentagons) == 12 and len(rim) == len(spokes) == 60, "Stars")
    require(np.all(np.abs(couplings[sorted(rim)]) == [3, 0]), "Rim")
    require(np.all(couplings[sorted(spokes)] == 0), "Spokes")
    other = next(i for i, c in enumerate(couplings) if c[1] != 0)
    return dict(
        pentagons=list(map(int, pentagons)),
        rim=len(rim),
        spokes=len(spokes),
        sensitive=int(np.count_nonzero(couplings[:, 1])),
        control_edge=list(map(int, s.full.seams[other])),
        control_projection=couplings[other].tolist(),
    )


def experiment():
    data = json.loads((HERE.parent / "readings.json").read_text())
    s = Survey(4)
    run = receipt(s)
    require(run == data["chart"] and run["manifest_sha256"] == RUN, "Clock release")
    root = HERE.parents[4] / "row_26/vacuum_release/resonant/modular"
    source = json.loads((root / "readings.json").read_text())
    require(all(run[k] == v for k, v in source["run"].items()), "Rim release")
    forecasts = {}
    for name, row in source["rows"].items():
        x, y = row["sum_currents"]
        mode = (x + 16 * y) / (32 * 2880 * math.sqrt(5))
        forecasts[name] = dict(
            work=round(-(x + y) / 2, 9), bright=round(mode, 13), dark=0
        )
    return dict(
        run=source["run"],
        geometry=apertures(s, shell(s)),
        receivers=compare_windows(data),
        weak_rate_derivatives=forecasts,
    )


if __name__ == "__main__":
    print(json.dumps(experiment(), indent=2))
