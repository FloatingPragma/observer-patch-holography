"""Keep the integer probabilities consumed by each seeded sampler distinct from its counts."""

import json

import numpy as np

from .transfer import HERE


class Inputs:
    """Capture a fresh calculation or check it against the inputs to a published draw."""

    def __init__(self, path=None):
        self.expected = None if path is None else json.loads((HERE / path).read_bytes())
        self.rows = []

    def units(self, values, unit):
        scaled = np.asarray(values)*unit
        if self.expected is None:
            v = np.rint(scaled).astype(np.int64)
        else:
            den, row = self.expected[len(self.rows)]
            if den != unit:
                raise ValueError("Probability unit changed")
            v = np.asarray(row)
            # Check every probability before replaying. Large powers amplify
            # small platform differences in the diagonalization of a list.
            if v.shape != scaled.shape or not np.all(abs(scaled-v) <= .51+unit*5e-8):
                raise ValueError(f"Different release probabilities at input {len(self.rows)}")
        self.rows.append([unit, v.tolist()])
        return v

    def rates(self, values, unit):
        return self.units(values, unit)/unit

    def finish(self):
        if self.expected is not None and len(self.rows) != len(self.expected):
            raise ValueError("Different number of simulated questions")


def reproduce(name, report, *, write=False):
    from .. import records

    path = name+"_rates.json"
    grid = Inputs(None if write else path)
    result = report(grid)
    grid.finish()
    if write:
        records.save("passage/"+path, grid.rows)
        records.save("passage/"+name+".json", result)
    return result
