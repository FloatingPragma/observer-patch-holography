"""Can the first live price be matched while keeping a parked-arm phase signal?"""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import neighbour_phase as m


OUT = Path(__file__).with_suffix(".json")
UNIT = m.UNIT


def measure(g, n):
    v = g.evolve(n)
    field = np.array(g.fluxes)
    squares = abs(v) ** 2 @ (field**2).sum(axis=1)
    (k,) = g.layers[n % 3]
    odd = np.linalg.norm(v - v[g.swaps[k]]) ** 2 / 4
    assert abs(g.work(v, (k,))["total"] / 6 - squares / 108 - np.pi / 2 * odd) < 1e-14
    return [round(x * UNIT) for x in (squares, odd)]


def local_port(g, n):
    """Read the even combination on 950,917 with calibrated analyser phases."""
    v = g.evolve(n)
    holder = g.owners.index
    indices = [
        i for i, w in enumerate(g.words) if w[holder(950)] == 4 and w[holder(917)] == 0
    ]
    a, b = v[indices], v[g.swaps[1, indices]]
    for i in indices:
        assert g.fluxes[i] == g.fluxes[g.swaps[1, i]]
    return [round(np.linalg.norm(a + z * b) ** 2 / 2 * UNIT) for z in (1, -1, 1j, -1j)]


def run():
    raw = m.OUT.read_bytes()
    assert json.loads(raw) == m.run()
    rows = {}
    for name, h in (("low", False), ("high", True)):
        u, r = m.arm(h, True), m.arm(h, False)
        rows[name] = dict(
            emitted=[measure(u, n) for n in range(3)],
            parked=[measure(r, n) for n in range(3)],
            local_port=[local_port(u, n) for n in (2, 5, 8)],
        )
    return dict(
        neighbour_phase_sha256=sha256(raw).hexdigest(),
        unit=UNIT,
        before_counts=[1, 2, 3],
        columns=["electric_square_sum", "odd"],
        local_after=[2, 5, 8],
        local_columns=["plus", "minus", "plus_i", "minus_i"],
        **rows,
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    if cli.parse_args().write:
        OUT.write_text(json.dumps(run(), indent=2) + "\n")
    else:
        assert run() == json.loads(OUT.read_bytes())
        print("Verified live prices and the local phase comparison.")
