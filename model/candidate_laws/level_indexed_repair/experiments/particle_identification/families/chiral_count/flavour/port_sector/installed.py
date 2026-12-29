"""Check the mixed operator at degrees one and two on the installed 13-contact chart."""

from itertools import product
from pathlib import Path
from runpy import run_path

import numpy as np


def main():
    here = Path(__file__).resolve().parent
    audit = run_path(str(here.parents[4] / "spectrometer/symmetry/read.py"))
    assert audit["sectors"]()["realProbeBlocks"] == [2, 3, 8]
    ports, multiply = audit["ports"], audit["multiply"]
    identity = np.eye(12, dtype=np.int64)
    graph = np.zeros_like(identity)
    for j, neighbors in enumerate(ports.RINGS):
        graph[j, list(neighbors)] = 1
    # Exact projector numerators with common denominator 60 over Z[phi].
    odd = identity - identity[list(ports.OPPOSITE)]
    weak = (3 * odd @ (5 * identity - graph), 6 * odd @ graph)
    colour = (60 * identity - 5 * np.ones_like(identity) - weak[0], -weak[1])
    full = (ports.A.reshape(12, -1), ports.B.reshape(12, -1))

    def generators(axes):
        a, b = multiply(axes, full)
        return list(zip(a.reshape(12, 13, 13), b.reshape(12, 13, 13), strict=True))

    weak_commands, colour_commands = generators(weak), generators(colour)
    for x, y in product(weak_commands, colour_commands):
        assert not any(part.any() for part in multiply(x, y))
    # For a positive wedge witness take v=Xe, w=Yf. Their ranges are
    # orthogonal because X and Y are skew-adjoint and XY=YX=0.
    for command in (weak_commands[0], colour_commands[0]):
        assert all(np.array_equal(m, -m.T) for m in command)
        assert any(part.any() for part in multiply(command, command))
    print("All 144 weak/colour products vanish on one chart.")
    print("Both squared commands at port 0 have nonzero range, giving a mixed wedge.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
