"""An address control for two local estimates across complete spheres."""

from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
reader = run_path(str(HERE / "forecast.py"))
from screen import FACES, Screen


def protected():
    # Repeat the whole-sphere placement with exact integer addresses.
    rng = np.random.default_rng(1)
    faces = rng.choice(20, 5, replace=False)
    positions = [f.as_integer_ratio() for f in rng.random(5)]
    assert len(set(faces)) == 5
    assert all(4**27 % d == 0 for _, d in positions)
    for level in range(7, 203):
        width = 4**level
        names = {0, 3}
        for face, (p, d) in zip(faces, positions, strict=True):
            names.add(int(face) * width + (p * width) // d)
        assert all(h % 257 != 139 for h in names)
    assert names == reader["physical"]()["PROTECTED"]
    # Also check every offset in the fixed-size control.
    for r in range(8):
        for h in names:
            face, local = divmod(h, width)
            assert (pow(4, r, 257) * face + local) % 257 != 139


def compare():
    protected()
    assert pow(4, 4, 257) == 256 and pow(4, 8, 257) == 1
    assert [i for i, t in enumerate(FACES) if 0 in t] == list(range(5))
    assert all(t[0] == 0 for t in FACES[:5])
    # Each such corner has prefix 00...0 followed by the seven local digits.
    width = 4**7
    graph = Screen(7).across
    face, local = np.divmod(graph, width)
    cap = 15 * run_path(str(HERE / "capacity.py"))["CAP"][0]

    def rows(u):
        # Check the whole contact, including the shell just outside the cut.
        assert (face[u // 2] < 5).all()
        return tuple(neighbours[u // 2, :, u % 2])

    stations = 2 * graph[:, :, None] + np.array([1, 0])
    for r in range(8):
        offset = pow(4, r, 257)
        drains = (offset * face + local) % 257 == 139
        neighbours = np.where(drains[:, :, None], -1, stations)
        result = []
        for u in (0, 276):
            links, outside, _ = reader["collar"](rows, u, 192)
            result.append(reader["enclose"](links, outside, cap))
        yield r, tuple(result)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for residue, bounds in compare():
        print(residue, bounds)
