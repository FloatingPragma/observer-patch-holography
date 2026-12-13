"""Three appointments for a common charge profile and a colour control."""

from itertools import product

import numpy as np

from . import low_four as f
from .spare_rank import gram, rates

s = f.s
DELAYS = (0, 9, 12)


def read(mounted=False):
    frames = f.f.four()
    g = s.Guide()
    w = g.data[0]
    done = g.layer(s.LAYERS[-1]) @ frames[-1]
    z = np.diag(frames[0].conj().T @ done)
    assert np.linalg.norm(done - frames[0] * z) < 1e-10
    tri = w[:, :9].reshape(-1, 3, 3)
    ok = ((tri == 1).sum(2) == 2).all(1)
    stops = []
    for v, a in zip(frames, f.panels(), strict=True):
        row = {k: rates(a[k]) for k in ("N", "P", "N_core", "N_shell", "P_core")}
        for name, c in (("N", 4), ("P", 5)):
            row["bare_" + name] = rates(gram(v.reshape(-1, 5, 4)[ok & (w[:, 9] == c)]))
        stops.append(row)
    return dict(
        **s.wiring(mounted),
        unit=s.UNIT,
        delays=list(DELAYS),
        angle=np.rint(np.angle(z) * s.UNIT).astype(int).tolist(),
        stops=stops,
    )


def two_delay_cover(effects):
    """Cover three relative phases in turns and the probability of stop two."""
    offsets = np.array(list(product((-1, 1), repeat=4)))
    phase_radius = np.array([0, 1, 1, 1])
    spread = (phase_radius[:, None] + phase_radius[None, :]) ** 2 * (1 - np.eye(4))
    cells = np.full((1, 4), 0.5)
    counts = []
    for depth in range(8):
        half = 2.0 ** (-depth - 1)
        r = 2 * np.pi * half
        u = np.exp(2j * np.pi * np.column_stack((np.zeros(len(cells)), cells[:, :3])))
        turned = effects[None] * u.conj()[:, None, :, None] * u[:, None, None, :]
        p = cells[:, 3, None, None, None]
        # Search for one fixed bad launch at each possible offset and score.
        v = np.linalg.eigh((1 - p) * effects[None] + p * turned)[1][:, :, :, 0]
        assert np.max(abs(np.linalg.norm(v, axis=2) - 1)) < 1e-12
        gram_v = v.conj()[:, :, :, None] * v[:, :, None, :]
        a = (gram_v * effects[None]).sum((2, 3)).real
        h = gram_v * turned
        first = 2 * r * abs(h.sum(2).imag[:, :, 1:]).sum(-1)
        remainder = 0.5 * r * r * (abs(h) * spread).sum((2, 3))
        b = h.sum((2, 3)).real + first + remainder
        bound = a + (b - a) * cells[:, 3, None] + half * abs(b - a)
        split = bound.min(1) >= -0.0001
        counts.append([len(cells), int(split.sum())])
        if not np.any(split):
            return counts
        cells = (cells[split, None, :] + offsets[None] * half / 2).reshape(-1, 4)
    raise ValueError("two-stop exclusion unresolved")


verify = s.replay("angle", "stops")
if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
