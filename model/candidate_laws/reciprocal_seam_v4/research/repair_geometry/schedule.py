"""Compile a registered exposure into local contact records, including idle phases."""

import numpy as np
from scipy.linalg import expm

from ...dynamics import PHASE_DENOMINATOR, RATE, Sector
from ...source import check_chart
from ..free_records.box import cli
from .probe import WAITS


def compile_visits(s, n, reverse=False, park=False):
    # Keep the same ordered visits at each holder. Delay the phase on any
    # waiting link until its next visit or the terminal readout.
    waiting = [0] * len(s.edges)
    phase = np.asarray(s.fluxes) ** 2 / PHASE_DENOMINATOR
    eye = np.eye(len(s.words))
    result = eye.astype(complex)
    for k in range(n):
        used = s.layers[k % len(s.layers)]
        for i in range(len(s.edges)):
            if i not in used and not park:
                waiting[i] += 1
        for i in sorted(used, reverse=reverse):
            result *= np.exp(-1j * waiting[i] * phase[:, i, None])
            h = np.diag(phase[:, i]) + RATE * (eye - eye[s.swaps[i]])
            result = expm(-1j * h) @ result
            waiting[i] = 0
    return result * np.exp(-1j * (phase @ waiting))[:, None]


def read(mounted=False):
    chart = check_chart(mounted)
    s = Sector(((16, 12), (0, 16)), {0: 0, 16: 5, 12: 4}, (0, 0))
    assert s.layers == ((0,), (1,))
    rows = []
    hit = np.asarray([w[s.owners.index(16)] == 5 for w in s.words])
    for n in WAITS:
        v = compile_visits(s, n)
        control = compile_visits(s, n, park=True)
        exact = np.column_stack([s.evolve(n, x) for x in np.eye(len(s.words))])
        np.testing.assert_allclose(v, exact, rtol=0, atol=2e-13)
        rows.append(
            dict(
                count=n,
                home=float(sum(abs(v[hit, 0]) ** 2)),
                no_idle_phase=float(sum(abs(control[hit, 0]) ** 2)),
            )
        )
    return dict(level1=chart["manifest_sha256"], readings=rows)


if __name__ == "__main__":
    cli(read, __file__)
