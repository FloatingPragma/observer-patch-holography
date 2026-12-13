"""Calibrate a reciprocal electric response from terminal cut frequencies."""

import numpy as np

from ..row_15 import nine_meter as m

s = m.s
TIMES = np.array([2, 1, 0, 3, 2, 1, 0, 1])
HEIGHT = np.array([0, -1, -2, -1, -2, -3, -4, -3])
STOP = 20
THETA = np.arange(1, 10) * 2 * np.pi / 19
W = np.linalg.solve(2 * np.sin(np.arange(1, 10)[:, None] * THETA), np.arange(1, 10))


def clock(n):
    return 2 * ((n + 3 - TIMES) // 4) + HEIGHT - 1


def table(c):
    g = s.Guide()
    E = g.data[-1][:, :8]
    keep = g.data[0][:, 9] == c
    assert np.ptp(E[keep], axis=0).max() <= 9
    v = m.bank(c)[0].reshape(-1, 5)
    steps = [g.layer(links) for links in m.LAYERS]
    responses = []
    examples = []
    for offset in range(4):
        # One source at a time. Keep all 18 finite pulses, with both signs.
        x = v[:, :, None, None] * np.exp(
            1j * E[:, None, :, None] * np.r_[THETA, -THETA]
        )
        y = x.reshape(-1, 8 * 18)
        run = []
        for j in range(STOP):
            y = steps[(offset + j) % 4] @ y
            prob = (abs(y.reshape(-1, 5, 8 * 18)) ** 2).sum(1)
            mean = (E.T @ prob).reshape(8, 8, 18)
            if offset == 0 and j == 2:
                examples.append(m.record(mean[0, 1]))
            run.append((mean[:, :, :9] - mean[:, :, 9:]) @ W)
        responses.append(run)
        v = (steps[offset] @ v.ravel()).reshape(-1, 5)
    return dict(cut0_at_three_from_1=examples[0], response=m.record(responses))


def probes(c):
    """Independent direct launches, with a coherent impulse on four cuts."""
    g = s.Guide()
    w = g.data[-1][:, :8]
    local = [(np.eye(5) + p - 1j * (np.eye(5) - p)) / 2 for p in g.signs]
    gates = [s.p.e.m.gate(k, g.data, local) for k in range(8)]
    drift = np.exp(-1j * g.d.sum(1))
    rows = []
    for parity in (0, 1):
        cuts = np.arange(parity, 8, 2)
        # The pulses use c=1 for even cuts and c=0 for odd cuts.
        start = [next(n for n in range(12) if clock(n)[i] == 1 - parity) for i in cuts]
        signals = np.array([[1, 1, 1, 1], [1, -1, 1, -1], [1, 1, -1, -1]]) / 2
        eps = 1e-5
        phases = np.r_[signals, -signals] * eps
        x = np.repeat(m.bank(c)[0].reshape(-1, 5, 1), len(phases), axis=2)
        for n in range(max(start) + 13):
            for col, (i, first) in enumerate(zip(cuts, start, strict=True)):
                if n == first:
                    x *= np.exp(1j * w[:, None, i, None] * phases[:, col])
                if n - first in (4, 8, 12):
                    result = w[:, i] @ (abs(x) ** 2).sum(1)
                    rows.append(
                        dict(
                            cut=int(i),
                            elapsed=n - first,
                            reports=np.rint(result * 1e12).astype(int).tolist(),
                        )
                    )
            x *= drift[:, None, None]
            for k in m.LAYERS[n % 4]:
                gates[k](x)
    return rows


def read(mounted=False):
    return dict(
        **s.wiring(mounted),
        unit=s.UNIT,
        probe_unit=10**12,
        N=table(4),
        P=table(5),
        N_probe=probes(4),
        P_probe=probes(5),
    )


verify = s.replay("N", "P", "N_probe", "P_probe")
if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
