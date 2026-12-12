"""Momentum-transfer detector on a spectrally resolved branch."""

from . import measure as M
import numpy as np


def meter(data, lines):
    w, flux, connected, start, *_ = data
    q = (flux - np.roll(flux, 1, axis=1)) / 3
    assert np.array_equal((q * 3).astype(int), M.Q[w])
    p = abs(lines[0][0].reshape(-1, 5)) ** 2
    p = p.sum(axis=1)
    live = p @ connected
    dx = (M.X[None, :] - start[:, None] + M.N) % M.N - 3.5
    shells = np.column_stack(
        [(q * (abs(dx) == r)).sum(axis=1) for r in (0.5, 1.5, 2.5, 3.5)]
    )
    mean = (p * connected) @ shells / live
    result = dict(
        contiguous=live,
        shells=mean.tolist(),
        second_moment=mean @ np.array([0.5, 1.5, 2.5, 3.5]) ** 2,
        probes=[],
    )
    for k, (psi, e, r) in enumerate(lines):
        theta = M.PITCH * k
        phase = np.exp(1j * theta * (start + 3.5)) * connected
        charge = q @ np.exp(1j * theta * M.X)
        d = np.repeat(phase, 5) * lines[0][0]
        f = np.repeat(charge, 5) * lines[0][0]
        centre = np.vdot(psi, d)
        signed = np.vdot(psi, f)
        plus = abs(centre + signed) ** 2
        minus = abs(centre - signed) ** 2
        take = abs(centre) ** 2
        assert abs((signed / centre).imag) < 1e-6
        result["probes"].append(
            dict(
                bin=k,
                energy=e,
                residual=r,
                gain=e - lines[0][1],
                phase_hit=take,
                conditional_hit=take / live,
                signed_ratio=(plus - minus) / (4 * take),
                charge_weight=np.vdot(f, f).real,
                charge_hit=abs(signed) ** 2,
                plus_x25=plus,
                minus_x25=minus,
            )
        )
    return result
