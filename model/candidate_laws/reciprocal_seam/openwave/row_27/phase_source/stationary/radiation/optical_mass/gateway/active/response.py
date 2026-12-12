"""Exchange the role of sender and receiver in the gateway clock comparison."""

from pathlib import Path
import argparse
import json

import numpy as np

from .. import read as passive

gate = passive.gate
H = gate.H
K = gate.KAPPA
W = 4
LAGS = 352
CHOICES = 3
RADII = np.array([16, 20, 24, 28, 32, 40, 48, 56, 64])
HERE = Path(__file__).resolve().parent


def transfer(angle, delta, sign, h=H):
    """Both exits at the sender. Delta is a Weyl commutator angle."""
    y, _ = gate.exits(angle, sign, h)
    shifted, _ = gate.exits(angle + delta, sign, h)
    return np.sum(y.conj() * shifted, axis=-1)


def active(delta, angle=0.0, h=H):
    """A marked red hand instead of the same blue hand at the sender."""
    return transfer(angle, delta, -1, h) - transfer(angle, delta, 1, h)


def work(angle):
    rows = []
    for sign in (1, -1):
        y, dy = gate.exits(angle, sign)
        first = 1j * W * np.vdot(y, dy)
        assert abs(first.imag) < 1e-14
        rows.append(dict(current=first.real, squared=W**2 * np.vdot(dy, dy).real))
    delta = rows[1]["squared"] - rows[0]["squared"]
    return dict(
        angle=angle, blue=rows[0], red=rows[1], work_delta=6 * H * delta / (2 * K)
    )


def green(points):
    """One raw electric circulation at record zero, no periodic image."""
    assert LAGS + abs(points).max() < passive.t.f.PERIOD
    kick = np.zeros((3, 3))
    kick[1, 1] = -6 * H
    kick[tuple((1 + passive.t.m.U).T)] = H
    return passive.t.f.lens.history(kick, LAGS, points)


def differences(response, variance):
    """Secondary colour tomography for a directly addressed pair of encounters."""
    delta = W**2 * response / K
    # The difference is independent of the first magnetic angle.
    kernel = active(delta)
    np.testing.assert_allclose(
        kernel, 2 * np.sin(H) * np.sin(delta / 2) ** 2, atol=1e-15, rtol=0.0
    )
    x0 = passive.V ** (W**2) * np.exp(-(W**2) * variance / (2 * K**2))
    return 1j * np.sin(H) * x0 * kernel.real


def signed_hits(response, variance):
    """Check the second gate by its two raw probabilities on displaced copies."""

    def hand(x):
        return gate.observe(variance, passive.V, signal=x, w=W)[0]

    d = W * response
    return np.sin(H) * (hand(0 * d) - 0.5 * (hand(d) + hand(-d)))


def packet(R, sites, psi, response, variance):
    dm = differences(response, variance)
    impulse = np.conj(dm * np.exp(-1j * H))
    summed = impulse[1:].sum(axis=0)
    x0, dx = gate.drift(sites, psi, summed)
    assert np.max(abs(x0)) < 1e-12
    estimated = gate.incoming(sites, psi, summed.imag)
    np.testing.assert_allclose(dx, estimated, rtol=0.0, atol=2e-14)
    home = np.where(np.all(sites == 0, axis=1))[0].item()
    assert np.all(response[:R, home] == 0)
    taps = [R - 1, 4 * R, LAGS]
    calc = signed_hits(response[taps, home], variance[home])
    np.testing.assert_allclose(dm[taps, home], calc, atol=1e-15, rtol=0.0)
    slots = CHOICES**2 * LAGS * len(sites)
    return dict(
        radius=int(R),
        quadrature_changes=(dm[taps, home].imag / 2).tolist(),
        lag_4R_flux=response[4 * R, home],
        sum_x=dx[0],
        per_draw_x=dx[0] / slots,
        predicted_x=estimated[0] / slots,
        early_x=gate.incoming(sites, psi, impulse[4 * R].imag)[0]
        / (CHOICES**2 * len(sites)),
        late_x=gate.incoming(sites, psi, impulse[-1].imag)[0]
        / (CHOICES**2 * len(sites)),
    )


def replay():
    sites, psi = gate.packet()
    xy = sites[None, :, :] + np.stack([RADII, np.zeros_like(RADII)], axis=1)[:, None, :]
    assert LAGS + abs(xy).max() < passive.t.c.CROP
    G = green(xy)
    rows = {}
    for name in ("blank", "standing"):
        variance = (
            np.zeros(xy.shape[:2])
            if name == "blank"
            else passive.vs(xy).reshape(xy.shape[:2])
        )
        rows[name] = [
            packet(R, sites, psi, G[:, j], variance[j]) for j, R in enumerate(RADII)
        ]
    return dict(
        choices_per_hit=CHOICES,
        lags=LAGS,
        sites=len(sites),
        slots=CHOICES**2 * LAGS * len(sites),
        currents=[work(x) for x in (0.0, 0.2, 1.1)],
        work_per_sender_draw=-6 * H * W**2 * np.sin(H) / (2 * K * CHOICES),
        readings=rows,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    data = replay()
    if args.verify:
        passive.compare(data, json.loads((HERE / "readings.json").read_text()))
        print(
            "Verified active exchange, outgoing work and two-hit colour/position records."
        )
    else:
        print(json.dumps(data, indent=2, allow_nan=False))
