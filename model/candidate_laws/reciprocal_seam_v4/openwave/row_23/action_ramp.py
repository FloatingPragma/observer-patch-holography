"""An identity-ramp assignment and its lowest two charged-pair readouts."""

import json
from pathlib import Path

from flint import acb, acb_mat, arb, ctx
import numpy as np
from scipy.linalg import expm

from . import action_gaps as a

OUT = Path(__file__).with_suffix(".json")
TURN = 2 * np.pi
CENTRE = 0.9538919544


def exact_prices(source):
    eye = np.eye(66, dtype=int)
    squares = np.diag(np.sum(np.array(source.fluxes) ** 2, axis=1))
    electric = acb_mat(squares.tolist()) / 108
    return [
        electric
        + acb_mat(sum(eye - eye[source.swaps[k]] for k in layer).tolist())
        * arb.pi()
        / 4
        for layer in source.layers
    ]


def sample(price, t):
    left, right = (expm(-1j * t * h) for h in price)
    phases, vectors = a.edge.spectrum(right @ left)
    n = round((t * np.trace(price.sum(axis=0)) - phases.sum()) / TURN)
    assert 0 <= n <= len(phases)
    phases[:n] += TURN
    return phases, vectors


def certify(source, profiles):
    """Every sample is checked by complex intervals. Points are exact floats."""
    times = sorted(
        {CENTRE + (end - CENTRE) / 3**i for end in (0, 1) for i in range(17)} | {CENTRE}
    )
    assert times[0] == 0 and times[-1] == 1
    with ctx.workprec(90):
        pa, pb = exact_prices(source)
        trace = sum((pa[i, i] + pb[i, i]).real for i in range(66))
        eye = acb_mat(np.eye(66, dtype=int).tolist())
        price = a.scores(source)
        last_t, last = arb(0), 2 * arb.pi()
        for t in times[1:]:
            angles, vectors = sample(price, t)
            u = acb_mat(vectors.tolist())
            phases = acb_mat(66, 66)
            for i, value in enumerate(angles):
                phases[i, i] = acb(0, -float(value)).exp()
            f = (pb * acb(0, -t)).exp() * (pa * acb(0, -t)).exp()
            for residual in (u.conjugate().transpose() * u - eye, f * u - u * phases):
                assert all(abs(z) < arb("1e-12") for z in residual.entries())
            alpha = list(map(arb, angles.tolist()))
            assert abs(sum(alpha) - trace * t) < arb("1e-9")
            margin = 2 * arb.pi() - (max(alpha) - min(alpha)) - arb("2e-9")
            assert margin > arb("1.4e-7")
            assert margin + last > arb("8.2") * (arb(t) - last_t)
            last_t, last = arb(t), margin
        # At the unit endpoint column errors give small individual ray errors.
        assert len(times) == 35
        assert sorted(range(66), key=lambda i: angles[i])[:3] == [3, 4, 5]
        assert all(
            x > 2 * arb.pi() if i < 3 else 0 < x < 2 * arb.pi()
            for i, x in enumerate(alpha)
        )
        assert min(
            abs(phases[i, i] - phases[j, j]) for i in range(66) for j in range(i)
        ) > arb(".00086")
        adj = u.conjugate().transpose()
        h = adj * (pa + pb) * u
        assert all((h[3, 3] - h[i, i]).real > arb(".233") for i in range(66) if i != 3)
        assert all((h[i, i] - h[1, 1]).real > arb(".646") for i in range(66) if i != 1)
        assert arb(".3339") < alpha[4] - alpha[3] < arb(".3341")
        assert arb(".3371") < alpha[5] - alpha[3] < arb(".3372")
        for x, target in zip(profiles, (5, 4), strict=True):
            assert np.array_equal(x, x.astype(int))
            op = acb_mat(np.diag(x.astype(int)).tolist())
            assert abs((adj * op * u)[3, target]) > arb(".00002")
            if target == 5:
                assert (adj * op * op * u)[3, 3].real > arb(".214")
        return len(times)


def read():
    s, _, mirror, profiles, _ = a.edge.apparatus()
    price = a.scores(s)
    angles, u = sample(price, 1)
    cost = np.diag(u.conj().T @ price.sum(axis=0) @ u).real
    phases = angles % TURN
    parity = np.diag(u.conj().T @ u[mirror]).real.round().astype(int)
    ground = int(angles.argmin())
    cheaper = int(cost.argmin())
    signals = []
    for target, port in ((4, 1), (5, 0)):
        x = profiles[port]
        centre = round(float(angles[target] - angles[ground]), 8)
        gap = phases[None, :] - phases[:, None]
        obs = u.conj().T @ (x[:, None] * u)
        c = np.sum(a.edge.window(gap - centre) * abs(obs) ** 2) / 66
        signals.append(
            dict(
                target=target,
                parity=int(parity[target]),
                port=a.edge.PROFILES[port][0],
                centre=centre,
                gap=float(angles[target] - angles[ground]),
                predicted_power=float(abs(obs[ground, target]) ** 2 / 66),
                return_mean=[float(c.real), float(c.imag)],
            )
        )
    alternatives = []
    for index in (ground, cheaper):
        launched = np.exp(-0.5j * profiles[0]) * u[:, index]
        amplitude = u.conj().T @ launched
        # Actual finite wait before scoring both active prices on fresh trials.
        # The delay filter acts on an observable at the end, so take its
        # opposite phase (adjoint channel) instead.
        price_reading = a.waiting(-phases, u, price.sum(axis=0))
        alternatives.append(
            dict(
                index=index,
                phase=float(angles[index]),
                price=float(cost[index]),
                moved=float(1 - abs(amplitude[index]) ** 2),
                phase_change=float(abs(amplitude) ** 2 @ angles - angles[index]),
                price_change=float(
                    np.vdot(launched, price_reading @ launched).real - cost[index]
                ),
                nonzero_central_cut=float(
                    abs(u[profiles[0] != 0, index]) @ abs(u[profiles[0] != 0, index])
                ),
            )
        )
    return dict(
        scope="Identity ramp is a supplied mathematical interpolation. No fractional visit is measured.",
        manifest_sha256=a.edge.p.c.waves.step.PIN,
        holders=a.edge.p.PATH,
        lifted_indices=np.where(angles >= TURN)[0].tolist(),
        minima=alternatives,
        cut_margin_at_centre=float(TURN - np.ptp(sample(price, CENTRE)[0])),
        comparisons=signals,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
