"""Check the local exclusion without the shared track builder."""

import numpy as np
from ...unison import observer
from ..read import records, tracks
from ..stop.read import angle
from . import law, return_bounds
from .read import observed


def test_isolated_trip():
    original = law.trial("spindle", 1, 63192, "aligned")
    info, tape = observer.delivered(*original, who=0, corner_bundle=True)[:2]
    result = return_bounds.read(info, tape, "spindle", "aligned")[0]
    assert result["counts"]["clean"] == result["counts"]["unit_straight"] == 1
    assert result["best"] is None
    # Compare against a separately aligned two-ended track and phase ratios.
    _, data = records(info, tape, law.WIDTH)
    edges, hits, near, marks, unit, c, _, _, extra = data
    book, events = tracks(edges, hits, near, marks, unit, c)
    taps = extra[:, :, 6:].reshape(*hits.shape, 4)
    seen = 0
    for home in range(len(near)):
        lab = tape["lab"][:, home, -law.WIDTH :]
        for k in range(1, len(lab) - 3):
            block = lab[k : k + 4]
            candidate = return_bounds.visit(block)
            if candidate is None:
                continue
            port, q, t, x, phi, theta = candidate
            seen += 1
            r = block[:, 6:-18].reshape(4, 3, 26)
            ps = np.argmax(r[:, :, 10], axis=1)
            before, after, blind = return_bounds.reconstruct(r, phi, theta, port)
            assert blind.width() < 0.01 and not blind.admits(0)
            assert blind.l <= x[1] + 1e-6 and blind.h >= x[1] - 1e-6
            # Keep only the two port addresses, outer fringe pairs and
            # the transfers on the two other contacts after selection.
            hidden = np.full(r.shape, np.nan)
            hidden[[0, 3], :, 10] = r[[0, 3], :, 10]
            hidden[[1, 3], :, 4:6] = r[[1, 3], :, 4:6]
            hidden[1, ps[0], 2] = r[1, ps[0], 2]
            hidden[3, ps[3], 2] = r[3, ps[3], 2]
            u, v = phi.copy(), theta.copy()
            u[1] = v[1] = np.nan
            got = return_bounds.reconstruct(hidden, u, v, port)
            assert [z.values() for z in got] == [
                z.values() for z in (before, after, blind)
            ]
            for s in range(3):
                a = k + s + 1
                pair = tuple(sorted([home, near[home, ps[s]]]))
                key = a, pair
                assert book[key] == (
                    a + 1,
                    tuple(sorted([home, near[home, ps[s + 1]]])),
                )
                _, _, legs, before, after = events[key]
                assert legs[-1][1] == q
                assert angle(before, after).admits(phi[s])
                old = taps[a - 1, home, ps[s], :2]
                new = taps[a, home, ps[s + 1], :2]
                assert observed(old, new, False).admits(theta[s])
            broken = block.copy()
            broken[2, 6 + 26 * port + 10] += 1000000
            assert return_bounds.visit(broken) is None
    assert seen == 1


def test_return_with_unknown_scale():
    t = np.array([0.002781, 1.0, 0.122691])
    for phase in ([0.015770, 0.014713, 0.014556], [0.072837, 0.067958, 0.067235]):
        assert return_bounds.margin(t, np.array(phase)) > 0.112
    # A clock inferred solely from the changes of share would fit the return.
    midpoint = np.sqrt(1 - 0.120071**2)
    assert return_bounds.margin(t, np.array([1.0, midpoint, 1.0])) < 0


def test_mixed_spans():
    # Forward model with arbitrary weight and transverse response.
    for mass, radius in [(0.23, 0.23), (0.32, 1.2), (0.5, 0.64)]:
        lengths = [0.19, 0.35]
        fringes = [return_bounds.obs(round(radius * z, 6), 1.01e-6) for z in lengths]
        theta = mass * sum(lengths) / radius
        phi = mass * theta / 2
        recovered = return_bounds.intervals(round(phi, 6), round(theta, 6), fringes)
        assert all(
            band.admits(z) and band.width() < 0.001
            for band, z in zip(recovered, lengths, strict=True)
        )
