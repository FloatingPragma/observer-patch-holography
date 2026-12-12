"""Predict material and light responses from a one-turn phase comparison."""

import json
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation import (
    flight as light,
)
from . import motion as m, radiation as a

Q = np.repeat(m.CHARGE, 2)
CONTROL = ((-2, 2, 1, 0, -1), (2, 1, 0, -1, -2))


def invert(b):
    return 2 * np.sin(b / (2 * a.K)) ** 2


def prep():
    orders, d, prices = m.paths_and_costs()
    edges = d.mean(axis=1)
    visibility = light.V ** (m.CHARGE**2)
    w = 1 / (17 + np.sum(visibility**-2))
    work = np.array(
        [w * (17 * e + o @ (visibility**-2) - 32) for pair in prices for e, o in pair]
    ).reshape(-1, 2)
    np.testing.assert_allclose(work[:, 0], work[:, 1], rtol=0, atol=2e-14)
    x, y = [orders.index(t) for t in CONTROL]
    mix = (work.mean() - work[y, 0]) / (work[x, 0] - work[y, 0])
    assert 0 < mix < 1
    selected = mix * edges[x] + (1 - mix) * edges[y]
    radial = (a.incidence() @ m.MESH.B) @ (m.MESH.U[1] @ m.MESH.B)
    np.testing.assert_allclose(edges @ Q**2, 0, atol=1e-14)
    slopes = -edges @ (Q**2 * radial.mean(axis=1))
    coefficients = np.array([edges.mean(axis=0), selected])
    factors = -coefficients @ (Q**2 * radial.mean(axis=1))
    return coefficients, dict(
        weight=w,
        mobility=w / 32,
        work=work.mean(),
        work_control=[work[x, 0], work[y, 0]],
        first_fraction=mix,
        moments=factors.tolist(),
        min_moment=slopes.min(),
        max_moment=slopes.max(),
        outward_orders=int((slopes > 0).sum()),
    )


def via_pilot(s, r):
    energy, b = light.packet(s)
    u = invert(b)
    two = 2 * u * (2 - u)
    integrals = np.vstack([np.zeros(len(light.ROW)), two.cumsum(axis=0)])
    value = integrals[4 * r + 1 : 4 * r + light.END + 2] - integrals[: light.END + 1]
    np.testing.assert_allclose(value, light.contrast(b, r), rtol=2e-11, atol=2e-18)
    direct, j = light.incoming()
    blank = light.lens.smooth(direct, 96)
    wave = light.lens.smooth(light.propagate(light.kernel(r), -j[:, None] * value), 96)
    return energy, light.readings(r, blank, wave)


def run():
    coeff, calibration = prep()
    mu = calibration["mobility"]
    radii = np.array([96, 120, 128, 160])
    targets = a.incidence()[None, :, :, :] + radii[:, None, None, None] * m.MESH.U[1]
    trials = []
    for s in (9, 15):
        z = a.disk(s)
        lap = 6 * z - sum(np.roll(z, tuple(d), axis=(0, 1)) for d in m.MESH.U)
        b = a.history(-a.H * lap, 512, targets)
        for k, r in [(0, 96), (2, 128)]:
            energy, optical = via_pilot(s, r)
            launches = 4 * r + 1
            flux = b[:launches, k : k + 2]
            u = invert(flux)
            three = u * (3 - 2 * u) ** 2
            factors = np.where((Q == 1)[None, None, :, None], u, three)
            direct = invert(flux * Q[None, None, :, None])
            np.testing.assert_allclose(factors, direct, rtol=2e-14, atol=1e-20)
            actual = mu * (factors.mean(axis=-1) @ coeff.T)
            summed = actual.sum(axis=0)
            scale = mu * energy * light.FLUENCE / (2 * a.K**2)
            estimate = (
                scale
                * np.array(calibration["moments"])[None, :]
                / radii[k : k + 2, None] ** 2
            )
            trials.append(
                dict(
                    width=s,
                    r=r,
                    energy=energy,
                    ages=launches,
                    centre=summed.tolist(),
                    per_trial=(summed / launches).tolist(),
                    predicted=estimate.tolist(),
                    ratio=(summed / estimate).tolist(),
                    near_age_range=[actual[:, 0, 0].min(), actual[:, 0, 0].max()],
                    near_delay=optical["delay"][0],
                    tilt=optical["theta"],
                    local_tilt=optical["local"],
                    max_record=u.max(),
                )
            )
    minimum = json.loads((m.HERE / "radiation.json").read_text())
    comparisons = []
    for k, r in enumerate([96, 128]):
        first, last = trials[k], trials[k + 2]
        bare = [
            x["examples"][0]["summed"] for x in minimum["trials"] if x["radius"] == r
        ]
        tilt = last["tilt"] / first["tilt"]
        comparisons.append(
            dict(
                r=r,
                work_ratio=last["energy"] / first["energy"],
                delay_ratio=last["near_delay"] / first["near_delay"],
                tilt_ratio=tilt,
                first_order_minimum_ratio=bare[1] / bare[0],
                loop_ratio=last["centre"][0][0] / first["centre"][0][0],
                minimum_to_tilt=bare[1] / bare[0] / tilt,
            )
        )
    return dict(calibration=calibration, trials=trials, comparison=comparisons)


if __name__ == "__main__":
    m.save(run(), "joint.json")
