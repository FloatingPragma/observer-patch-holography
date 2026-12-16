"""Open the 299-report boundary and repeat the original mode question."""

import json

import numpy as np

from ... import survey
from ...bulk import repeat
from .. import motion, transport
from ..fixed_fork import fork, spatial
from ..path_recoil import comparison, counter, experiment
from ..rotated_chart import chart
from . import reader


def waves(parent, small, k):
    n = len(parent.reports)
    index = {x: j for j, x in enumerate(parent.reports)}
    sites = np.array([index[x] for x in small.reports])
    rows = (sites[None, :]+n*np.arange(4)[:, None]).ravel()
    mask = np.zeros(4*n, bool)
    mask[rows] = True
    launch = counter.constant(small) @ comparison.PROBES[0]
    q = counter.coupled(small, k)
    u, s, _ = np.linalg.svd(q.toarray())
    v = u[:, -2:] @ (u[:, -2:].conj().T @ launch)
    v /= np.linalg.norm(v)
    np.testing.assert_allclose(q @ (q.conj().T @ v), s[-1]**2*v, atol=1e-12, rtol=0)
    full = np.zeros(4*n, complex)
    full[rows] = v
    return full, mask, s[-1]


def release(q, m, limit, v, mask, rng):
    """Measure return, departure beyond the original mask and loss within it."""
    times = comparison.STOPS
    out = {}
    moment = np.linalg.norm(q.conj().T @ v)**2
    for t in times:
        history, y = motion.interpolate(q, v, limit, times, m, hold=t, nodes=1024, work=True)
        excess = history[-2].real
        cost = m+excess
        variance = m*m+moment-cost**2
        if variance < -1e-10:
            raise ValueError("Invalid spread")
        overlap = np.vdot(v, y)
        if abs(overlap-history[times.index(t)]) > 1e-10:
            raise ValueError("The amplitude missed its moment calculation")
        inside = np.linalg.norm(y[mask])**2
        p = abs(overlap)**2
        rates = np.clip([p, inside-p, 1-inside], 0., 1.)
        counts = rng.multinomial(motion.COPIES, rates/rates.sum())
        if np.max(abs(counts/motion.COPIES-rates)) > motion.pad():
            raise ValueError("Check all exits of the mode detector")
        out[t] = dict(counts=counts, rates=rates)
    return dict(mean=cost, second=m*m+moment, spread=np.sqrt(max(0., variance)), stops=out)


def compare_bank(parent, small, rng):
    links, gain = fork.capacity(parent.limit)
    tree = fork.Fork(links, None)
    m = spatial.bills(tree, gain, 0.)[1]
    result = {}
    for name, k in (("standing", np.zeros(3)), ("spatial", experiment.TEST["spatial"])):
        v, mask, s = waves(parent, small, k)
        q = counter.coupled(parent, k)
        reading = release(q, m, parent.limit, v, mask, rng)
        reading["initial"] = spatial.bills(tree, gain, s)[1]
        if name == "standing":
            uniform = counter.constant(parent)
            weight = np.linalg.norm(uniform.conj().T @ v)**2
            np.testing.assert_allclose(weight, len(small.reports)/len(parent.reports),
                                       rtol=0, atol=1e-11)
            reading["threshold_weight"] = weight
            # This control uses the same full instrument, changing the launch.
            control = uniform @ comparison.PROBES[0]
            if np.linalg.norm(q.conj().T @ control) > 1e-12:
                raise ValueError("Lost the resting control")
            reading["full_control"] = motion.draw(rng, np.ones(2))
        result[name] = reading
    return result


def run():
    data = survey.recover()
    homes = {}
    first = None
    for j, home in enumerate(data.homes):
        positions = reader.addresses(data, j == 0)
        if first is None:
            first = positions
        np.testing.assert_array_equal(first, positions)
        _, stencil = repeat.recover(data, j == 0)
        parent = transport.build(data, optical=j == 0)
        small, _, _ = chart.census(parent)
        rng = np.random.default_rng([2026120202, home, 17])
        homes[home] = dict(stencil=stencil, boundary=compare_bank(parent, small, rng))
    return dict(manifest=survey.screen_inputs.MANIFEST, extract=survey.screen_inputs.EXTRACT,
                contacts=survey.screen_patch.PIN, shots=motion.COPIES,
                surface=reader.census(data, first), homes=homes)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
