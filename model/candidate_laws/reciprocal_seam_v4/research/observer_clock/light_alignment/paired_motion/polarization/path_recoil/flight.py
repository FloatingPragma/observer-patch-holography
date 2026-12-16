"""Predict the common two-charge release from one-charge records on the same banks."""

import json

import numpy as np
from scipy.sparse.linalg import expm_multiply

from ... import survey
from .. import motion, transport
from ..fixed_fork import fork, spatial
from ..rotated_chart import chart, turn
from . import comparison, counter, experiment, recoil, visits


def predict(hits):
    """The fourth input has a quarter phase on the second source."""
    a, b, same, shifted = hits/motion.COPIES
    z = (same-(a+b)/2)+1j*((a+b)/2-shifted)
    labels = a+b-2*a*b
    effect = 2*abs(z)**2
    delta = 2*np.sqrt(2)*recoil.ERR
    width = 3*recoil.ERR+2*delta*(2*abs(z)+delta)
    return dict(split=labels+effect, retained=labels, opposite=labels-effect, width=width)


def pair(columns, mask, sign=-1):
    """Sum occupations at every output, including both regions' same-side outcomes."""
    a, b = columns.T
    weights = abs(np.outer(a, b)+sign*np.outer(b, a))**2/2
    values = np.array([weights[np.ix_(mask, mask)].sum(),
                       weights[np.ix_(mask, ~mask)].sum()+weights[np.ix_(~mask, mask)].sum(),
                       weights[np.ix_(~mask, ~mask)].sum()])
    if abs(values.sum()-1.) > 1e-10:
        raise ValueError("Missing a two-charge outcome")
    return values/values.sum()


def totals(columns, mask):
    a, b = np.sum(abs(columns[mask])**2, axis=0)
    return np.array([a*b, a*(1-b)+(1-a)*b, (1-a)*(1-b)])


def compare(single, independent, mask, rng, paid):
    a, b = single.T
    rates = np.array([np.linalg.norm(v[mask])**2 for v in
                      (a, b, (a+b)/np.sqrt(2), (a+1j*b)/np.sqrt(2))])
    hits = recoil.observe(rng, rates)
    forecast = predict(hits)
    np.testing.assert_allclose(paid, pair(independent, mask), rtol=0, atol=1e-10)
    trials = {}
    for name, probabilities in (("split", paid),
                                ("retained", totals(independent, mask)),
                                ("opposite", pair(independent, mask, 1))):
        counts = rng.multinomial(motion.COPIES, probabilities)
        observed = counts/motion.COPIES
        if np.max(abs(probabilities-observed)) > recoil.ERR:
            raise ValueError("Check both same-side counts")
        if abs(observed[1]-forecast[name]) > forecast["width"]:
            raise ValueError("The single releases missed the two-charge result")
        trials[name] = counts
    separated = all(abs(forecast[name]-forecast["split"]) > 2*forecast["width"]
                    for name in ("retained", "opposite"))
    return dict(single=hits, forecast=forecast, trials=trials, separated=separated)


def rotation(ports, images, m, k, filled, added, rng):
    h = transport.hamiltonian(ports.operator(), (-m, m))
    axes, _, _, defect = turn.transfers(ports, h, rng)
    rotated, errors = [], []
    for index, axis in zip((2, 4), axes, strict=True):
        u = turn.act(images[index], axis)
        rotated.append(u)
        for step in (0, 2, 4):
            start = chart.GROUP[step] @ k
            end = chart.GROUP[index] @ start
            before = transport.hamiltonian(counter.coupled(ports, start), (-m, m))
            after = transport.hamiltonian(counter.coupled(ports, end), (-m, m))
            errors.append(np.max(abs(u @ before-after @ u)))
    x, y = rotated
    if max(errors) > 1e-12 or np.max(abs(x @ y+y @ x)) > 1e-12:
        raise ValueError("The reorientation lost the working charge")
    allowance = 8*len(ports.reports)*defect+1e-10
    columns = np.column_stack((filled, added))
    left = x @ (y @ columns)
    right = y @ (x @ columns)
    overlap = left.conj().T @ right
    # The last negative column belongs to the lowest pair. Count the
    # order port for its hole, the full reference and the moving addition.
    n = filled.shape[1]
    rates = np.array([(1-np.linalg.det(overlap[:j, :j]).real)/2 for j in (n-1, n, n+1)])
    sign = motion.draw(rng, rates)
    if allowance > 1e-7 or np.max(abs(sign/motion.COPIES-[1., 0., 1.])) > recoil.ERR:
        raise ValueError("Check the two orders on the occupied columns")
    return dict(max_error=max(errors), allowance=allowance, sign=sign)


def sectors(tree, gain, values):
    bills = np.array([spatial.bills(tree, gain, s) for s in values])
    np.testing.assert_allclose(bills[:, 0], bills[:, 1], atol=1e-12, rtol=0)
    return bills[:, 1]


def change(ports, q, m, tree, gain, energy, prepared):
    """Mean work of a sudden change followed by a unitary between occupied frames."""
    idle = ports.operator()
    u, s, vh = np.linalg.svd(idle.toarray())
    rest = sectors(tree, gain, s)
    overlap = np.sum(u.conj()*((q-idle) @ vh.conj().T), axis=0)
    switch = -np.sum((s/rest)*overlap.real)
    filled = np.sum(rest-energy)
    increment = energy[-1]-rest[-1]
    packet = energy @ abs(prepared)**2
    if switch+1e-9 < filled+increment or np.min(packet) < energy[-1]-1e-10:
        raise ValueError("Check the two ground energies and the switch")
    return dict(switch=switch, filled=filled, increment=increment,
                settle_blank=filled-switch, settle_added=filled+increment-switch,
                sources=packet, extra_above_two=packet.sum()-2*energy[-1])


def trial(ports, images, home):
    rng = np.random.default_rng([2026120202, home, 16])
    k = experiment.TEST["spatial"]
    q = counter.coupled(ports, k)
    u, s, vh = np.linalg.svd(q.toarray())
    links, gain = fork.capacity(ports.limit)
    tree = fork.Fork(links, None)
    energy = sectors(tree, gain, s)
    m = spatial.bills(tree, gain, 0.)[1]
    np.testing.assert_allclose(energy, np.hypot(m, s), rtol=0, atol=1e-12)
    # Project the Y-positive resting input onto the whole lowest pair.
    requested = counter.constant(ports) @ comparison.PROBES[0]
    v = u[:, -2:] @ (u[:, -2:].conj().T @ requested)
    v /= np.linalg.norm(v)
    mask = np.tile(ports.positions[:, 0] > 0, 4)
    launches = np.column_stack((mask*v, (~mask)*v))
    weight = np.linalg.norm(launches, axis=0)
    launches /= weight
    prepared = u.conj().T @ launches
    work = change(ports, q, m, tree, gain, energy, prepared)
    paid = visits.run(prepared, u, energy, comparison.STOPS, mask)
    # Independently evolve the two explicit positive columns in the physical rails.
    b = np.sqrt((1+m/energy)/2)
    a = s/(2*energy*b)
    dressed = np.vstack((vh.conj().T @ (a[:, None]*prepared), u @ (b[:, None]*prepared)))
    h = transport.hamiltonian(q, (-m, m))
    readings = {}
    for t in comparison.STOPS:
        single = u @ (np.exp(-1j*t*energy)[:, None]*prepared)
        top, bottom = np.vsplit(expm_multiply(-1j*t*h, dressed), 2)
        decoded = u @ (a[:, None]*(vh @ top)+b[:, None]*(u.conj().T @ bottom))
        np.testing.assert_allclose(decoded, single, atol=1e-11, rtol=0)
        readings[t] = compare(single, decoded, mask, rng, paid["observed"][t])
    occupied = np.vstack((vh.conj().T*b, -u*a))
    turns = rotation(ports, images, m, k, occupied, dressed @ weight, rng)
    return dict(weights=weight**2, work=work, rotation=turns, readings=readings, paid=paid)


def run():
    data = survey.recover()
    homes = {}
    for j, home in enumerate(data.homes):
        part, images, _ = chart.census(transport.build(data, optical=j == 0))
        homes[home] = trial(part, images, home)
    return dict(manifest=survey.screen_inputs.MANIFEST, extract=survey.screen_inputs.EXTRACT,
                contacts=survey.screen_patch.PIN, shots=motion.COPIES, homes=homes)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
