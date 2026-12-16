"""Predict the full survey tag contrast before opening the charge comparison."""

import json

import numpy as np
from scipy.sparse import bmat, coo_matrix, eye

from .... import survey
from ... import motion, transport
from .. import wall
from . import meter, routing


def characters(bank):
    """Frame characters. Rows are signs, columns are subsets of the three axes."""
    if len(bank.frames) != 8:
        raise ValueError("This reduction requires all eight frames")
    bits = (1-bank.frames)//2
    table = 1-2*((bits @ bits.T) % 2)
    return table, bits


def reduced(bank):
    """Transport in the character basis times an ordered product of Pauli matrices."""
    table, bits = characters(bank)
    ports = bank.ports
    n = len(ports.reports)
    dest = ports.targets[:n]
    change, report = np.divmod(dest, n)
    # The target uses a product of the start signs with the change measured
    # on the first frame. Verify this equality before removing the label.
    for source, frame in enumerate(bank.frames):
        perm = routing.direction_map(ports, frame)
        target = ports.targets[n*source:n*(source+1), perm]
        np.testing.assert_array_equal(target, (change ^ source)*n+report)
    shifts = [[None]*8 for _ in range(8)]
    i = np.repeat(np.arange(n), len(ports.weights))
    j = report.ravel()
    for b in range(8):
        scales = table[change, b]*ports.weights/2

        def block(data):
            return coo_matrix((data.ravel(), (i, j)), shape=(n, n)).tocsr()

        shifts[b][b] = (ports.limit/2)*eye(n, format="csr")-block(scales)
        for k in range(3):
            sign = (-1)**int(bits[b, :k].sum())
            shifts[b ^ (4 >> k)][b] = block(-sign*scales*ports.directions[:, k])
    result = bmat(shifts, format="csr")
    result.eliminate_zeros()
    return result


def launch(ports):
    pos = ports.positions
    envelope = np.exp(-wall.PITCH*(pos[:, 2]-pos[:, 2].min())+1j*wall.PITCH*pos[:, 0])
    return envelope/np.linalg.norm(envelope)


def neutral(bank):
    v = launch(bank.ports)
    q = reduced(bank)
    x = np.zeros((bank.size, 1), complex)
    x[:len(v), 0] = v
    return meter.moments(q, x, bank.ports.limit)


def predict(mus, limit, fit):
    """No fork price enters. Only the neutral moments and moving rail intervals."""
    low, high = fit["bias"]
    if low < .025 or high > .03:
        raise ValueError("Outside the checked interpolation domain")
    m = (low+high)/2
    activation = np.mean(fit["add"])
    dm = (high-low)/2
    dp = np.ptp(fit["add"])/2
    s = meter.nodes(limit)
    e = np.hypot(s, m)
    t = wall.continuum.STOP
    z = (.5+.5*m/e)*np.exp(-1j*t*(activation+e-m))
    result = (z @ meter.weights(mus))[0]
    width = t*(dp+dm)+dm/(2*low)+2*(motion.pad()+meter.ROUND)
    return dict(quadratures=np.array([result.real, result.imag]), width=width,
                contrast=0., difference_width=4*motion.pad()+2*meter.ROUND)


def prepare():
    data = survey.recover()
    homes = {}
    inventories = {}
    for i, home in enumerate(data.homes):
        parent = transport.build(data, i == 0)
        small, images = routing.centred(parent)
        for num in (2, 4, 8):
            part = routing.build(small, num)
            large = routing.build(parent, num)
            turns = routing.turns(part, images)
            inventories[home, num] = dict(large=large.census(), small=part.census(), turns=turns)
            if inventories[home, num]["large"]["components"] != 1:
                raise ValueError("Another rest line survived")
        if not all(turns) or inventories[home, 8]["small"]["components"] != 1:
            raise ValueError("Missing selected turn or extra constant charge")
        homes[home] = (part, large)
    first, second = homes.values()
    for a, b in zip(first, second, strict=True):
        for name in ("positions", "targets", "directions", "reports", "weights"):
            np.testing.assert_array_equal(getattr(a.ports, name), getattr(b.ports, name))
    receipt = {home: {n: inventories[home, n] for n in (2, 4, 8)} for home in homes}
    return data, first[0], second[1], receipt


def run():
    data, part, large, receipt = prepare()
    readings = meter.scan(part, data.homes)
    mus = neutral(large)
    for home in data.homes:
        fit = readings[home]["balanced"]["result"]
        readings[home]["forecast"] = predict(mus, large.ports.limit, fit)
    return dict(manifest=survey.screen_inputs.MANIFEST, extract=survey.screen_inputs.EXTRACT,
                contacts=survey.screen_patch.PIN, sets=receipt, trials=meter.TRIALS,
                settings=wall.PITCH, counts=wall.continuum.STOP, homes=readings)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
