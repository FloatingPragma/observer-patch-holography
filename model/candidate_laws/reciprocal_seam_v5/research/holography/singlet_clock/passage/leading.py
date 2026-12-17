"""One terminal charge question, at the earliest possible count from release."""

from itertools import pairwise

import numpy as np

from .. import after, charge as c, meter, replay
from . import route, sampling, transfer, wave

N = 2**29
DATES = (*range(7), 29, 101, 1000003)
SIGNS = (5, 1)
SEED = 783131
UNIT = 10**9


def geometry():
    rows = route.field_extra.registration()
    data = route.lens.ldc(rows)
    names = [x+route.lens.BASE for x in route.PATH[8:]]
    chart = {r[0]: r[-1] for r in data["rows"]}
    lifted = np.array([chart[k] for k in names])
    views = [lifted[:, cols] for cols in ([0, 1, 2, 3], [0, 1, 4, 3])]
    views.extend(np.array([v[k] for k in names]) for v in data["views"])
    return [int(np.linalg.matrix_rank(np.diff(v, axis=0))) for v in views]


def cone():
    """Only seat 8 of the sender can influence any first question on the right."""
    plan = wave.schedule()
    times = plan.crossings[8]
    for j, stop in enumerate(times):
        reached = {9+j}
        for step in range(stop, 0, -1):
            for k in plan.groups[(step-1) % 4]:
                if k in reached or k+1 in reached:
                    reached.update((k, k+1))
        assert reached.intersection(range(9)) == {8}
    return times


def sector(offset, label):
    """Independent OPH restriction to ten sites. The initial cuts all have the total field."""
    g, _ = route.enrolled(route.field_extra.registration())
    edges = sorted(pairwise(route.PATH[8:]), key=lambda edge: g.edges[edge]["rank"])
    names = dict.fromkeys(route.PATH[8:], 4)
    names[route.PATH[8]] = label
    out = c.release.Sector(edges, names, [offset-3]*9)
    active = tuple(tuple(sorted(route.PATH.index(edges[j][0]) for j in lay))
                   for lay in out.layers)
    assert active == tuple(tuple(k for k in g if k >= 8) for g in wave.schedule().groups)
    return out


def collider(offset, label, cut=None):
    """Follow all ten positions including returns. Omitted crossings still pay a price."""
    turns = transfer.table()
    charge = replay.stored()["charges"][label]
    positions = np.arange(10)
    edges = np.arange(9)
    f = offset-3-charge*(positions[:, None] > edges)
    v = np.eye(10, dtype=complex)[0]
    history = [abs(v)**2]
    plan = wave.schedule()
    for step in range(1, 17):
        for i in edges:
            if i+8 not in plan.groups[(step-1) % 4] or cut == (step, i):
                v *= turns[9+f[:, i], 4, 4, 0]
                continue
            a = np.where(positions == i, label, 4)
            b = np.where(positions == i+1, label, 4)
            stay, move = turns[9+f[:, i], a, b].T
            swapped = positions.copy()
            swapped[i:i+2] = [i+1, i]
            v = stay*v+(move*v)[swapped]
        history.append(abs(v)**2)
    result = np.array(history)
    np.testing.assert_allclose(result.sum(axis=1), 1, atol=2e-12, rtol=0)
    return result


def efficiency(offset):
    q = np.array([-3, 1])
    d = ((offset-3)**2-(offset-3-q)**2)/216
    w = np.hypot(c.release.RATE, d)
    return (c.release.RATE*np.sin(w)/w)**2


def draw(rng, probability, grid):
    """Negative, positive and neutral. Keep every accepted preparation in the denominator."""
    p = grid.rates(probability, UNIT)
    return rng.multinomial(N, np.column_stack((p, 1-p.sum(axis=1)))).tolist()


def rates(lower, eta):
    return np.column_stack((lower, 1-lower))*eta


def samples(offset, rng, grid):
    # Sharp launch with the last site lower (0, 1, 8) or upper (0, 1, 2).
    # All other charged seats still contribute to the fixed exterior.
    cal = np.array([collider(offset, label)[cone(), np.arange(1, 10)] for label in SIGNS]).T
    x, kept, gate = meter.prepare(offset, groups=route.GROUPS)
    x /= np.sqrt(kept[-1])
    detector = np.repeat(c.LOWER[:, 8], 5)

    def signal(delays):
        phase = np.exp(1j*np.outer(delays, np.angle(gate.phases)))
        start = gate.axes.conj().T @ x
        z = (phase[:, :, None]*start).transpose(1, 0, 2).reshape(c.DIM, -1)
        return (abs(gate.axes @ z)[detector]**2).sum(axis=0).reshape(-1, 2)

    series = signal(np.concatenate([t+np.arange(after.LENGTH) for t in after.STOPS]))
    announced = signal(DATES)
    out = []
    for j in range(2):
        lower = announced[:, j]
        departure = rng.binomial(N, grid.rates(lower, UNIT))
        stations = [draw(rng, rates(lower, eta), grid) for eta in cal]
        end = draw(rng, rates(series[:, j], cal[-1]), grid)
        attempts = 10*len(DATES)+len(series)
        raw = attempts*N+rng.negative_binomial(attempts*N, round(float(kept[-1, j]), 11))
        out.append(dict(layout=list(meter.LAYOUTS[offset][j]), attempts=int(raw),
                        departure=departure.tolist(), stations=stations, end=end))
    return dict(calibration=rng.binomial(N, grid.rates(cal, UNIT)).tolist(), cases=out)


def report(grid):
    rng = np.random.default_rng(SEED)
    return dict(version=replay.VERSION, manifest=route.lens.stream.PIN, base=route.lens.BASE,
                path=list(route.PATH), counts=cone().tolist(), n=N, delays=list(DATES),
                runs=[samples(o, rng, grid) for o in (0, 1)])


if __name__ == "__main__":
    sampling.reproduce("leading", report, write=True)
