"""Fresh releases at the two registered stations, with grouped counts for every test."""

import numpy as np

from .. import after, charge as c, meter, replay
from . import route, sampling, transfer

N = 2**20
DATES = 7
DELAYS = (29, 101, 1000003)
EARLY = tuple(range(12))
SEED = 908671
PANEL = np.repeat(c.LOWER, 5, axis=0).astype(float)


def panels(offset):
    watch = meter.RECEIVERS[offset]
    return watch, tuple(i for i in range(9) if i not in watch)


def series(offset, columns, advance):
    """Terminal rates on independent copies. Columns are indexed by delay and preparation."""
    watch, other = panels(offset)

    def rates(seats, times):
        return np.stack([(abs(advance(columns, t))**2).T @ PANEL[:, seats]
                         for t in times], axis=1)
    return rates(watch, EARLY), rates(other, DELAYS)


def copied(offset, columns):
    """Read which of 84 layouts passed, then sum terminal probabilities over the record."""
    u = meter.collider(offset, route.GROUPS)
    v = np.eye(c.DIM, dtype=complex)
    x = columns.reshape(84, 5, -1)
    out = []
    for _ in EARLY:
        # Keep phases between colours at each layout. No cross-layout terms survive.
        parts = np.einsum("iaj,ajk->iak", v.reshape(c.DIM, 84, 5), x)
        out.append((abs(parts)**2).sum(axis=1).T @ PANEL[:, panels(offset)[0]])
        v = u @ v
    return np.stack(out, axis=1)


def release(offset):
    x, kept, gate = meter.prepare(offset, groups=route.GROUPS)
    x /= np.sqrt(kept[-1])
    before = np.column_stack([gate.advance(x, n) for n in range(DATES)])
    path, stopped = transfer.replay_path(offset)
    weights = (abs(before)**2).reshape(84, 5, -1).sum(axis=1)
    rejects = stopped @ weights
    after_move = before*np.repeat(path[-1], 5)[:, None]
    success = (abs(after_move)**2).sum(axis=0)
    np.testing.assert_allclose(success+rejects.sum(axis=0), 1, atol=2e-9, rtol=0)
    return before, after_move/np.sqrt(success), gate, kept, success, rejects


def generate(offset, rng, grid):
    def issue(v, n, p):
        return after.issue(rng, grid.rates(v, after.UNIT), n, p)

    before, landed, gate, kept, success, rejects = release(offset)
    chart = series(offset, before, gate.advance)
    trial = series(offset, landed, gate.advance)
    control = copied(offset, landed)
    curves = after.curves(offset, landed[:, :2], gate)
    out = []
    for j in range(2):
        dates = rng.permutation(DATES)
        announced = []
        challenge = []
        for n in range(DATES):
            i = 2*n+j
            a, b = [issue(v[i], N, kept[-1, j]) for v in chart]
            announced.append(dict(early=a, later=b))
            k = 2*dates[n]+j
            p = success[k]*kept[-1, j]
            e, f, g = [issue(v[k], N, p) for v in (*trial, control)]
            challenge.append(dict(early=e, later=f, marked=g))
        signal = issue(curves[j], after.CURVE_N, success[j]*kept[-1, j])
        out.append(dict(layout=list(meter.LAYOUTS[offset][j]), announced=announced,
                        challenge=challenge, signal=signal, answers=dates.tolist(),
                        prepare=np.rint(kept[:, j]*1e11).astype(int).tolist(),
                        arrival=np.rint(success[j::2]*1e10).astype(int).tolist(),
                        stops=np.rint(rejects[:, j::2].T*1e10).astype(int).tolist()))
    return out


def report(grid):
    rng = np.random.default_rng(SEED)
    return dict(guide=route.report(), collider=replay.VERSION, wait=transfer.WAIT,
                n=N, curve_n=after.CURVE_N, runs=[generate(o, rng, grid) for o in (0, 1)])


if __name__ == "__main__":
    sampling.reproduce("replies", report, write=True)
