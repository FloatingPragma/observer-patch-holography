"""All 113400 colour-resolved orders on the last ten seats of the verified path."""

import json
import numpy as np
from scipy.linalg import expm
from ...dynamics import RATE, _layers, Sector
from ..free_records.box import cli
from ..tie_code.path import path
from ..tie_code.study import Q, signed, source, camera


def paths(mounted=False):
    seats, leg = path(mounted)
    positions = seats[-9:] + [leg]
    data = json.loads(
        (camera.HERE.parents[1] / "row_04" / "phase-aperture.json").read_bytes()
    )
    levels = {(u, v): p for u, v, p, *rest in data["gateways"] if p}
    edges = list(zip(positions, positions[1:]))
    priorities = [levels[tuple(sorted(e))] for e in edges]
    order = sorted(range(9), key=priorities.__getitem__)
    schedule = [
        [order[k] for k in layer] for layer in _layers([edges[k] for k in order])
    ]
    return positions, priorities, schedule


def words(w=(), counts=(2, 2, 2, 2, 2)):
    if len(w) == 10:
        yield w
    for i, n in enumerate(counts):
        if n:
            yield from words(w + (i + 1,), counts[:i] + (n - 1,) + counts[i + 1 :])


def setup():
    states = np.array(list(words()), dtype=np.int16)
    assert states.shape == (113400, 10)
    stride = 6 ** np.arange(9, -1, -1)
    codes = states @ stride
    assert np.all(np.diff(codes) > 0)
    cuts = np.cumsum(np.asarray(Q)[states], axis=1)
    assert np.all(cuts[:, -1] == 0)
    target = np.zeros((2, 3, len(states)))
    weights = np.zeros((len(states), 2))
    for p in (0, 1):
        for w, a in signed(p).items():
            k = np.searchsorted(codes, np.dot(w + (4 + p,), stride))
            assert tuple(states[k]) == w + (4 + p,)
            target[p, w.index(4 + p) // 3, k] = np.sign(a)
            weights[k, p] = a
    t = target.reshape(6, -1)
    t /= np.linalg.norm(t, axis=1)[:, None]
    np.testing.assert_allclose(t @ t.T, np.eye(6), rtol=0, atol=1e-13)
    return states, stride, codes, cuts, t, weights / np.sqrt(7776)


def block(k, g, states, stride, codes, cuts):
    new = codes + (states[:, k + 1] - states[:, k]) * (stride[k] - stride[k + 1])
    swap = np.searchsorted(codes, new)
    np.testing.assert_array_equal(codes[swap], new)
    f = cuts[:, k] ** 2
    stay = np.empty(len(swap), complex)
    move = np.empty_like(stay)
    delta = f[swap] - f
    for x in np.unique(delta):
        u = expm(-1j * (np.diag([0, x / 108]) + g * np.array([[1, -1], [-1, 1]])))
        stay[delta == x], move[delta == x] = u[:, 0]
    return stay[:, None], move[:, None], swap


def predict(positions, sign):
    """Four isolated terminal settings predict the complete count-two zero fraction."""
    records = []
    prob = 0.0
    for f, weak, weight in ((1, 4, 5), (4, 5, 1)):
        x, y, z = positions[5:8]
        a = Sector(((y, z),), {y: weak, z: 1}, (1,))
        b = Sector(((x, y),), {x: 1, y: weak}, (f,))
        assert a.fluxes == ((1,), (f + 1,)) and b.fluxes == ((f,), (0,))

        def once(s):
            if sign == 1:
                return s.evolve(1)
            h = 2 * np.diag(s.electric) - s.hamiltonian
            return expm(-1j * h)[:, 0]

        u, v = once(a), once(b)
        odd = float(abs(u[0] - u[1]) ** 2 / 2)
        moves = float(abs(v[1]) ** 2)
        prob += weight / 6 * (4 / 9) * odd * moves
        records.append(
            dict(
                f=f, weak=weak, weight_sixths=weight, odd_at_7=odd, transfer_at_6=moves
            )
        )
    return dict(contacts=records, zero_at_6=prob)


def read(mounted=False):
    positions, priorities, schedule = paths(mounted)
    chart, _ = source(mounted)
    states, stride, codes, cuts, t, launch = setup()
    phase = np.exp(-1j * (cuts**2).sum(axis=1) / 108)[:, None]
    rows = {}
    for sign in (1, -1):
        operations = [
            block(k, sign * RATE, states, stride, codes, cuts) for k in range(9)
        ]
        for omit in (False, True) if sign == 1 else (False,):
            v = launch.astype(complex)
            records = []
            for n in range(2 * len(schedule) + 1):
                mag = abs(v) ** 2
                np.testing.assert_allclose(mag.sum(axis=0), 1, atol=2e-11, rtol=0)
                zero = [mag[cuts[:, k] == 0].sum(axis=0).tolist() for k in (2, 5, 8)]
                odd = (abs(t @ v) ** 2).reshape(2, 3, 2).sum(axis=1)
                records.append(dict(count=n, zero=zero, signs=odd.tolist()))
                z = v * phase
                for k in schedule[n % len(schedule)]:
                    if omit and k == 5:
                        continue
                    a, b, swap = operations[k]
                    # Electric phase was applied on every input before any exchange.
                    z = a * z + (b * z)[swap]
                v = z
            rows["held" if omit else "registered" if sign > 0 else "reversed"] = records
    local = {k: predict(positions, g) for k, g in (("registered", 1), ("reversed", -1))}
    for k, p in local.items():
        assert abs(p["zero_at_6"] - rows[k][2]["zero"][1][1]) < 1e-12
    return dict(
        isolated_predictions=local,
        manifest_sha256=chart["manifest_sha256"],
        positions=positions,
        priority=priorities,
        cuts_by_layer=[[k + 1 for k in m] for m in schedule],
        records=rows,
    )


if __name__ == "__main__":
    cli(read, __file__)
