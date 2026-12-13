"""Can identical sharp stocks, local prices, lowest line and port rate fix the response?"""

from itertools import combinations, permutations
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm, schur

from . import mutual as m

d = m.d
CLASSES = (0, 2, 6)
COLOURS = sorted(set(permutations((1, 1, 2, 2))))
MIX = (1 / 10, 1 / 3, 9 / 10)


def guide(chart, field):
    order = np.argsort(chart["priorities"])
    labels = dict(zip(d.SITES, (5, 1, 1, 2, 2, 5), strict=True))
    s = d.m.Sector([d.BONDS[i] for i in order], labels, field[order])
    words = np.array(s.words)[:, [s.owners.index(i) for i in d.SITES]]
    ix = np.empty((15, 6), int)
    for j, w in enumerate(words):
        a = d.PAIRS.index(tuple(np.flatnonzero(w == 5)))
        b = COLOURS.index(tuple(w[w != 5]))
        ix[a, b] = j
    assert np.array_equal(np.sort(ix.ravel()), np.arange(90))
    return s, ix, np.array(s.fluxes)[:, np.argsort(order)] - field


def order_sectors():
    eye = np.eye(6)
    swaps = []
    for i, j in combinations(range(4), 2):
        order = np.arange(4)
        order[[i, j]] = order[[j, i]]
        swaps.append(eye[[COLOURS.index(tuple(np.array(w)[order])) for w in COLOURS]])
    values, v = np.linalg.eigh(sum(swaps))
    for c, n in zip(CLASSES, (2, 3, 1), strict=True):
        z = v[:, abs(values - c) < 1e-10]
        assert z.shape == (6, n)
        assert np.max(abs((z @ z.T).diagonal() / n - 1 / 6)) < 1e-13
        # Odd exchange of just ranks 1 and 2 on copies with lowers at the ends.
        odd = float(np.linalg.norm((eye - swaps[0]) @ z) ** 2 / (4 * n))
        assert abs(odd - (1 - c / 6) / 2) < 1e-13
        yield c, odd, z


def sweep(law):
    u = np.eye(len(law.words))
    for layer in law.layers:
        u = expm(-1j * law._generator(layer)) @ u
    return u


def calibrated(cal):
    """Independent rank and colour model from the sharp contact, no field pulse."""
    words = []
    for left, right in d.PAIRS:
        for colours in COLOURS:
            names = iter(colours)
            words.append(
                tuple(5 if j in (left, right) else next(names) for j in range(6))
            )
    eye = np.eye(len(words))
    price = np.repeat(
        [16 * cal["chi"] * (5 + left - right) for left, right in d.PAIRS], 6
    )
    u = eye
    for layer in ((2,), (1, 3), (0, 4)):
        h = np.diag(price)
        for j in layer:
            swap = [words.index(w[:j] + (w[j + 1], w[j]) + w[j + 2 :]) for w in words]
            h += cal["g"] * (eye - eye[swap])
        u = expm(-1j * h) @ u
    return u


def spectrum(u, sensors, filters):
    t, v = schur(u, output="complex")
    theta = -np.angle(t.diagonal()) % (2 * np.pi)
    order = theta.argsort()
    theta, v = theta[order], v[:, order]
    a, b = [v.conj().T @ h @ v for h in sensors]
    x = 1 + np.sin(theta)
    x /= x.sum()
    i, j = np.triu_indices(len(x), 1)
    gap = theta[j] - theta[i]
    product = (a[i, j] * b[j, i]).real
    weight = (x[i] - x[j]) * product
    k = np.argmin(abs(np.angle(np.exp(1j * gap))))
    assert abs(weight[k]) > 2e-5
    # The lowest line is visible to each sensor, independently of the pulse series.
    left, right = i[k], j[k]
    y = (v[:, left, None] + v[:, right, None] * np.array([1, -1, 1j, -1j])) / np.sqrt(2)

    def read(z):
        p, q, r, s = (z.conj() * (sensors[0] @ z)).sum(0).real
        return ((p - q) + 1j * (s - r)) / 2

    angle = float(-np.angle(read(u @ y) / read(y)))
    assert abs(angle - gap[k]) < 1e-12 and abs(read(y)) > 0.05
    # Compare the ideal reciprocal response to the exact original finite stop weights.
    predicted = []
    finite = []
    for period, f in zip(m.PERIODS, filters, strict=True):
        predicted.append(
            float(-weight @ (np.sin(gap) / (np.cos(2 * np.pi / period) - np.cos(gap))))
        )
        z = np.exp(1j * gap)
        poly = np.zeros_like(z)
        for w in f[::-1]:
            poly = (poly + w) * z
        finite.append(float(-2 * weight @ poly.imag))
    return dict(
        pair=[int(left), int(right)],
        first_line=angle,
        weight=float(weight[k]),
        response=predicted,
        finite=finite,
    )


def delayed(u, sensors, rho, pulses, filters):
    # Propagate the two terminal electric questions backward, no spectral prediction.
    pull = np.array(sensors[::-1])
    totals = np.zeros((2, *pull.shape), complex)
    for n in range(max(map(len, filters))):
        pull = u.conj().T @ pull @ u
        for i, f in enumerate(filters):
            if n < len(f):
                totals[i] += f[n] * pull
    y = pulses @ rho @ pulses.conj().swapaxes(-1, -2)
    return np.einsum("psij,saji->sap", totals, y).real


def source(chart):
    law, ix, fields = guide(chart, np.zeros(5, int))
    _, target = d.sector(chart, np.zeros(5, int))
    unique, count = np.unique(fields, axis=0, return_counts=True)
    assert np.all(count == 6) and np.array_equal(unique, np.unique(target, axis=0))
    u = sweep(law)
    first = expm(-1j * law._generator(law.layers[0]))
    sensors = [np.diag(fields @ h / 4) for h in m.AXES]
    pulses = []
    for h in m.AXES:
        turns = []
        for j in np.r_[-m.s.PULSES, m.s.PULSES]:
            biased, indices, unchanged = guide(chart, h * j)
            assert np.array_equal(indices, ix) and np.array_equal(fields, unchanged)
            hold = d.m.exterior_square(chart, chart["paths"], h * j)
            gate = expm(-1j * biased._generator(biased.layers[0])) * np.exp(
                -1j * hold / 108
            )
            # Entry representation of the impulse. The free first count cancels
            # this inverse in U @ (first† @ gate). No inverse visit is applied.
            turns.append(first.conj().T @ gate)
        pulses.append(turns)
    return ix, u, first, sensors, np.array(pulses)


def calibrate(chart, filters, cal):
    ix, u, first, sensors, pulses = source(chart)
    independent = calibrated(cal)
    np.testing.assert_allclose(
        independent, u[np.ix_(ix.ravel(), ix.ravel())], atol=1e-13, rtol=0
    )
    items = []
    data = []
    for c, odd, z in order_sectors():
        basis = np.kron(np.eye(15), z)
        x = basis[np.argsort(ix.ravel())]
        short = x.T @ u @ x
        assert np.max(abs(u @ x - x @ short)) < 1e-12
        j = d.PAIRS.index((2, 5)) * z.shape[1]
        a = first @ x[:, j : j + z.shape[1]]
        stay, step = [a[ix[d.PAIRS.index((pos, 5))]] for pos in (2, 3)]
        for key, amp in [("transfer", step), ("odd", (stay - step) / np.sqrt(2))]:
            assert (
                np.max(abs(amp.conj().T @ amp - cal[key] * np.eye(z.shape[1]))) < 1e-12
            )
        questions = [x.T @ q @ x for q in sensors]
        kicks = x.T @ pulses @ x
        assert np.max(abs(pulses @ x - x @ kicks)) < 1e-12
        port = (np.eye(len(short)) + 1j * short) / 2
        rho = port @ port.conj().T / len(short)
        rate = float(rho.trace().real)
        item = spectrum(basis.T @ independent @ basis, questions, filters)
        items.append(dict(class_sum=c, odd=odd, rate=rate, **item))
        data.append(delayed(short, questions, rho / rate, kicks, filters))
    return items, np.array(data)


def read(mounted=False):
    raw = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
    chart = d.wiring(mounted)
    assert raw["chart"] == chart
    cal = d.calibrate(chart)
    filters = [m.filter_weights(n, raw["calibration"]["lines"]) for n in m.PERIODS]
    sectors, sums = calibrate(chart, filters, cal)
    rates, odd = np.array([[x["rate"], x["odd"]] for x in sectors]).T
    a = (rates[0] - rates[1]) / (rates[2] - rates[1])
    inverse = np.linalg.inv(np.array([np.ones(3), rates, odd]))
    trials = []
    for t in MIX:
        prior = np.array([1 - t, t * (1 - a), t * a])
        rate = float(prior @ rates)
        sign = float(prior @ odd)
        data = inverse @ [1, rate, sign]
        assert rate > 0.4 and min(data) > 0 and max(abs(data - prior)) < 1e-13
        posterior = data * rates / rate
        forecast = {
            k: (posterior @ np.array([x[k] for x in sectors])).tolist()
            for k in ("response", "finite")
        }
        # Independently mix the raw delayed sums by actual accepted mass.
        means = np.round(np.einsum("i,isap->sap", prior * rates / rate, sums), 6)
        result = m.s.weights(8 * cal["chi"]) @ ((means[:, 4:] - means[:, :4]) / 2).mean(
            0
        )
        assert max(abs(result - forecast["finite"])) < 4e-6
        trials.append(
            dict(
                mix=t,
                rate=rate,
                odd=sign,
                sums=means.tolist(),
                observed=result.tolist(),
                **forecast,
            )
        )
    return dict(
        manifest=chart["manifest_sha256"],
        holders=chart["holders"],
        contact=cal,
        periods=list(m.PERIODS),
        sectors=sectors,
        trials=trials,
    )


if __name__ == "__main__":
    d.m.cli(read, __file__)
