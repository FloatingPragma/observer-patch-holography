"""Two charged modes with equal one-time charge probabilities at every stop."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import collapse, extent

SOURCE = Path(collapse.__file__).with_suffix(".json")
STOPS = (0, 1, 2, 3, 4, 5, 6, 9, 12)


def modes(n, chart):
    s, at, order = extent.setup(n, chart)
    times = {int(order[j]): t for t, layer in enumerate(s.layers) for j in layer}
    left = [1 + 0j]
    for i in range(1, n - 1, 2):
        power = int(times[i - 1] < times[i]) - int(times[i + 1] < times[i])
        left.append(-left[-1] * (-1j) ** power)
    v = np.column_stack([left, -np.array(left)]).ravel()
    return s, at, order, np.ones(n) / np.sqrt(n), v[at] / np.sqrt(n)


def calibrate(odd, g):
    c = 1 - sum(odd)
    return float(c / np.hypot(np.cos(g), c * np.sin(g)))


def all_momenta(n, chart, base):
    # Supply stationary launches. Infer momentum only from terminal signs.
    s, _, order = extent.setup(n, chart)
    unitary = np.column_stack([s.evolve(3, x) for x in np.eye(n)])
    values, modes = np.linalg.eig(unitary * np.exp(3j * s.electric[0]))
    h = np.r_[0, extent.ruler(n, chart)[0]]
    g, _, _ = extent.calibration()
    records = []
    for j, angle in enumerate(base):
        x = modes[:, np.argmin(abs(values - np.exp(-1j * angle)))]
        odd = np.empty(n - 1)
        for t, layer in enumerate(s.layers):
            v = s.evolve(t, x)
            for k in layer:
                odd[order[k]] = np.linalg.norm(v - v[s.swaps[k]]) ** 2 / 4
        c = calibrate(odd, g)
        assert abs(1 - c - h[j]) < 1e-12
        records.append(dict(odd=odd.tolist(), cosine=c, neutral_h=float(h[j])))
    return records


def initial(n, chart):
    s, at, _, zero, mid = modes(n, chart)
    rows = []
    h, k, _ = extent.ruler(n, chart)
    for t in STOPS:

        def read(v):
            return abs(s.evolve(t, v)[np.argsort(at)]) ** 2

        profiles = np.array([read(v) for v in (zero, mid)])
        np.testing.assert_allclose(profiles, 1 / n, atol=1e-13, rtol=0)
        phases = [read((zero + z * mid) / np.sqrt(2))[0] for z in (1, -1, 1j, -1j)]
        if t % 3 == 0:
            signal = n / 2 * (phases[0] - phases[1] + 1j * (phases[3] - phases[2]))
            np.testing.assert_allclose(signal, (-1j) ** (t // 3), atol=1e-13)
        rows.append(
            dict(count=t, populations=profiles.tolist(), first=list(map(float, phases)))
        )
    return dict(
        mid_relative_phase=np.angle(mid[np.argsort(at)]).tolist(),
        neutral_h=float(h[n // 2 - 1]),
        neutral_k=float(k[n // 2 - 1]),
        rms_links=float(np.std(np.arange(n))),
        records=rows,
    )


def direct(u, chart):
    # Keep both initial profiles fixed when switching on the integer setting.
    s, _, order, zero, mid = modes(len(u) + 1, chart)
    r = extent.Sector(s.edges, dict(zip(s.owners, s.initial)), -2 + u[order])
    assert r.words == s.words
    return [
        [float(abs(r.evolve(3 * t, v)[0]) ** 2) for t in (1, 2, 3, 4)]
        for v in (zero, mid)
    ]


def control(n, chart):
    u = np.array([1, 1, -1, 0, -1])
    if n == 12:
        u = np.r_[u, 0, -u[::-1]]
    assert u @ u == 2 * n // 3
    return dict(
        setting=u.tolist(),
        plus=collapse.trial(chart, u),
        minus=collapse.trial(chart, -u),
    )


def read(mounted=False):
    raw = SOURCE.read_bytes()
    data = json.loads(raw)
    chart = extent.wiring(mounted)
    assert chart == data["chart"]
    guides = {}
    for n in (6, 12):
        readings = data["guides"][str(n)]
        blank = readings["zero"]
        base, _ = collapse.decode(blank["ports"], n)
        assert abs(base[n // 2] - np.pi / 2) < 1e-12
        changed = control(n, chart)
        results = {}
        for setting in ("broad", "fine", "control"):
            record = changed if setting == "control" else readings[setting]
            u = np.array(record["setting"])
            a, b = [
                collapse.decode(record[k]["ports"], n)[0] for k in ("plus", "minus")
            ]
            shift = base - (a + b) / 2
            if setting == "control":
                assert abs(shift[n // 2]) > 0.007
            else:
                assert abs(shift[n // 2]) < 1e-12
            results[setting] = dict(
                shifts=shift.tolist(),
                first_after_plus=direct(u, chart),
                electric=collapse.infer(u, a, b),
            )
        guides[str(n)] = dict(
            initial=initial(n, chart),
            signs=all_momenta(n, chart, base),
            comparisons=results,
            control=changed,
        )
    return dict(chart=chart, collapse_sha256=sha256(raw).hexdigest(), guides=guides)


if __name__ == "__main__":
    extent.cli(read, __file__)
