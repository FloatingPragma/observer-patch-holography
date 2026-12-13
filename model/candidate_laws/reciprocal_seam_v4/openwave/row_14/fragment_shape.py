"""Terminal charge profiles on the six columns of the signed ten."""

from itertools import combinations

import numpy as np

from ..row_13 import escape as e
from ...research.free_records.box import cli

STOPS = tuple(range(0, 65, 4))
UNIT = 10**10


def detectors(w, gap, floor):
    q = np.array(e.m.Q)[w]
    charged = q != 0
    ranks = q[charged].reshape(-1, 8)
    sites = np.arange(12)
    distance = abs(sites[:, None] - sites)
    upper = np.nonzero(w == 4)[1].reshape(-1, 2)
    rows = np.arange(len(w))
    last = w[rows, 11 - np.argmax((w != 0)[:, ::-1], axis=1)]
    both = gap & ((w[:, :5] == 1).sum(1) == 3) & ((w[:, :5] == 5).sum(1) == 1)
    neutral = ranks[:, :4].sum(1) == 0
    left = 1 - 2 * (ranks[:, 1:3] == -3).sum(1)
    right = 1 - 2 * (ranks[:, 5:7] == -3).sum(1)
    assert neutral[floor].all() and both[floor].all()
    assert (left[floor] == -1).all() and (right[floor] == -1).all()
    # Fractional charge enclosed at radius one or two in charged rank units.
    quartet = neutral * (left + right) / 12
    panel = dict(
        all=np.ones(len(q)),
        gap=gap,
        floor=floor,
        balanced=neutral,
        fragments=both,
        rank=quartet,
        gap_rank=quartet * gap,
        fragment_rank=both * quartet,
        off_floor=(both & ~floor) * quartet,
        terminal_upper=last == 4,
        terminal_lower=last == 5,
        terminal_colour=last == 1,
    )
    local = -q @ distance
    moment = (local * charged).sum(1)
    ninth = local[rows[:, None], upper]
    panel.update(
        moment=moment / 24,
        gap_moment=moment * gap / 24,
        nine_low=(moment + ninth.min(axis=1)) / 27,
        nine_high=(moment + ninth.max(axis=1)) / 27,
        neutral_nine=(moment + ninth[:, 0]) * (last == 4) / 27,
        upper_mean=moment * (last == 4) / 24,
        colour_mean=moment * (last == 1) / 24,
        lower_mean=moment * (last == 5) / 24,
    )
    for k in range(1, 11):
        near = q @ (distance <= k)
        total = (near * charged).sum(axis=1)
        ninth = near[rows[:, None], upper]
        panel[f"C{k}"] = total / 24
        panel[f"gap_C{k}"] = total * gap / 24
        panel[f"low_C{k}"] = (total + ninth.min(axis=1)) / 27
        panel[f"high_C{k}"] = (total + ninth.max(axis=1)) / 27
        panel[f"fair_C{k}"] = (total + ninth.mean(axis=1)) / 27
        panel[f"neutral_C{k}"] = (total + ninth[:, 0]) * (last == 4) / 27
    return panel


def stream(mounted=False, stops=STOPS):
    chart = e.m.route(12, mounted)
    layers = chart["layers"]
    data, spaces, ids = e.m.sector(12)
    v, price, gap, floor = e.setup(data, spaces, ids)
    panel = detectors(data[0], gap, floor)
    read = np.column_stack(list(panel.values())).T
    transforms = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in e.m.colour()]
    gates = [e.m.gate(k, data, transforms) for k in range(11)]
    phase = np.exp(-1j * price / 108)[:, None, None]
    for t in range(max(stops) + 1):
        if t in stops:
            effects = (
                read @ (v.conj().transpose(0, 2, 1) @ v).reshape(-1, 36)
            ).reshape(-1, 6, 6)
            np.testing.assert_allclose(effects[0], np.eye(6), atol=1e-12, rtol=0)
            yield t, dict(zip(panel, effects, strict=True))
        if t < max(stops):
            v *= phase
            for k in layers[t % 4]:
                gates[k](v)


def measure(a):
    probes = list(a.diagonal().real)
    for i, j in combinations(range(6), 2):
        mean = (probes[i] + probes[j]) / 2
        probes += [mean + a[i, j].real, mean - a[i, j].imag]
    return np.rint(UNIT * np.array(probes)).astype(int).tolist()


def recover(bank):
    a = np.diag(bank[:6]).astype(complex)
    for k, (i, j) in enumerate(combinations(range(6), 2)):
        mean = (bank[i] + bank[j]) / 2
        a[i, j] = bank[6 + 2 * k] - mean + 1j * (mean - bank[7 + 2 * k])
        a[j, i] = a[i, j].conjugate()
    return a / UNIT


def read(mounted=False):
    chart, _ = e.m.source(mounted)
    series = {}
    for t, p in stream(mounted):
        limits = {}
        banks = {}
        for key, a in p.items():
            x = np.linalg.eigvalsh(a)
            limits[key] = [float(x[0]), float(x[-1])]
            if t in (52, 64) or (t == 20 and "C" not in key):
                banks[key] = measure(a)
                np.testing.assert_allclose(
                    recover(banks[key]), a, rtol=0, atol=2 / UNIT
                )
        series[str(t)] = dict(limits=limits, banks=banks)
    return dict(
        manifest=chart["manifest_sha256"],
        **e.m.route(12, mounted),
        unit=UNIT,
        series=series,
    )


if __name__ == "__main__":
    cli(read, __file__)
