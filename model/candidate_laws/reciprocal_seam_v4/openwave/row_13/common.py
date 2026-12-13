"""A common recovery over several ages of the signed ten."""

import json
from hashlib import sha256
from pathlib import Path

import numpy as np

from . import intact as i
from . import escape as e

STOPS = tuple(range(48, 80, 4))
EXTRA = (44, 80)
SCALE = 10**12


def launch(chart):
    data, spaces, ids = e.m.sector(12)
    w, _, _, cuts = data
    start, cost, _, _ = e.setup(data, spaces, ids)
    swaps, d = e.projection()
    turns = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in swaps]
    gates = [e.m.gate(k, data, turns) for k in range(11)]
    phase = np.exp(-1j * cost / 108)[:, None, None]
    vacancy = np.nonzero(w == 0)[1].reshape(-1, 2)
    a, b = vacancy.T
    split = (b == a + 1) & (a >= 4) & (a <= 6) & (cuts[np.arange(len(a)), a] == 0)
    sites = np.nonzero(w == 1)[1].reshape(-1, 6)
    close = (sites[:, 5] - sites[:, 0] <= 8) & (sites[:, 3] - sites[:, 2] == 1)
    v = np.concatenate([start] * 3, axis=2)
    results = {}
    for t in range(1, 81):
        v *= phase
        for k in chart["layers"][(t - 1) % 4]:
            gates[k](v)
        v[split, :, 6:12] = 0
        if t == 20:
            v[split, :, 12:] *= -1
        if t in STOPS + EXTRA:
            raw = v[close]
            octet = raw - d[None, :, None] * (d @ raw)[:, None, :]
            results[t] = np.split(octet.reshape(-1, 18), 3, axis=1)
    return results


def arrays(r):
    f, g, k = map(np.column_stack, zip(*(r[t] for t in STOPS), strict=True))
    x = np.column_stack([f, f - g])
    return x, k


def cross(x, y):
    return x.conj().T @ y


def quantized(y):
    return dict(
        real=np.rint(y.real * SCALE).astype(int).tolist(),
        imag=np.rint(y.imag * SCALE).astype(int).tolist(),
    )


def bounds(a):
    s = np.linalg.svd(a, compute_uv=False)
    return [float(s[-1] ** 2), float(s[0] ** 2)]


def decode(gram, witness):
    # Recover the launch and the age without consulting either label externally.
    a = e.decode(gram) / SCALE
    g = np.linalg.inv(a)[:48]
    v = np.tile(np.eye(6), (1, 8))

    def limit(y):
        return float(1 / np.linalg.eigvalsh(y @ g[:, :48] @ y.conj().T)[-1])

    def variation(p, y):
        z = np.column_stack([y, np.zeros_like(y)])
        return float(np.linalg.eigvalsh(a - p * z.T @ z)[0])

    register = np.eye(48)
    q = np.sqrt(0.085) * g
    tests = []
    for n in STOPS:
        m = q @ (e.decode(witness[str(n)]) / SCALE)
        j = STOPS.index(n)
        wrong = m.copy()
        wrong[6 * j : 6 * j + 6] = 0
        tests.append(dict(count=n, wrong_age=bounds(wrong), total=bounds(m)))
    outside = []
    for n in EXTRA:
        f, h = np.split(q @ (e.decode(witness[str(n)]) / SCALE), 2, axis=1)
        outside.append(
            dict(count=n, free=bounds(f), monitored=bounds(h), difference=bounds(f - h))
        )
    return dict(
        min_gram=float(np.linalg.eigvalsh(a)[0]),
        age_optimum=limit(register),
        common_optimum=limit(v),
        margin_age=variation(0.085, register),
        margin_common=variation(0.014, v),
        kick=tests,
        extrapolation=outside,
    )


def read(mounted=False):
    raw = Path(i.__file__).with_suffix(".json").read_bytes()
    prior = json.loads(raw)
    manifest = e.m.source(mounted)[0]["manifest_sha256"]
    chart = e.m.route(12, mounted)
    assert prior["manifest"] == manifest and all(
        prior[k] == v for k, v in chart.items()
    )
    runs = launch(chart)
    x, k = arrays(runs)
    raw_gram = cross(x, x)
    gram = quantized((raw_gram + raw_gram.conj().T) / 2)
    a = e.decode(gram) / SCALE
    # Independent fixed-stop marginal probabilities in the earlier release.
    for j, t in enumerate(STOPS):
        col = np.eye(96)[:, 6 * j : 6 * j + 6]
        diff = np.eye(96)[:, 48 + 6 * j : 48 + 6 * j + 6]
        bank = prior["series"][str(t)]["bounds"]
        for y, key in ((col, "compact"), (col - diff, "quiet_compact")):
            np.testing.assert_allclose(
                i.ends(y.T @ a @ y), bank[key], atol=3.0e-11, rtol=0
            )
    # Reuse each calibration in two separate falsifiers. Neither response
    # enters the fit. Deposit the cross terms measured in the same basis.
    witness = {
        str(t): quantized(cross(x, alt))
        for t, alt in zip(STOPS, np.split(k, 8, axis=1), strict=True)
    }
    witness.update(
        {str(t): quantized(cross(x, np.column_stack(runs[t][:2]))) for t in EXTRA}
    )
    return dict(
        manifest=manifest,
        **chart,
        intact_sha256=sha256(raw).hexdigest(),
        stops=list(STOPS),
        patterns=x.shape[0] // 5,
        scale=SCALE,
        gram=gram,
        witness=witness,
        summary=decode(gram, witness),
    )


if __name__ == "__main__":
    e.cli(read, __file__)
