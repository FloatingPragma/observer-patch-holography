"""A two-sweep interferometer with the stationary contact price as reference."""

from hashlib import sha256
import json
from pathlib import Path
import numpy as np

from . import local_mean as m

r = m.r


def trace_words(keys, swaps, projector, exposure):
    eye = np.eye(len(swaps[0]))
    phase = np.exp(-2j * r.G * exposure)
    moves = [
        (eye - (1 - phase) / 2 * (eye - s), r.G * phase * (eye - s)) for s in swaps
    ]
    out = []
    for word in keys:
        v = eye
        dv = np.zeros_like(v)
        while word:
            word, digit = divmod(word, 6)
            assert digit
            s, ds = moves[digit - 1]
            v, dv = v @ s, dv @ s + v @ ds
        out.append([np.trace(projector @ a) / np.trace(projector) for a in (v, dv)])
    return np.array(out).T


def paths(chart, q):
    """Count the electric visits, unequal contacts and equal-rank turns separately."""
    out = []
    order = sum(chart["layers"], []) * 2
    layers = sum(([k] * len(layer) for k, layer in enumerate(chart["layers"] * 2)), [])
    for mask in range(1 << 11):
        if mask & (mask * 2):
            continue
        choose = np.array([mask >> i & 1 for i in range(11)], bool)
        w = q[(np.diff(q, axis=1)[:, choose] != 0).all(1)].copy()
        # Code 0 for like charges. The sign distinguishes hop versus stay.
        row = np.zeros((len(w), 25), dtype=np.int64)
        for j, i in enumerate(order):
            if not j or layers[j] != layers[j - 1]:
                row[:, 0] += (w.cumsum(1) ** 2).sum(1)
            x, y = w[:, i], w[:, i + 1]
            cut = w[:, : i + 1].sum(1)
            code = (cut + y - x) ** 2 - cut**2 + 100
            assert np.all(code > 0)
            if choose[i]:
                row[:, 3 + j] = -code
                w[:, [i, i + 1]] = w[:, [i + 1, i]]
            else:
                row[:, 3 + j] = code * (x != y)
                for k, c in enumerate([1, 0]):
                    take = (x == c) & (y == c)
                    row[take, 1 + k] = 6 * row[take, 1 + k] + (
                        w[take, : i + 1] == c
                    ).sum(1)
        out.append(row)
    return np.concatenate(out)


def scalar(code, exposure):
    t = (abs(code) - 100) / 216
    a = np.hypot(r.G, t)
    sine, cosine = np.sin(a * exposure), np.cos(a * exposure)
    if code < 0:
        amp = 1j * r.G * sine / a
        derivative = -r.G * cosine
    else:
        amp = cosine + 1j * t * sine / a
        derivative = -1j * a * sine - t * cosine
    return np.exp(-1j * (r.G + t) * exposure) * amp, r.G + t + derivative / amp


def traces(records, n, exposure=1.0):
    power = records[:, 0] / 108
    v = np.exp(-1j * exposure * power)
    dv = power.astype(complex)
    codes = np.unique(records[:, 3:])
    table = np.zeros((max(abs(codes)) * 2 + 1, 2), complex)
    for code in codes:
        table[code] = scalar(code, exposure) if code else [1, 0]
    for code in records[:, 3:].T:
        v *= table[code, 0]
        dv += table[code, 1]
    dc = v * dv
    col, i = np.unique(records[:, 1], return_inverse=True)
    a, b = trace_words(col, r.e.m.colour(), np.eye(5), exposure)
    dc, v = dc * a[i] + v * b[i], v * a[i]
    neutral, i = np.unique(records[:, 2], return_inverse=True)
    values = []
    for projector in r.neutral()[1]:
        a, b = trace_words(neutral, r.neutral()[0], projector, exposure)
        values.append([(v * a[i]).sum() / n, (dc * a[i] + v * b[i]).sum() / (2 * n)])
    return np.array(values)


def compare(c2, source):
    p = np.asarray(source["sweep_ports"][1]) / source["unit"]
    u = (2 * p[0] - 1) + 1j * (2 * p[1] - 1)

    def edges(z, lo, hi):
        a = z * u[lo:hi, lo:hi] * np.conjugate(c2)
        return np.linalg.eigvalsh((a + a.conj().T) / 2)[[0, -1]].tolist()

    controls = []
    for sign in (1, -1):
        v = (np.eye(22)[7] + sign * 1j * np.eye(22)[9]) / np.sqrt(2)
        controls.append(float((1j * (v.conj() @ u @ v) * c2.conjugate()).real))
    return dict(
        N=edges(1j, 0, 3),
        P=edges(1j, 3, 6),
        split=edges(1j, 6, 22),
        aligned_N=edges(1, 0, 3),
        aligned_P=edges(1, 3, 6),
        split_signs=controls,
    )


def omitted(two, prior):
    first = json.loads(Path(r.__file__).with_suffix(".json").read_bytes())
    beta = np.asarray(prior["coefficients"])
    values = []
    for u, row in zip(two, first["sectors"], strict=True):
        mu = np.array([row["normalized_u_re"], row["normalized_u_im"]])
        c = np.array([row["normalized_re"], row["normalized_im"]])
        g = np.array([[1 + u.real, u.imag], [u.imag, 1 - u.real]]) / 2 - np.outer(
            mu, mu
        )
        e = c - g @ beta
        assert np.linalg.eigvalsh(g)[-1] < 0.501
        val = e @ np.linalg.solve(g, e)
        values.append(dict(residual=e.tolist(), square=float(val)))
    rms = np.sqrt(np.array([1 / 3, 1 / 2, 1 / 6]) @ [v["square"] for v in values])
    return dict(sectors=values, rms=float(rms))


def read(mounted=False):
    chart, q, _, _ = r.layouts(mounted)
    raw = Path(m.__file__).with_suffix(".json").read_bytes()
    prior = json.loads(raw)
    rates = Path(m.ports.__file__).with_suffix(".json").read_bytes()
    assert prior["phase_price_sha256"] == sha256(rates).hexdigest()
    assert prior["manifest_sha256"] == r.e.m.source(mounted)[0]["manifest_sha256"]
    assert all(prior[k] == v for k, v in chart.items())
    records = paths(chart, q)
    assert len(records) == prior["layout_paths"]
    t, dt = traces(records, len(q)).T
    w = [1 / 3, 1 / 2, 1 / 6]
    assert abs(w @ t - complex(*(np.array(prior["delay_two_plus"]) * 2 - 1))) < 1e-13
    c2 = w @ (dt - r.price(np.array(r.KS)) * t)
    return dict(
        release=prior["release"],
        manifest_sha256=prior["manifest_sha256"],
        local_mean_sha256=sha256(raw).hexdigest(),
        phase_price_sha256=sha256(rates).hexdigest(),
        sector_phase=np.column_stack((t.real, t.imag)).tolist(),
        sector_duration=np.column_stack((dt.real, dt.imag)).tolist(),
        centered=[float(c2.real), float(c2.imag)],
        comparison=compare(c2, json.loads(rates)),
        omitted=omitted(t, prior),
    )


if __name__ == "__main__":
    r.e.cli(read, __file__)
