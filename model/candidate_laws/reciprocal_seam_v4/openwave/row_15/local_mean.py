"""A first-harmonic duration estimate calibrated by interference with a stationary copy."""

from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from . import residual as r
from . import phase_price as ports


def double_return(chart, q):
    """Trace U^2 by visiting the disjoint sets of transferred bonds."""
    # Swaps on equal-charge ranks are coded with digits 1…5.
    assert 6**22 < np.iinfo(np.int64).max
    phase = {}
    for x in range(-72, 73):
        t = x / 216
        w = np.hypot(r.G, t)
        a = np.exp(-1j * (r.G + t))
        phase[x] = [
            a * (np.cos(w) + 1j * t * np.sin(w) / w),
            a * 1j * r.G * np.sin(w) / w,
        ]
    factors = np.array([phase[i] for i in range(-72, 73)])
    words = [[], []]
    weights = []
    indices = []
    for m in range(1 << 11):
        if m & (m >> 1):
            continue
        ok = np.ones(len(q), bool)
        for i in range(11):
            if m >> i & 1:
                ok &= q[:, i] != q[:, i + 1]
        ids = np.flatnonzero(ok)
        w = q[ids].copy()
        v = np.ones(len(w), complex)
        enc = np.zeros((2, len(w)), dtype=np.int64)
        for layer in chart["layers"] * 2:
            f = w.cumsum(1)
            v *= np.exp(-1j * (f * f).sum(1) / 108)
            for i in layer:
                x, y = w[:, i], w[:, i + 1]
                ds = (f[:, i] + y - x) ** 2 - f[:, i] ** 2
                assert np.all(abs(ds) <= 72)
                if m >> i & 1:
                    assert np.all(x != y)
                    v *= factors[ds + 72, 1]
                    w[:, [i, i + 1]] = w[:, [i + 1, i]]
                else:
                    take = x != y
                    v[take] *= factors[ds[take] + 72, 0]
                    for j, c in enumerate((1, 0)):
                        both = (x == c) & (y == c)
                        enc[j, both] = 6 * enc[j, both] + (w[both, : i + 1] == c).sum(1)
        np.testing.assert_array_equal(w, q[ids])
        weights.append(v)
        indices.append(ids)
        for row, z in zip(words, enc, strict=True):
            row.append(z)
    total = np.concatenate(weights)
    counts = []
    for parts, swaps in zip(words, (r.e.m.colour(), r.neutral()[0]), strict=True):
        keys, ids = np.unique(np.concatenate(parts), return_inverse=True)
        traces = []
        eye = np.eye(len(swaps[0]))
        turns = [(eye + s - 1j * (eye - s)) / 2 for s in swaps]
        for key in keys:
            h = eye
            while key:
                key, j = divmod(key, 6)
                assert j
                h = h @ turns[j - 1]
            traces.append(np.trace(h) / len(h))
        total *= np.asarray(traces)[ids]
        counts.append(len(keys))
    out = np.zeros(len(q), complex)
    np.add.at(out, np.concatenate(indices), total)
    return out, len(total), counts


def calibration(trace, two):
    weights = np.array([1 / 3, 1 / 2, 1 / 6])
    means = np.array(
        [[v["normalized_u_re"], v["normalized_u_im"]] for v in trace["sectors"]]
    )
    c = np.array([trace["normalized_re"], trace["normalized_im"]])
    gram = (
        np.array([[1 + two.real, two.imag], [two.imag, 1 - two.real]]) / 2
        - (means.T * weights) @ means
    )
    assert np.linalg.eigvalsh(gram)[0] > 0.499
    beta = np.linalg.solve(gram, c)
    assert np.linalg.norm(beta) < 0.25
    assert np.max(np.linalg.norm(means, axis=1)) < 0.018
    return weights @ means, c, gram, beta


def compare(prior, weights, beta, c):
    p = np.array(prior["sweep_ports"][0]) / prior["unit"]
    u = (2 * p[0] - 1) + 1j * (2 * p[1] - 1)
    b = complex(*beta)
    scale = b.conjugate() / complex(*c).conjugate()
    z = scale / abs(scale)
    correction = float(beta @ weights)
    x = b.conjugate() * u
    x = (x + x.conj().T) / 2 - correction * np.eye(22)
    # The zero phase of the signal cancels that of the reference.
    vals = u.diagonal()
    probs = []
    d0 = r.price(1 / 3)
    for value in vals:
        hit = z * complex(value)
        bias = (hit * complex(*weights).conjugate()).real
        centered = (hit * complex(*c).conjugate()).real
        probs.append(
            dict(
                plus=(1 + bias) / 2,
                signed_centered=centered,
                inferred=d0 - correction + abs(scale) * centered,
            )
        )
    np.testing.assert_allclose(
        [v["inferred"] for v in probs], d0 + x.diagonal().real, rtol=0, atol=1e-14
    )

    def edges(h):
        v = np.linalg.eigvalsh(h)
        return v[[0, -1]].tolist()

    assert edges(x[:6, :6])[1] < -0.013602
    sharp = x.diagonal().real[6:]
    assert min(sharp) > -0.006098 and max(sharp) < -0.006061
    return dict(
        z=[z.real, z.imag],
        gain=abs(scale),
        offset=d0 - correction,
        compact_shift=edges(x[:6, :6]),
        split_shift=edges(x[6:, 6:]),
        sharp_split_shift=[float(min(sharp)), float(max(sharp))],
        first_two_split_sum=float(x[6:8, 6:8].sum().real / 2),
        matched_N_minus_P=edges(x[:3, :3] - x[3:6, 3:6]),
        diagonal=probs,
    )


def read(mounted=False):
    chart, q, _, _ = r.layouts(mounted)
    raw = Path(r.__file__).with_suffix(".json").read_bytes()
    trace = json.loads(raw)
    rates = Path(ports.__file__).with_suffix(".json").read_bytes()
    prior = json.loads(rates)
    assert all(trace[k] == v for k, v in chart.items())
    assert (
        prior["manifest_sha256"]
        == trace["manifest_sha256"]
        == r.e.m.source(mounted)[0]["manifest_sha256"]
    )
    out, count, words = double_return(chart, q)
    t = complex(out.mean())
    mu, c, gram, beta = calibration(trace, t)
    return dict(
        release=trace["release"],
        manifest_sha256=trace["manifest_sha256"],
        **chart,
        residual_sha256=sha256(raw).hexdigest(),
        phase_price_sha256=sha256(rates).hexdigest(),
        layout_paths=count,
        distinct_words=words,
        delay_two_plus=[(1 + t.real) / 2, (1 + t.imag) / 2],
        covariance=gram.tolist(),
        coefficients=beta.tolist(),
        added_rms=float(np.sqrt(beta @ c)),
        baseline=r.price(1 / 3),
        comparison=compare(prior, mu, beta, c),
    )


if __name__ == "__main__":
    r.e.cli(read, __file__)
