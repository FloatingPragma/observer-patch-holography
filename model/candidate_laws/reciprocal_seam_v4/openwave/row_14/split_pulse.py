"""Joined signed release after supplying any of the sixteen split reports at 40."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import relative_pulse as p


def effects(chart, choices):
    data, spaces, ids = p.e.m.sector(12)
    words, _, _, cuts = data
    floor = np.flatnonzero(p.e.setup(data, spaces, ids)[3])
    assert len(floor) == 16
    rows = p.r.a.layouts(data, 1).ravel()
    run = p.advance(data, chart["layers"])
    settings = []
    for batch in np.array_split(floor[list(choices)], (len(choices) + 3) // 4):
        q = np.zeros((len(words), 5, len(batch)), complex)
        q[batch, :, np.arange(len(batch))] = p.e.projection()[1]
        run(q, 12)
        bank = []
        for sign in (-1, 1):
            x = q * np.exp(-1j * sign * cuts[:, 5, None, None] / 54)
            run(x, 12)
            before = x[rows]
            run(x, 2)
            bank.append((before, x[rows]))
        settings.append(np.array(bank))
    views = np.concatenate(settings, axis=-1)
    weights = p.r.weights(cuts[rows])
    like, unlike = [
        np.array([weights[f"{key}{d}"] for d in p.r.LAGS]) for key in ("like", "unlike")
    ]
    radius = p.r.LAGS**2 @ (5 * unlike - 2 * like) / 42
    broad = (
        (np.cos(np.pi * p.r.LAGS / 6) - 1)
        @ (like - 3 * unlike + (like + unlike) / 7)
        * 2
        / 9
    )
    passed = weights["pass_rate"]
    result = {}
    for key, t, score in (
        ("R", 0, radius),
        ("B", 0, broad),
        ("pass64", 0, passed),
        ("pass66", 1, passed),
    ):
        z = views[:, t]
        result[key] = np.einsum("srej,srek,r->sjk", z.conj(), z, score, optimize=True)
    np.testing.assert_allclose(*result["pass64"], atol=1e-13, rtol=0)
    return words[floor], result


def rates(matrices, x):
    return {key: (x.conj() @ pair @ x).real.tolist() for key, pair in matrices.items()}


def read(mounted=False):
    raw = Path(p.__file__).with_suffix(".json").read_bytes()
    prior = json.loads(raw)
    chart = p.e.m.route(12, mounted)
    assert all(prior[k] == v for k, v in chart.items())
    assert p.e.m.source(mounted)[0]["manifest_sha256"] == prior["manifest"]
    assert p.bypass(chart, mounted) == prior["aperture_sha256"]
    words, m = effects(chart, range(16))
    eye = np.eye(16)
    ranges = {}
    for key, (minus, plus) in m.items():
        ranges[key] = [
            np.linalg.eigvalsh(v)[[0, -1]].tolist() for v in (minus, plus, plus - minus)
        ]
    return dict(
        manifest=prior["manifest"],
        **chart,
        relative_pulse_sha256=sha256(raw).hexdigest(),
        words=words.tolist(),
        signs=["minus", "plus"],
        sharp=[rates(m, x) for x in eye],
        coherent_8_9=[rates(m, (eye[8] + s * eye[9]) / np.sqrt(2)) for s in [1, -1]],
        range_order=["minus", "plus", "difference"],
        ranges=ranges,
    )


if __name__ == "__main__":
    p.e.cli(read, __file__)
