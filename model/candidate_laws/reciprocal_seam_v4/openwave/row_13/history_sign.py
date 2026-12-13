"""One terminal exchange with an independent, uniformly chosen reference launch."""

import json
from pathlib import Path

import numpy as np

from . import rank_gap, retention_sign
from .reader import measure

e = rank_gap.e
UNIT = 10**9
END = 76


def gram(x):
    a = x.reshape(-1, 6)
    return a.conj().T @ a


def ports(**forms):
    f = measure(np.stack(list(forms.values())))
    return dict(zip(forms, np.rint(f * UNIT).astype(int).tolist(), strict=True))


def compare(x, y, selected):
    """At 40, x is the free launch, y is its higher-split amplitude from 36."""
    eye = np.eye(6)

    def plus(reference, *branches):
        # All records are ignored at the detector. No branch gets renormalized.
        ref = reference.reshape(-1, 6)
        total = sum(gram(b) for b in branches)
        np.testing.assert_allclose(total, eye, atol=1e-12, rtol=0)
        match = sum(gram(ref.conj().T @ b.reshape(-1, 6)) for b in branches)
        return eye / 2 + match / 12

    clean, marked, reversed_sign = plus(x, x), plus(x, y, x - y), plus(x, x - 2 * y)
    # Compare the same phase reversal on both copies as a blind control.
    flip = x - 2 * y
    common = plus(flip, flip)
    # Split result, then one three-outcome record N layout / P layout / other.
    z = x - y
    keep = np.ones(len(x), bool)
    keep[selected] = False
    match = np.zeros((6, 6), complex)
    for branch in (y, z):
        for i in [*selected, keep]:
            match += gram(x[i].reshape(-1, 6).conj().T @ branch[i].reshape(-1, 6))
    return ports(
        clean=clean,
        high_record=marked,
        high_then_layout=eye / 2 + match / 12,
        phase=reversed_sign,
        common_phase=common,
        selected=gram(x[selected]),
    )


def read(mounted=False):
    prior = json.loads(Path(retention_sign.__file__).with_suffix(".json").read_bytes())
    chart = e.m.route(12, mounted)
    assert all(prior[k] == v for k, v in chart.items())
    assert prior["manifest"] == e.m.source(mounted)[0]["manifest_sha256"]
    data, spaces, ids = e.m.sector(12)
    x, price, *_ = e.setup(data, spaces, ids)
    words = data[0]
    mask = rank_gap.masks(words)
    high = mask["balanced_vacancy"] & (price > 12)
    selected = [
        np.flatnonzero((words == list(map(int, word))).all(1)).item()
        for word in prior["control"]["middle"]
    ]
    swaps, d = e.projection()
    turns = [(np.eye(5) + 1j * s) / (1 + 1j) for s in swaps]
    gates = [e.m.gate(j, data, turns) for j in range(11)]
    phase = np.exp(-1j * price / 108)[:, None, None]
    rows, y = [], None
    for t in range(END + 1):
        if t:
            for branch in (x,) if y is None else (x, y):
                branch *= phase
                for j in chart["layers"][(t - 1) % 4]:
                    gates[j](branch)
        a = d @ x
        rows.append(
            ports(
                determinants=gram(a),
                electric=gram(x[mask["charged"]]),
                high=gram(a[high]),
            )
        )
        if t == 36:
            y = np.zeros_like(x)
            y[high] = d[None, :, None] * a[high, None, :]
        if t == 40:
            controls = compare(x, y, selected)
            y = None
    np.testing.assert_allclose(gram(x), np.eye(6), atol=1e-12, rtol=0)
    return dict(
        manifest=prior["manifest"],
        **chart,
        unit=UNIT,
        layouts=prior["control"]["middle"],
        count_40=controls,
        from_zero=rows,
    )


if __name__ == "__main__":
    e.cli(read, __file__)
