"""Four separated means and the reach of a conserved correction."""

import json
from pathlib import Path

import numpy as np

from . import fragment_meter as f

# In the order of the double-vacancy split, y then z.
PAIRS = {"right": (6, 0), "left": (15, 6), "right_second": (0, 3)}


def read(mounted=False):
    raw = json.loads(Path(f.e.__file__).with_suffix(".json").read_bytes())
    chart = f.e.m.route(12, mounted)
    assert all(raw[k] == v for k, v in chart.items())
    assert raw["manifest"] == f.e.m.source(mounted)[0]["manifest_sha256"]
    assert chart["layers"] == list(map(list, f.LAYERS))
    row = next(t for t in raw["release"] if t["count"] == 20)
    m = f.e.decode(row["fragment_block"])
    u, a, i, _ = f.half(True)
    v, b, j, _ = f.half(False)
    separated = (f.WORDS[:, 5, None] == 0) | (f.WORDS[None, :, 0] == 0)
    bridge = f.bridge().reshape(separated.shape)
    starts = list(zip(np.repeat(i, 4), np.tile(j, 4), strict=True))

    def price(w):
        return np.vdot(w, a @ w + w @ b.T).real

    def contrast(left, right):
        nl, nr = np.linalg.norm(left), np.linalg.norm(right)
        assert abs(np.vdot(left, right)) < 1e-12 and min(nl, nr) > 0.5
        settings = [(left / nl + s * right / nr) / np.sqrt(2) for s in (1j, -1j)]
        assert all(not np.any(w[~separated]) for w in settings)
        means = list(map(float, map(price, settings)))
        weight = float(nl * nr)
        return dict(
            weight=weight,
            means=means,
            imaginary=weight * (means[1] - means[0]) / 2,
        )

    out = {}
    for name, (h, k) in PAIRS.items():
        y, z = np.zeros((2, 120, 120))
        y[starts[h]] = z[starts[k]] = 1
        first = u @ z @ v.T
        last = separated * (u.conj().T @ y @ v.conj())
        before = contrast(last, z)
        after = contrast(y, separated * bridge * first)
        control = contrast(y, separated * first)
        signal = after["imaginary"] - before["imaginary"]
        out[name] = dict(
            starts=[
                np.r_[f.WORDS[left], f.WORDS[right]].tolist()
                for left, right in (starts[h], starts[k])
            ],
            fraction_per_uniform_launch=(abs(m[[h, k]]) ** 2).mean(axis=1).tolist(),
            after=after,
            before=before,
            withheld=control,
            difference=signal,
            bound=abs(signal) / (before["weight"] + after["weight"]),
        )
    return dict(**chart, manifest=raw["manifest"], count=20, comparisons=out)


if __name__ == "__main__":
    f.e.cli(read, __file__)
