"""Compare a second gap placement on fresh launches at each clock phase."""

import numpy as np

from ..free_records.box import cli
from ..tie_code.study import source, prefix
from .motion import ARMS, route
from .price import calibrate
from .tags import columns


def meters(p, gap, layers):
    # Include both vacant sites and all nine triple members plus the companion.
    support = {}
    for w, j, a in columns(p):
        word = (0,) + w[:3] + (0,) + w[3:] if gap else (0,) + w + (0,)
        support[word] = (j, a)
    signs = np.zeros((len(layers), 3, 3), int)
    field = np.zeros(3, int)
    for w, (j, a) in support.items():
        field[j] += a * a * sum(f * f for f in prefix(w))
        for n, layer in enumerate(layers):
            for k in layer:
                other = w[:k] + (w[k + 1], w[k]) + w[k + 2 :]
                if other in support:
                    i, b = support[other]
                    signs[n, i, j] += a * b
    assert np.all(field % 144 == 0) and np.all(signs % 144 == 0)
    return field // 144, signs // 144


def read(mounted=False):
    chart, _ = source(mounted)
    geometry = route(12, mounted)
    layers = geometry["layers"]
    assert layers == [[8, 4, 0], [9, 3, 7, 1], [6, 10, 2], [5]]
    meter = calibrate()
    cases = {}
    for p, label in enumerate(("N", "P")):
        f, s = meters(p, False, layers)
        g, t = meters(p, True, layers)
        ds = t - s
        df = (g - f) // 9
        np.testing.assert_array_equal(df * 9, g - f)
        np.testing.assert_array_equal(ds[0], np.eye(3, dtype=int) * 9)
        np.testing.assert_array_equal(
            ds.sum(axis=0), -np.array([[0, 1, 0], [1, 0, 0], [0, 0, 1]])
        )
        d = meter["unit"] * np.diag(df) - meter["g"] * ds / 9
        cases[label] = dict(
            square_change=df.tolist(),
            sign_changes_ninths=ds.tolist(),
            phases={arm: (x @ d @ x).tolist() for arm, x in ARMS.items()},
            average_limits=np.linalg.eigvalsh(d.mean(axis=0))[[0, -1]].tolist(),
        )
    return dict(manifest_sha256=chart["manifest_sha256"], **geometry, cases=cases)


if __name__ == "__main__":
    cli(read, __file__)
