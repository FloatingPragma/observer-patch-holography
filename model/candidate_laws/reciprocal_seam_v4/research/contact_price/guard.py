"""Hold only mixed occupied exchanges quiet. Keep all vacancy gates unchanged."""

import numpy as np

from ...dynamics import RATE
from ..free_records.box import cli
from ..tie_code.study import source
from . import release
from .read import terminal


def allowed(a, b):
    return (a == 0) | (b == 0) | ((a <= 3) == (b <= 3))


def read(mounted=False):
    chart, _ = source(mounted)
    _, _, layers = release.paths(mounted)
    states, stride, codes, cuts, t, launch = release.setup()
    phase = np.exp(-1j * (cuts**2).sum(axis=1) / 108)[:, None]
    active = []
    for k in range(9):
        a, b, swap = release.block(k, RATE, states, stride, codes, cuts)
        permit = allowed(states[:, k], states[:, k + 1])
        assert np.array_equal(permit, permit[swap])
        active.append(
            (np.where(permit[:, None], a, 1), np.where(permit[:, None], b, 0), swap)
        )
    result = {}
    for name in ("within", "quiet"):
        rows = []
        v = launch.astype(complex)
        for n in range(38):
            if n in (0, 1, 2, 4, 8, 16, 37):
                rho = abs(v) ** 2
                np.testing.assert_allclose(rho.sum(axis=0), 1, rtol=0, atol=2e-11)
                zero = rho[cuts[:, 5] == 0].sum(axis=0)
                assert not zero.any()
                odd = (abs(t @ v) ** 2).reshape(2, 3, 2).sum(axis=1)
                rows.append(
                    dict(
                        count=n, zero=zero.tolist(), correct_signs=np.diag(odd).tolist()
                    )
                )
            v = v * phase
            if name == "within":
                for k in layers[n % len(layers)]:
                    a, b, swap = active[k]
                    v = a * v + (b * v)[swap]
        result[name] = rows
    p, _ = terminal((0, 0), 1)
    _, o = terminal((1, 1), 1)
    return dict(
        manifest_sha256=chart["manifest_sha256"],
        vacancy_transfer=p,
        vacancy_odd=o,
        forced_fraction=10 * p * o / 27,
        controls=result,
    )


if __name__ == "__main__":
    cli(read, __file__)
