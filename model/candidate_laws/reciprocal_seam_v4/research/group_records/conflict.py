"""Quantify the part of the full launch that loses a pair due to ordinary colour motion."""

from collections import defaultdict
from functools import lru_cache
import numpy as np
from scipy.linalg import expm
from ...openwave.row_04 import local
from ...dynamics import RATE
from ..contact_price.guard import allowed
from ..contact_price.release import paths
from ..free_records.box import cli
from ..tie_code.study import Q, prefix, signed, source


def swap(w, j):
    return w[: j - 1] + (w[j], w[j - 1]) + w[j + 1 :]


def project(v, group):
    y = defaultdict(complex)
    for w, a in v.items():
        i, j = [k for k in range(3 * group, 3 * group + 3) if w[k] <= 3]
        u = list(w)
        u[i], u[j] = u[j], u[i]
        y[w] += a / 2
        y[tuple(u)] -= a / 2
    return y


@lru_cache(None)
def coefficients(a, b, f, mode):
    if mode == "held" or (mode == "within" and not allowed(a, b)):
        return 1, 0
    d = ((f + Q[b] - Q[a]) ** 2 - f * f) / 108
    return expm(-1j * (np.diag([0, d]) + RATE * np.array([[1, -1], [-1, 1]])))[:, 0]


def visit(v, j, mode):
    z = defaultdict(complex)
    for w, a in v.items():
        c, d = coefficients(w[j - 1], w[j], prefix(w)[j], mode)
        z[w] += a * c
        z[swap(w, j)] += a * d
    return z


def norm(v):
    return float(sum(abs(t) ** 2 for t in v.values()))


def loss(p, mode):
    v = {}
    for first, a in signed(p).items():
        w = first + (4 + p,)
        if w[2] <= 3 and w[3] <= 3:
            v[w] = a * np.exp(-1j * sum(f * f for f in prefix(w)) / 108) / np.sqrt(7776)
    z = visit(visit(v, 7, mode), 3, mode if mode != "hold_cut" else "held")
    passed = project(project(z, 1), 0)
    return dict(source=norm(v), miss=norm(z) - norm(passed))


def read(mounted=False):
    (
        chart,
        _,
    ) = source(mounted)
    _, _, layers = paths(mounted)
    assert layers[0] == [6, 2]
    c = local.check_chart(mounted)
    s = local.launch(c)
    halfway = float(abs(local.packet(s, 2)[1, 0]) ** 2)
    end = float(abs(local.packet(s, 3)[2, 0]) ** 2)
    rows = {}
    for p, name in enumerate(("N", "P")):
        weights = defaultdict(int)
        for w, a in signed(p).items():
            if w[2] <= 3 and w[3] <= 3:
                weights[prefix(w)[3]] += a * a
        forced = (weights[-1] * end / halfway + weights[2] * halfway) / 7776
        modes = {k: loss(p, k) for k in ("registered", "within", "hold_cut")}
        assert abs(modes["registered"]["miss"] - forced) < 2e-12
        assert abs(modes["within"]["miss"] - forced) < 2e-12
        assert abs(modes["hold_cut"]["miss"]) < 2e-12
        rows[name] = dict(
            weights=[weights[-1], weights[2]], minimum_loss=forced, observations=modes
        )
    return dict(
        rim_manifest_sha256=chart["manifest_sha256"],
        range_manifest_sha256=c["manifest_sha256"],
        at_16_count_two=halfway,
        at_12_count_three=end,
        launches=rows,
    )


if __name__ == "__main__":
    cli(read, __file__)
