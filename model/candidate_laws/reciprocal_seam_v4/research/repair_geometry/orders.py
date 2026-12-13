"""Six weak charge orders in the two-vacancy experiment, with all gaps erased."""

import numpy as np

from ...dynamics import RATE
from ..common_source import motion
from ..free_records.box import cli
from ..group_records.records import LAYOUTS
from ..tie_code.study import source

# Pair A with the companion. The zero-sum strict sign on B,C is opposite.
BRANCHES = ("N", "N_reversed", "P", "P_reversed")


def tv(a, b):
    return float(np.sum(abs(a - b)) / 2)


def decode(w):
    # Report only the four upper/lower outcomes in order, ignoring every colour
    # and vacancy. Every launch has exactly two lowers.
    which = w[w > 3].reshape(-1, 4) == 5
    code = which @ (1 << np.arange(4))
    key, index = np.unique(code, return_inverse=True)
    return [
        "".join("L" if x >> i & 1 else "U" for i in range(4)) for x in key
    ], index.ravel()


def report(v, index):
    # Evolve sharp minority columns. Form both signs and the unread order copy.
    full = v.reshape(-1, 8)
    np.testing.assert_allclose(full.conj().T @ full, np.eye(8), atol=3e-12, rtol=0)
    rows = []
    for i in range(0, 8, 2):
        a, b = v[:, :, i], v[:, :, i + 1]
        for z in (a - b, a + b):
            p = np.bincount(index, weights=(abs(z) ** 2).sum(axis=1) / 2)
            np.testing.assert_allclose(sum(p), 1, atol=2e-12, rtol=0)
            rows.append(p)
    x = np.array(rows)

    def diagnostics(u):
        return dict(
            frequencies={k: v.tolist() for k, v in zip(BRANCHES, u, strict=True)},
            copied_N=((u[0] + u[1]) / 2).tolist(),
            copied_P=((u[2] + u[3]) / 2).tolist(),
            class_tv=tv(u[0], u[2]),
            phase_tv=[tv(u[0], u[1]), tv(u[2], u[3])],
        )

    # A single decoder can be tested against either class and either gap.
    return dict(
        packed=diagnostics(x[:4]),
        split=diagnostics(x[4:]),
        gap_tv=[tv(x[i], x[i + 4]) for i in (0, 2)],
        four_way_success=float(x[::2].max(axis=0).sum() / 4),
    )


def read(mounted=False):
    chart, _ = source(mounted)
    geometry = motion.route(12, mounted)
    layers = geometry["layers"]
    data, spaces, ids = motion.sector(12)
    w, _, _, cuts = data
    keys, index = decode(w)
    transforms = [
        (np.eye(5) + s + np.exp(-2j * RATE) * (np.eye(5) - s)) / 2
        for s in motion.colour()
    ]
    gates = [motion.gate(k, data, transforms) for k in range(11)]
    phase = np.exp(-1j * (cuts**2).sum(axis=1) / 108)[:, None, None]
    v = np.zeros((len(w), 5, 8), complex)
    for j in range(2):
        loc = np.arange(1, 11)
        loc[:6] -= j
        sheet = np.flatnonzero((spaces == loc).all(axis=1)).item()
        v[ids[sheet, :, 1:].reshape(4, 27), 0, 4 * j + np.arange(4)[:, None]] = (
            np.array([(-1) ** sum(a) for a in LAYOUTS]) / np.sqrt(27)
        )
    readings = []
    for count in range(38):
        if count in motion.COUNTS:
            readings.append(dict(count=count, **report(v, index)))
        if count < 37:
            v *= phase
            for k in layers[count % len(layers)]:
                gates[k](v)
    return dict(
        manifest_sha256=chart["manifest_sha256"],
        **geometry,
        orders=keys,
        readings=readings,
    )


if __name__ == "__main__":
    cli(read, __file__)
