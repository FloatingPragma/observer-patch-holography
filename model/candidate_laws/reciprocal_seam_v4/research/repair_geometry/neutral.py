"""An all-wait sign and the invisible symmetric upper distribution on the same path."""

import numpy as np

from ...dynamics import RATE
from ..common_source import motion
from ..free_records.box import cli
from ..group_records.records import LAYOUTS
from ..tie_code.study import source
from .exchange import group, pair_sign, read_sign, tagged, meter


def initial(spaces, ids, split, size, label=0):
    loc = np.arange(1, 11)
    if split:
        loc[:6] -= 1
    sheet = np.flatnonzero((spaces == loc).all(axis=1)).item()
    v = np.zeros((size, 5), complex)
    # Unfiltered left end pairing, the same input as the occupation test.
    v[ids[sheet, label, 1:], 0] = (
        np.array([[1], [-1]])
        * np.array([(-1) ** sum(a) for a in LAYOUTS])
        / np.sqrt(54)
    )
    return v


def without_upper(data, groups):
    w, stride, codes, cuts = data
    i = groups[:, 0]
    erased = np.where(w[i] == 4, 0, w[i])
    assert np.all(np.diff(erased @ stride) > 0)
    assert (cuts[groups] == cuts[i, None]).all()
    return erased, stride, erased @ stride, cuts[i]


def dynamics(data):
    transforms = [
        (np.eye(5) + s + np.exp(-2j * RATE) * (np.eye(5) - s)) / 2
        for s in motion.colour()
    ]
    gates = [motion.gate(k, data, transforms) for k in range(11)]
    phase = np.exp(-1j * (data[3] ** 2).sum(axis=1) / 108)[:, None, None]

    def apply(v, layer):
        v *= phase
        for k in layer:
            gates[k](v)

    return apply


def measure(v, short, groups):
    # All odd means use a fresh uniformly chosen pair of neutral positions.
    signs = read_sign(v, groups, 4)
    np.testing.assert_allclose(signs, [1 / 3, 1 / 3, 1 / 2, 1 / 3], atol=3e-12, rtol=0)
    z = v[groups]
    marked = z[:, :, :, 2:]
    residual = np.max(
        abs(np.einsum("ij,bjkc->bikc", meter(4), marked) - marked * [6, 4])
    )
    assert residual < 1e-12
    # Projection onto the uniform six-order direction, separately in each block.
    bare = z[:, :, :, 0].sum(axis=1)
    np.testing.assert_allclose(bare, short[:, :, 0], atol=2e-12, rtol=0)
    even = float(np.vdot(bare, bare).real / 6)
    weights = np.sum(abs(z) ** 2, axis=(1, 2))
    return dict(
        odd=signs.tolist(),
        first_pair=pair_sign(v, groups, 4).tolist(),
        all_symmetric_packed=even,
        tag_charge_tv=float(sum(abs(weights[:, 2] - weights[:, 3])) / 2),
    )


def read(mounted=False):
    chart, _ = source(mounted)
    geometry = motion.route(12, mounted)
    data, spaces, ids = motion.sector(12)
    groups = group(data[0], (0, 4))
    assert groups.shape == (13860, 6)
    base, split = [initial(spaces, ids, g, len(data[0])) for g in (False, True)]
    private = tagged(base, groups, 4)
    v = np.concatenate((base[:, :, None], split[:, :, None], private), axis=2)
    short = base[groups].sum(axis=1)[:, :, None]
    full_step = dynamics(data)
    short_step = dynamics(without_upper(data, groups))
    rows = []
    for t in range(max(motion.COUNTS) + 1):
        if t in motion.COUNTS:
            rows.append(dict(count=t, **measure(v, short, groups)))
        if t < max(motion.COUNTS):
            layer = geometry["layers"][t % len(geometry["layers"])]
            full_step(v, layer)
            short_step(short, layer)
    return dict(
        manifest_sha256=chart["manifest_sha256"],
        **geometry,
        columns=["N", "split_N", "odd_odd", "odd_even"],
        readings=rows,
    )


if __name__ == "__main__":
    cli(read, __file__)
