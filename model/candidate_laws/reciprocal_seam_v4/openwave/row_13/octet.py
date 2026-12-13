"""Two local colour comparisons on the signed ten, including sharp split reports."""

from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh

from . import escape as e
from ..row_14 import class_charge as c
from ..row_14 import fragment_shape as f
from ...research.repair_geometry.colour import determinant, products, reduced

STOPS = (20, *range(48, 81, 4))


def maps():
    """Raw maps from a 3x3 matrix to an odd or even pair in three colour slots."""
    rows = list(product(range(3), repeat=3))
    a = np.zeros((27, 9), dtype=int)
    b = a.copy()
    for j, (x, y, z) in enumerate(rows):
        for r in range(3):
            a[j, 3 * r + z] = determinant((x, y, r))
            b[j, 3 * r + x] += determinant((y, z, r))
            b[j, 3 * r + y] -= determinant((z, x, r))
    return a, b


def basis():
    """Two local settings. Transpose the eight traceless labels on the right."""
    axis = np.arange(9).reshape(3, 3).T.ravel()
    x = np.eye(9, 8)
    x[:, 0] = np.diag([1, -1, 0]).ravel() / np.sqrt(2)
    x[:, 4] = np.diag([1, 1, -2]).ravel() / np.sqrt(6)
    h = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    binary = np.kron(np.kron(h, h), h)
    for m, scale in zip(maps(), (2, 6), strict=True):
        for y in (x, x @ binary):
            yield m @ y / np.sqrt(scale), m @ y[axis] / np.sqrt(scale)


def read(mounted=False):
    chart = e.m.route(12, mounted)
    manifest = e.m.source(mounted)[0]["manifest_sha256"]
    old = Path(c.__file__).with_suffix(".json").read_bytes()
    prior = json.loads(old)
    assert prior["manifest"] == manifest and all(
        prior[k] == val for k, val in chart.items()
    )
    _, singlet = e.projection()
    # Expand the five coordinates to all sharp colour names. For determinant
    # columns B and the basis Z, reduced() gives Bᵀ Z/6 and B Bᵀ Z = 72 Z.
    labels, b = products()
    code = b @ reduced()[0] / 12
    np.testing.assert_allclose(code.T @ code, np.eye(5), atol=1e-14, rtol=0)
    same = code[[len(set(x[:3])) == 2 for x in labels]]
    repeat = same.T @ same
    np.testing.assert_allclose(
        repeat, 0.75 * (np.eye(5) - np.outer(singlet, singlet)), atol=1e-14, rtol=0
    )
    series = {}
    for t, w, v, _, floor, *_ in e.stops(mounted, "release", STOPS):
        if t == STOPS[0]:
            sites = np.nonzero(w == 1)[1].reshape(-1, 6)
            thirds = np.asarray(e.m.Q)[w[:, 3:9]].sum(1)
            charge = thirds / 3
            close = (sites[:, -1] - sites[:, 0] <= 8) & (sites[:, 3] - sites[:, 2] == 1)
            tests = dict(
                octet=np.ones(len(w)),
                signed=(thirds >= -3) & (thirds < 0),
                compact=close,
                price=floor,
                charge_octet=charge,
            )
            weights = np.stack(list(tests.values()))
        # The two local determinant flags always agree on these launches.
        total = v.conj().transpose(0, 2, 1) @ v
        z = singlet @ v
        separate = z.conj()[:, :, None] * z[:, None, :]
        octet = total - separate
        forms = (weights @ octet.reshape(-1, 36)).reshape(-1, 6, 6)
        effects = dict(zip(tests, forms, strict=True))
        readings = v.conj().transpose(0, 2, 1) @ (repeat @ v)
        effects["repeat"] = readings.sum(0)
        effects["repeat_signed"] = readings[tests["signed"]].sum(0)
        effects["determinant_price"] = separate[floor].sum(0)
        effects["fixed"] = (charge @ total.reshape(-1, 36)).reshape(6, 6)
        banks = {k: f.measure(a) for k, a in effects.items()}
        earlier = prior["series"][str(t)]["banks"]["fixed"]
        assert max(abs(np.subtract(earlier, banks["fixed"]))) <= 1
        limits = {
            k: np.linalg.eigvalsh(a)[[0, -1]].tolist() for k, a in effects.items()
        }
        for group, sl in (("N", slice(3)), ("P", slice(3, 6))):
            for key in ("signed", "charge_octet"):
                a = effects[key][sl, sl]
                limits[f"{group}_{key}"] = eigvalsh(a)[[0, -1]].tolist()
                limits[f"{group}_{key}_given"] = eigvalsh(a, effects["octet"][sl, sl])[
                    [0, -1]
                ].tolist()
        series[str(t)] = dict(banks=banks, limits=limits)
    return dict(
        manifest=manifest,
        **chart,
        class_charge_sha256=sha256(old).hexdigest(),
        unit=f.UNIT,
        series=series,
    )


if __name__ == "__main__":
    e.cli(read, __file__)
