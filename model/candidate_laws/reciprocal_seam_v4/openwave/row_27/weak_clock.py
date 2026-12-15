"""Two rounds of bilateral weak messages on all contacts of the colour guide."""

from hashlib import sha256
import json
from math import log, log1p, sqrt
from pathlib import Path

import numpy as np

from ..row_26 import mechanical_wall as wall, pair_ruler as wave, six_radii as six

OUT = Path(__file__).with_suffix(".json")
ETA = 1 / 4096
NU = 1 / 32
Z = np.array([1, 0, -1])
SIGNS = (-1, 1)
GAPS = (2, 16, 2**20)
# Neither the pooled ancilla channel nor an unobserved sweep couples
# different colour counts across the two indices of a density matrix.
LABELS = 7 * (wall.WORDS == 1).sum(0) + (wall.WORDS == 2).sum(0)
GROUPS = [np.flatnonzero(LABELS == j) for j in np.unique(LABELS)]


def channel(rho, site, sign=0, way=0):
    """Fresh trit, then trace it out. Zero means average the corresponding sign."""
    labels = wall.WORDS[site]
    sigma = (1 + sign * Z) / 3
    ids = np.moveaxis(six.GRID, site, 0).reshape(3, -1)
    partial = sum(rho[np.ix_(v, v)] for v in ids)
    x = (1 - ETA) * rho
    if way:
        left = sigma[labels]
        x = x + 1j * way * sqrt(ETA * (1 - ETA)) * (left[:, None] - left[None, :]) * rho
    for w, v in zip(sigma, ids, strict=True):
        x[np.ix_(v, v)] += ETA * w * partial
    return x


def operation(rho, layer, sign=0, way=0, outcome=0):
    """Pooled by default. A fixed setting/outcome is applied to all active sites."""
    active = [i for j in layer for i in (j, j + 1)]
    for i in active:
        rho = channel(rho, i, sign, way)
    rho = wall.turn(wall.turn(rho, layer).conj().T, layer).conj().T
    for i in active:
        ans = Z[wall.WORDS[i]]

        def weight(b):
            return np.sqrt((1 + b * NU * ans) / 2)

        rho = rho * sum(
            np.outer(weight(b), weight(b)) for b in ([outcome] if outcome else SIGNS)
        )
    return rho


def round_trip(rho, **kwargs):
    return operation(operation(rho, wall.A, **kwargs), wall.B, **kwargs)


def powers(gap):
    f = wall.turn(wall.turn(np.eye(729), wall.A), wall.B)
    return [np.linalg.matrix_power(f[np.ix_(idx, idx)], gap // 2 - 1) for idx in GROUPS]


def unobserved(rho, blocks):
    result = np.zeros_like(rho)
    for idx, f in zip(GROUPS, blocks, strict=True):
        address = np.ix_(idx, idx)
        result[address] = f @ rho[address] @ f.conj().T
    return result


def odds(change):
    return np.array([-0.5 * np.trace(change[p]).real for p in six.SWAP])


def marker(name):
    x = np.zeros((729, 729), complex)
    launches = dict(six.launches())
    x[np.ix_(wave.IDS, wave.IDS)] = launches[name] - launches["dephased"]
    return x


def post(gaps=GAPS):
    # At the tracial reference all pooled operations are unital. Propagate
    # the linear contrast explicitly and preserve every colour permutation.
    layers = {d: powers(d) for d in gaps}
    out = {}
    for name in wave.binary.LABELS[1:]:
        x = marker(name)
        y = round_trip(x)
        rows = []
        for d in gaps:
            target = round_trip(unobserved(y, layers[d]))
            assert abs(np.trace(target)) < 2e-9
            rows.append(odds(target).tolist())
        out[name] = dict(initial=odds(x).tolist(), final=rows)
    return out


def geometry(n):
    g = sqrt(0.5)
    diff = np.diff(np.eye(n), axis=0)
    h = 2 * (1 - g) * np.eye(n) + g * diff.T @ diff
    green = np.linalg.inv(h)
    ratios = green[:, None, :] / green[None, :, :]
    c = sqrt(float(np.max(ratios.max(2) / ratios.min(2))))
    return h, c


def budget(d, n, drift=0.0):
    # drift bounds the change in log proper duration per bin at each site.
    _, c = geometry(n)
    edge = 2 * log1p(2 / (d - 1))
    lapse = (n - 1) * edge + 2 * drift
    return dict(
        green_cross_root=c, edge=edge, lapse_spread=lapse, log_area=(2 * c - 1) * lapse
    )


def examples():
    h, _ = geometry(6)
    g = sqrt(0.5)
    rows = []
    for a in (-0.1, 0.0, 0.1):
        r = np.array([1, 1, 1 + a, 1 + a, 1, 1])
        n = np.sqrt(h @ r / (2 * (1 - g) * r))
        ratio = 6 / (n @ (r * r))
        # The required gain change when proper clock units follow n exactly.
        rows.append(
            dict(
                offset=a,
                lapse=n.tolist(),
                end_ratio=ratio,
                required_log_spread=log(max(n) / min(n)),
            )
        )
    return rows


def report():
    parent = wave.OUT.read_bytes()
    return dict(
        chart=json.loads(parent)["chart"],
        impulse_receipt_sha256=sha256(parent).hexdigest(),
        sender_fraction=ETA,
        receiver_strength=NU,
        hit_excess=ETA * NU / 3,
        separation=list(GAPS),
        odd_slopes=post(),
        tube_bounds={
            str(n): [budget(d, n) for d in (4096, 2**16, 2**20)] for n in (3, 6)
        },
        synthetic=examples(),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
