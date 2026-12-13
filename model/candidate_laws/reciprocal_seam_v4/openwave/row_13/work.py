"""Can a fixed linear combination of electric costs and exchange signs pay for motion?"""

import numpy as np

from . import escape as e
from .reader import PREC, measure, rank_check


def swap(w, v, k, swaps):
    # Flux on an open path is fixed by the reordered word, including exterior.
    perm = w.copy()
    perm[:, [k, k + 1]] = w[:, [k + 1, k]]
    codes = perm @ (6 ** np.arange(11, -1, -1, dtype=np.int64))
    s = np.argsort(codes)
    np.testing.assert_array_equal(w[s], perm)
    a = v[s].copy()
    ranks = (w[:, :k] == 1).sum(axis=1)
    pair = (w[:, k] == 1) & (w[:, k + 1] == 1)
    for i, t in enumerate(swaps):
        pick = pair & (ranks == i)
        a[pick] = t @ v[pick]
    return a


def readings(w, v):
    flat = v.reshape(-1, 6)
    cuts = np.cumsum(np.array([0, 1, 1, 1, 0, -3])[w], axis=1)
    electric = []
    signs = []
    order, reverse, distant, linear = [], [], [], []
    previous = None
    swaps = e.projection()[0]
    for k in range(11):
        write = swap(w, v, k, swaps).reshape(-1, 6)
        delta = flat - write
        signs.append((np.pi / 8) * (delta.conj().T @ delta))
        electric.append(
            flat.conj().T @ ((cuts[:, k, None, None] ** 2) * v / 108).reshape(-1, 6)
        )
        linear.append(flat.conj().T @ (cuts[:, k, None, None] * v).reshape(-1, 6))
        if previous is not None:
            product = write.conj().T @ previous
            order.append((product - product.conj().T) / (2j))
            reverse.append((product + product.conj().T) / 2)
            # Im and Re of S_k S_(k-1), plus S_k S_(k-1) S_k.
            outer = swap(w, write.reshape(v.shape), k - 1, swaps)
            distant.append(write.conj().T @ outer.reshape(-1, 6))
        previous = write
    return np.array(electric + signs + order + reverse + distant + linear)


def first(signs):
    return signs[[11 + i for i in (8, 4, 0)]].sum(0)


def certify(mat):
    # The first 11 columns use squared electric readings in phase units.
    # The next 11 are exchange prices. Then 10 each of imaginary,
    # real and outer exchanges, followed by 11 signed electric readings.
    if mat.shape != (72, 63) or mat.dtype != np.int64:
        raise ValueError("Both delays on the same complete comparison required")
    rank_check(mat, 40000, 10**8)
    rank_check(mat[:, :52], 8200, 10**7)
    rank_check(mat[:, :32], 4000, 10**6)
    for block in np.split(mat, 2):
        rank_check(block[:, :32], 100000, 10**8)


def margins(total, limit):
    # Extend the binary Gram test by mapping [-5,5] to [0,1].
    data = np.rint((total + 5) * 10**11).astype(np.int64).tolist()
    return e.certify(data, (5000 + limit) * 10**8) * 10 - 5 * np.eye(6)


def read(mounted=False):
    manifest = e.m.source(mounted)[0]["manifest_sha256"]
    chart = e.m.route(12, mounted)
    assert set(chart["layers"][0]) == {8, 4, 0}
    data, spaces, ids = e.m.sector(12)
    start = e.setup(data, spaces, ids)[0]
    initial = readings(data[0], start)
    banks = []
    receipt = []
    for t, w, v, *_ in e.stops(mounted, "release", (12, 20)):
        current = readings(w, v)
        change = current - initial
        bank = np.rint(measure(change).T * PREC).astype(np.int64)
        banks.append(bank)
        electric = change[:11].sum(0)
        net = electric + first(change)
        jump = first(current) - current[16]
        bounds = {12: (100, 570, 1780), 20: (140, 370, 2070)}[t]
        items = {}
        for name, x, y in zip(
            ("electric_gain", "net_loss", "final_switch_gain"),
            (electric, -net, jump),
            bounds,
            strict=True,
        ):
            means = measure(x[None])[0]
            np.testing.assert_allclose(margins(means, y), x, atol=2e-11, rtol=0)
            items[name] = dict(
                minimum_milli=y,
                extremes=np.linalg.eigvalsh(x)[[0, -1]].tolist(),
                means=means.tolist(),
            )
        receipt.append(dict(count=t, **items))
    mat = np.vstack(banks)
    certify(mat)
    return dict(
        manifest=manifest,
        **chart,
        stops=receipt,
        changes_times_1e10=mat.tolist(),
        full_minimum_singular=float(np.linalg.svd(mat / PREC, compute_uv=False)[-1]),
    )


if __name__ == "__main__":
    e.cli(read, __file__)
