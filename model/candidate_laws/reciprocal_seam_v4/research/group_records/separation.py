"""Joint charge and colour reports on both sides of cut six, with no fixed pairs."""

import numpy as np

from ...dynamics import RATE
from ..contact_price import release
from ..free_records.box import cli
from ..tie_code.study import source


COUNTS = (0, 1, 2, 4, 8, 16, 37)


def determinant(a):
    x, y, z = a.T
    return (y - x) * (z - x) * (z - y) // 2


def detector(words, stride, codes, cuts):
    # Record the charged positions without resolving any colour names.
    mask = cuts[:, 5] == 0
    idx = np.flatnonzero(mask)
    w = words[idx]
    loc = np.nonzero(w <= 3)[1].reshape(-1, 6)
    assert np.all((loc < 6).sum(axis=1) == 3)
    colour = np.take_along_axis(w, loc, axis=1)
    a = determinant(colour[:, :3]) * determinant(colour[:, 3:])
    _, key = np.unique(np.where(w <= 3, 0, w) @ stride, return_inverse=True)
    key = key.ravel()
    assert (np.bincount(key, weights=a * a) == 36).all()
    peak = np.max(cuts[idx, :6] ** 2, axis=1)
    assert set(peak) == {4, 9}

    def setting(i, j, k):
        x, y, z = colour[:, [i, j, k]].T
        nz = (x <= 2) & (y <= 2) & (z <= 2)
        ok = nz & (x != y)
        # Only unlike labels can flip both signs and return to this inventory.
        other = codes[idx] + (y - x) * (stride[loc[:, i]] - stride[loc[:, j]])
        flip = np.searchsorted(codes, other)
        assert np.array_equal(codes[flip], other)
        factor = 1j * (3 - 2 * y[ok]) * (3 - 2 * z[ok])

        def measure(v):
            total = float(np.sum(abs(v[idx[nz]]) ** 2))
            mean = np.vdot(v[flip[ok]], factor * v[idx[ok]])
            assert abs(mean.imag) < 1e-12 and abs(mean) <= total + 1e-12
            return dict(mean=float(mean.real), nonzero=total)

        return measure

    across = setting(0, 3, 1)
    inside = setting(0, 1, 2)

    def read(v):
        mass = abs(v[idx]) ** 2
        coeff = np.zeros(int(key.max() + 1), complex)
        np.add.at(coeff, key, a * v[idx] / 6)
        return dict(
            zero=float(mass.sum()),
            both_odd=float(np.vdot(coeff, coeff).real),
            peak_nine=float(mass[peak == 9].sum()),
            across=across(v),
            inside=inside(v),
        )

    return read


def read(mounted=False):
    seats, priority, layers = release.paths(mounted)
    chart, _ = source(mounted)
    words, stride, codes, cuts, _, launch = release.setup()
    measure = detector(words, stride, codes, cuts)
    # Every internal link pays its electric phase, including idle links.
    phase = np.exp(-1j * np.sum(cuts**2, axis=1) / 108)[:, None]
    gates = [release.block(k, RATE, words, stride, codes, cuts) for k in range(9)]
    records = {}
    for hold in (False, True):
        v = launch.astype(complex)
        for n in range(1 + (2 if hold else max(COUNTS))):
            if n in COUNTS and (not hold or n == 2):
                np.testing.assert_allclose(
                    np.sum(abs(v) ** 2, axis=0), 1, rtol=0, atol=2e-11
                )
                records["held" if hold else str(n)] = {
                    name: measure(v[:, p]) for p, name in enumerate(("N", "P"))
                }
            v *= phase
            for k in layers[n % len(layers)]:
                if k == 5 and hold:
                    continue
                stay, move, swap = gates[k]
                v = stay * v + (move * v)[swap]
    return dict(
        manifest_sha256=chart["manifest_sha256"],
        positions=seats,
        priority=priority,
        records=records,
    )


if __name__ == "__main__":
    cli(read, __file__)
