"""Move the same lower while matched exchange price distributions agree."""

from functools import cache
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import five_sites as f
from . import four_taps as taps

OUT = Path(__file__).with_suffix(".json")
# A sign on a coefficient ahead of the four masks flips just one input.
# Each letter denotes a two-level axis. Order is holders 0,1,3,4.
PANELS = {
    "mean": ((3, "ZZZZ"), (-1, "WWZZ")),
    "joint": ((4, "UUVV"), (-1, "UUVX"), (-8, "DZDZ")),
    "wrong_phase": ((4, "UUVV"), (1, "UUVX"), (-8, "DZDZ")),
    "longer": (
        (24, "DDZZ"),
        (-92, "DZDZ"),
        (68, "DZZD"),
        (-21, "UUVX"),
        (-48, "UVUX"),
        (-48, "VUXU"),
    ),
}
BASIS = dict(
    Z=(1, 2, "Z"),
    D=(2, 3, "Z"),
    W=(1, 2, "X"),
    U=(2, 3, "Y"),
    V=(1, 3, "Y"),
    X=(1, 3, "X"),
)


def eigen(label, sign):
    a, b, axis = BASIS[label]
    if axis == "Z":
        return {a if sign == 1 else b: 1}
    return {a: 1 / np.sqrt(2), b: sign * (1 if axis == "X" else -1j) / np.sqrt(2)}


@cache
def block(names):
    """Propagate one conserved population, keeping its electric readings."""
    a, b, c, d = names
    s = f.sector([a, b, 5, c, d], bias=2)
    assert np.allclose(s.electric, 16 / 108)
    order = tuple(s.owners.index(h) for h in f.PATH)
    ix = {tuple(w[j] for j in order): i for i, w in enumerate(s.words)}
    layers = [expm(-1j * s._generator(g)) for g in s.layers]
    return s, ix, layers


@cache
def readings(axes):
    """Rows are mask parities +,−. Marginalize unseen total colour counts."""
    groups = {}
    inputs = list(product((1, -1), repeat=4))
    for col, signs in enumerate(inputs):
        rays = [eigen(label, sign) for label, sign in zip(axes, signs, strict=True)]
        for a, b, c, d in product(*[r.items() for r in rays]):
            names = tuple(sorted(t for t, _ in (a, b, c, d)))
            s, ix, _ = block(names)
            if names not in groups:
                groups[names] = np.zeros((len(s.words), 16), complex)
            groups[names][ix[a[0], b[0], 5, c[0], d[0]], col] += (
                a[1] * b[1] * c[1] * d[1]
            )

    hist = np.zeros((16, 6, 10))
    for names, y in groups.items():
        s, _, steps = block(names)
        index = f.location(s)
        for t in range(6):
            # Independent runs end with the joint exchange signs just before the
            # matching or the position of the lower immediately afterwards.
            a, b = (s.swaps[i] for i in s.layers[t % 2])
            for j, z in enumerate((a, b, a[b])):
                hist[:, t, 5 + j] += np.sum((y.conj() * y[z]).real, axis=0)
            # Fresh two-quadrature measurements across link 12. The lower
            # occupations on its two sides and the attached fluxes both move.
            right = (index >= 2).astype(int)
            swap = s.swaps[2]
            diff = right - right[swap]
            for col, z in enumerate((1j * diff, diff**2)):
                hist[:, t, 8 + col] += np.sum(
                    (y.conj() * y[swap] * z[:, None]).real, axis=0
                )
            y = steps[t % 2] @ y
            for j in range(5):
                hist[:, t, j] += np.sum(abs(y[index == j]) ** 2, axis=0)
    assert np.allclose(hist[:, :, :5].sum(axis=2), 1, rtol=0, atol=5e-14)
    parity = np.prod(inputs, axis=1)
    return hist.mean(axis=0), np.einsum("i,itj->tj", parity, hist) / 16


def calibration(panel):
    weight = sum(abs(n) for n, _ in panel)
    return tuple(
        sum((abs(n) if i == 0 else n) * readings(axes)[i] for n, axes in panel) / weight
        for i in range(2)
    )


def report():
    out = []
    for name, panel in PANELS.items():
        base, gain = calibration(panel)
        stop = 3
        change = []
        for case in taps.CASES:
            r = taps.run(*case)
            q = gain[stop, 2] * r["parity"]
            change.append(
                dict(
                    radius=case[0],
                    cosine=case[1],
                    shift=case[2],
                    home_rate=base[stop, 2] + q,
                    difference=q,
                )
            )
        out.append(
            dict(
                panel=name,
                draws=panel,
                base=base.tolist(),
                gain=gain.tolist(),
                tests=change,
            )
        )
    return dict(
        scope="Age 1 through 6. Five lower probabilities after each matching, then both Swap means and their product before it, then the current and real transfer on 12 just before the matching. Fresh copies.",
        path=f.PATH,
        flux_in_priority_order=[2, -2, 2, -2],
        fixed_fluxes=f.wiring(2)[2],
        records=out,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
