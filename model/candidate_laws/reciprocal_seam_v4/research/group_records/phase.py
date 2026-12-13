"""Terminal colour signs for an exchange between two nominated pairs."""

from collections import defaultdict
from itertools import product

import numpy as np

from ....reciprocal_seam.openwave.row_13.tagged_composites import pairings
from ..contact_price.release import paths
from ..free_records.box import cli
from ..tie_code.study import camera, signed, prefix, source
from . import conflict


def swap(w, i, j):
    out = list(w)
    out[i], out[j] = out[j], out[i]
    return tuple(out)


def parity(v, matching):
    """Integer numerator of the three odd projectors (denominator eight)."""
    for i, j in matching:
        out = defaultdict(int)
        for w, a in v.items():
            out[w] += a
            out[swap(w, i, j)] -= a
        v = out
    return v


def xyz(w):
    """The nonzero action of XYZ divided by i, with third label a null."""
    x, y, z = w[:3]
    if 3 in (x, y, z):
        return w, 0
    return (3 - x, 3 - y, *w[2:]), (3 - 2 * y) * (3 - 2 * z)


def exact():
    a = camera.camera.singlet(((0, 1), (2, 3), (4, 5)))
    b = {swap(w, 1, 2): v for w, v in a.items()}
    assert sum(t * b.get(w, 0) for w, t in a.items()) == 0
    assert sum(t * t for t in a.values()) == 48
    dot = sum(t * xyz(w)[1] * b.get(xyz(w)[0], 0) for w, t in a.items())
    assert dot == 4
    records = []
    for matching in pairings(tuple(range(6))):
        columns = []
        for v in (a, b):
            proj = parity(v, matching)
            columns.append(sum(t * proj[w] for w, t in v.items()))
        records.append(
            dict(pairs=[list(edge) for edge in matching], odd_numerators=columns)
        )
    assert len(records) == 15 and max(sum(r["odd_numerators"]) for r in records) == 384
    return dict(
        xyz_numerator=dot, norm_squared=48, mixture_denominator=768, pairings=records
    )


def local_signs(v):
    """Unconditional terminal probabilities. Use zero outside the indicated sector."""
    out = defaultdict(float)
    seen = set()
    for w, a in v.items():
        if max(w[2:4]) > 3:
            out[0] += abs(a) ** 2
            continue
        i, j, k = [idx for idx, t in enumerate(w) if t <= 3][:3]
        if 3 in (w[i], w[j], w[k]):
            out[0] += abs(a) ** 2
            continue
        # Interfere only words that agree on every unmeasured site.
        ref = list(w)
        ref[i] = ref[j] = 0
        if tuple(ref) in seen:
            continue
        seen.add(tuple(ref))
        for x, y in product((1, -1), repeat=2):
            z = 3 - 2 * w[k]
            amp = 0j
            for r, s in product((1, 2), repeat=2):
                u = list(w)
                u[i], u[j] = r, s
                amp += x ** (r - 1) * (-1j * y) ** (s - 1) * v.get(tuple(u), 0) / 2
            out[x * y * z] += abs(amp) ** 2
    assert abs(sum(out.values()) - 1) < 2e-12
    return dict(
        plus=float(out[1]),
        minus=float(out[-1]),
        zero=float(out[0]),
        mean=float(out[1] - out[-1]),
    )


def read(mounted=False):
    chart, _ = source(mounted)
    _, _, layers = paths(mounted)
    assert layers[0] == [6, 2]
    readings = {}
    for p, key in enumerate(("N", "P")):
        v = {
            w + (4 + p,): a
            * np.exp(-1j * sum(f * f for f in prefix(w)) / 108)
            / np.sqrt(7776)
            for w, a in signed(p).items()
        }
        z = conflict.visit(v, 7, "registered")
        rows = {}
        for mode in ("registered", "within", "held"):
            y = conflict.visit(z, 3, mode)
            # Each sector in the occupied test has two colours on 3 and 4.
            # Sum every other outcome into the null bin.
            rows[mode] = local_signs(y)
        readings[key] = rows
    return dict(
        manifest_sha256=chart["manifest_sha256"], exact=exact(), reports=readings
    )


if __name__ == "__main__":
    cli(read, __file__)
