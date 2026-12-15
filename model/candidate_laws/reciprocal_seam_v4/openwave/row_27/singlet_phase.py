"""Two pulse phases at the next receiver contact on the nine-holder preparation."""

from fractions import Fraction as F
from functools import lru_cache
import json
from math import atan2
from pathlib import Path

import numpy as np

from ..row_26 import nested_screen as source

OUT = Path(__file__).with_suffix(".json")


def propagate(prepared, last):
    """Complex integer columns with a common factor 2^(-last/2)."""
    words = source.basis()[1]
    power = 3 ** np.arange(8, -1, -1)
    codes = words @ power
    a, b = prepared, np.zeros_like(prepared)
    for edge in (source.VISITS * 2)[:last]:
        i, j = map(source.LABELS.index, edge)
        gather = np.searchsorted(
            codes, codes + (words[:, j] - words[:, i]) * (power[i] - power[j])
        )
        a, b = a - b[gather], b + a[gather]
    # Entries bounded by 2^16. Inner products over <=1680 words fit int64.
    return a, b


@lru_cache(None)
def response(path, last):
    """Return (reference, slope) of the even and odd components at +/- pi/2."""
    w, words, _, _ = source.basis()
    sender, receiver = map(source.LABELS.index, path[::2])
    keep = words[:, receiver] == 0
    ray = w * (words[:, sender, None] == 0)
    ar, ai = propagate(ray, last)
    br, bi = propagate(w - ray, last)
    ar, ai, br, bi = (z[keep] for z in (ar, ai, br, bi))
    # Cross term between the ray and its complement. Restore the determinant metric.
    gram = w.T @ w
    inverse = np.rint(np.linalg.inv(gram) * 360).astype(np.int64)
    assert np.max(abs(inverse)) <= 64  # contraction <42*64*2*1680*2^32
    assert np.array_equal(inverse @ gram, 360 * source.EYE)
    re = inverse @ (br.T @ ar + bi.T @ ai)
    im = inverse @ (br.T @ ai - bi.T @ ar)
    base, drive, scale = source.preparation()
    den = 360 * 42 * scale * 2**last
    result = []
    for q in (base, drive):
        rr, ri = source.read(q, re)
        ir, ii = source.read(q, im)
        result.append((F(-2 * (rr - ii), den), F(-2 * (ri + ir), den)))
    return tuple(result)


def panel(path, last):
    (e, o), (de, do) = response(path, last)
    rows = []
    for t in [F(-1, 8), F(1, 8)]:
        even, odd = e + t * de, o + t * do
        rows.append((even + odd, even - odd))
    (a, b), (c, d) = rows
    det = a * d - b * c
    err = F(1, 10000)
    norm = sum(map(abs, (a, b, c, d)))
    return dict(
        reference=[float(e), float(o)],
        slope=[str(de), str(do)],
        blank_subtracted_plus_minus=[[float(x), float(y)] for x, y in rows],
        determinant=float(det),
        determinant_error_at_1e_4=float(norm * err + 2 * err**2),
        phase_turn_rad=atan2(
            float(e * do - o * de) / 4, float(e**2 + o**2 - (de**2 + do**2) / 64)
        )
        if det
        else None,
    )


def report():
    reg = source.reg
    reg.verify(json.loads(reg.OUT.read_bytes()))
    return dict(
        manifest_sha256=reg.DIGEST,
        scope="Calibrated colour pulse, fresh copies. No optical propagation or proper-time premise.",
        records={
            "I3": panel("HGI", 3),
            "I8": panel("HGI", 11),
            "A5": panel("FBA", 8),
            "A10": panel("FBA", 16),
        },
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
