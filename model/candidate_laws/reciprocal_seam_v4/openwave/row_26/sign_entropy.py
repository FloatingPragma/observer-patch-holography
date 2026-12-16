"""How much of the source is visible in separately retained sign records?"""

from itertools import product
import json
from math import log
from pathlib import Path

import numpy as np

from ..row_23 import neutral_balance as nb
from ..row_23.neutral_stress import frame
from .crossing_bit import INPUTS, matched, launch_directions
from .probe_guide import registration
from .regional_null import directions
from .visitor_echo import C, visit, meter

OUT = Path(__file__).with_suffix(".json")
GAIN = log(7 / 3)


def h(p):
    return -p * log(p) - (1 - p) * log(1 - p)


def certificate():
    """Two cuts, exact dyadic effects. Count each incident comparison once per site."""
    for parity, u in ((1, nb.ID), (0, nb.B)):
        q, _, pressure = frame(parity)
        for j in range(6):
            contacts = nb.P[max(j - 1, 0) : j + 1]
            assert np.array_equal(sum(contacts), q[j] - pressure[j])
            assert (nb.flat([nb.pull(u, pressure[j])], 128) * matched()).is_zero()
        assert all(p.trace() == 6 for p in nb.P)
    # Joint A resolves all three signs, without binning. U has a response on each.
    rows = []
    for bits in product((0, 1), repeat=3):
        x = nb.ID
        for k, bit in zip((0, 2, 4), bits, strict=True):
            x = x @ (nb.P[k] if bit else nb.ID - nb.P[k])
        rows.append(int(x.trace().real))
        assert np.vdot(nb.ID[::-1], x) == (-1) ** sum(bits)
    return rows


def reading(d):
    # Two independent banks of copies stop before B and A respectively.
    data = []
    for u in (nb.ID, nb.B):
        d1 = nb.pull(u.conj().T, d) * C
        dp = np.einsum("aij,ji->a", nb.P, d1).real
        plus, minus = (0.3 + s * dp / 2 for s in (1, -1))
        ds = np.array([h(a) - h(b) for a, b in zip(plus, minus, strict=True)])
        err = abs(ds - GAIN * dp)
        assert np.max(abs(dp)) <= C + 1e-14
        assert np.all(err <= abs(dp) ** 3 / 2 + 2e-15)
        data.append(
            dict(
                odd_change=dp.tolist(),
                entropy_change=ds.tolist(),
                site_entropy=np.convolve(ds, [1, 1]).tolist(),
            )
        )
    return data


def moving():
    """Hold the same two sign rates and reverse the relative phase at the A cut."""
    sheet = registration()["1235"]
    (e, (stop, r, _, q, h0)), (f, _) = [visit(sheet, 3, z) for z in (1, 5)]
    assert (stop, r) == (4, 1)
    # Unprobed sign rates at A. The probe experiment starts one neutral cut earlier.
    p = nb.pull(nb.B, nb.P[1:3])
    lines = [meter(z, 0) for z in (1, -3)]
    offset = np.array([t for t, _ in lines])
    w = np.array([-1, 1]) @ np.linalg.inv(np.array([v for _, v in lines]))
    W = nb.ID * (1 - w @ offset) + w[0] * e + w[1] * f
    assert np.max(abs(2 * (W - sum(p)) - q)) < 1e-13
    assert np.max(abs(2 * W - 3 * sum(p) - h0)) < 1e-13
    x, y = [nb.ID[nb.WORDS.index(tuple(map(int, k)))] for k in ("004044", "000444")]
    result = []
    for sign in (-1, 1):
        v = nb.B.conj().T @ (x + 1j * sign * y)

        def read(a):
            return float((v.conj() @ a @ v).real / 2)

        rates = list(map(read, p))
        result.append(
            dict(
                sign=sign,
                odd=rates,
                entropy=sum(map(h, rates)),
                home=list(map(read, [e, f])),
                q=read(q),
                pressure=read(h0),
            )
        )
    return result


def receipt():
    d = launch_directions()
    other, _ = directions()
    arms = dict(F=d["F"], R=d["R"], N=d["N"], V=other / np.linalg.norm(other))
    return dict(
        manifest=json.loads(INPUTS.read_text())["manifest"],
        joint_A=certificate(),
        marginal_gain=GAIN,
        steady={k: reading(z) for k, z in arms.items()},
        moving=moving(),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
