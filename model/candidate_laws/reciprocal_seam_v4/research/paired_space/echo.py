"""Colour echoes on the six registered holders. Do not use field coordinates."""

import json
from pathlib import Path

import numpy as np

from ...openwave.row_26 import joint_regions as prep
from ...openwave.row_26 import six_radii as six

HERE = Path(__file__).resolve().parent
PATH = six.PATH
IDS = np.arange(729).reshape((3,) * 6)
SITES = [np.moveaxis(IDS, i, 0).reshape(3, -1) for i in range(6)]
SWAPS = [IDS.swapaxes(i, i + 1).ravel() for i in range(5)]
BLANK = np.ones(3) / 3
X = np.array([0.0, 1.0, 0.0])
Y = np.array([0.0, 0.0, 1.0])


def inputs():
    ref = prep.prepare(6, 0.5)
    delta = np.zeros_like(ref)
    ids = prep.wave.IDS
    launches = dict(six.launches())
    delta[np.ix_(ids, ids)] = (launches["outer"] - launches["dephased"]) / 512
    return ref, delta


def contact(rho, k):
    for i in range(1 - k % 2, 5, 2):
        a = SWAPS[i]
        rho = rho + 1j * rho[a]
        rho = (rho - 1j * rho[:, a]) / 2
    return rho


def marginal(rho, i, hit=False):
    return sum(rho[np.ix_(a, a)] for a in (SITES[i][1:2] if hit else SITES[i]))


def inject(rest, i, probs):
    result = np.zeros((729, 729), complex)
    for a, p in zip(SITES[i], probs, strict=True):
        if p:
            result[np.ix_(a, a)] = p * rest
    return result


def table(rho, i, j):
    # Both input matrices are stationary under A. Count from the first
    # appointment towards the responder, including the intervening wait.
    n = abs(i - j)
    start = 1 - min(i, i + int(np.sign(j - i))) % 2
    hits = []
    rates = np.zeros((2, 2))
    launch = marginal(rho, i)
    for row, x in enumerate((BLANK, X)):
        r = inject(launch, i, x)
        for k in range(start, start + n):
            r = contact(r, k)
        part = marginal(r, j, hit=True)
        hits.append(np.trace(part).real)
        hit = contact(inject(part, j, X), start + n)
        rest = marginal(hit, j)
        for col, y in enumerate((BLANK, Y)):
            out = inject(rest, j, y)
            for k in range(start + n + 1, start + 2 * n + 1):
                out = contact(out, k)
            rates[row, col] = out.diagonal()[SITES[i][2]].sum().real
    return np.column_stack([hits, rates])


def contrast(a):
    return float(a[1, 2] - a[1, 1] - a[0, 2] + a[0, 1])


def receipt():
    chart = six.chart()
    ref, change = inputs()
    for a in (ref, change):
        for t in (0, 1):
            np.testing.assert_allclose(contact(a, t), a, atol=1e-14)
    pairs = []
    for i in range(6):
        for j in range(6):
            if i == j:
                continue
            n = abs(i - j)
            epoch = 1 - min(i, i + int(np.sign(j - i))) % 2
            base = table(ref, i, j)
            slope = table(change, i, j)
            trials = {}
            for sign in (-1, 0, 1):
                rates = base + sign * slope
                trials[str(sign)] = {
                    "hit_and_two_replies": rates.round(13).tolist(),
                    "contrast": round(contrast(rates), 13),
                }
            pairs.append(
                {
                    "id": f"{PATH[i]}>{PATH[j]}>{PATH[i]}",
                    "indices": [i, j],
                    "launch_hit_reply_return": [
                        epoch,
                        epoch + n,
                        epoch + n + 1,
                        epoch + 2 * n + 1,
                    ],
                    "arms": trials,
                }
            )
    return {
        "holders": PATH,
        "guide_field": chart["field"],
        "priorities": chart["priorities"],
        "source": json.loads((HERE / "pulses.json").read_bytes())["source"],
        "trial": "Prepared Level 4, q=1/2 and outer change times sign/512. X=2, Y=3. One record per visit including waits.",
        "pairs": pairs,
    }


if __name__ == "__main__":
    print(json.dumps(receipt(), indent=1, allow_nan=False))
