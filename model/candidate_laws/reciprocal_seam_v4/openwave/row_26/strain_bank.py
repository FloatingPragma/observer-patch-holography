"""Reconstruct the terminal price of a ten-rung controller on the strain probe."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..row_19 import shared_pointer as pointer
from . import strain_work as w

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**12
SETTINGS = ((1, 1j), (None, 1), (None, 1j), (0.5, 1j))
ARMS = ("dephased", "outer", "minus", "singlet")


def split(x, origin, swaps=w.W.s.SWAP):
    """Project at fixed price P_a + P_c + P_receiver. Orientation index first."""
    a, _, c = origin

    def odd(z, edge):
        return (z - z[:, swaps[edge]]) / 2

    u, v = odd(x, a), odd(x, c)
    both = odd(u, c)
    prices = np.stack((x - u - v + both, u + v - 2 * both, both))
    out = np.zeros((4, *x.shape), complex)
    high = (prices - prices[:, ::-1]) / 2
    out[:3] = prices - high
    out[1:] += high
    return out


def outputs(z, origin, reverse, s, phase):
    """U on each of four price components independently. Last axis pools launches."""
    initial = np.stack((z, phase * z)) / np.sqrt(2)
    out = []
    for x, y in split(initial, origin):
        a = w.shift(x, origin, reverse, 0)
        b = w.shift(y, origin, reverse, s)
        out.append(split(np.stack((a, b)), origin))
    return np.stack(out, axis=1)


def bank(v):
    """Return the final rung histograms for the two packet signs."""
    y = v.reshape(4, 4, -1)
    gram = (y.conj() @ y.swapaxes(1, 2)).real
    hist = np.zeros((2, 10))
    for charge in range(3, 10):
        # charge minus input price is the initial bank rung.
        rung = charge - np.arange(4)
        low = (rung == 3).astype(float)
        for h in (1, 2, 3):
            high = (rung == 3 + h).astype(float)
            for k, x in enumerate((low + high, low - high)):
                hist[k, rung] += x @ gram @ x / 6
    assert np.min(hist) > -1e-13 and np.max(abs(hist.sum(1) - 1)) < 1e-12
    return hist


def record(z, origin, reverse):
    return np.array(
        [
            [bank(outputs(z, origin, reverse, s, f)) for f in (phase, -phase)]
            for s, phase in SETTINGS
        ]
    )


def infer(hist):
    # Each bank starts with mean rung four. Recover the ideal debit.
    gain = np.asarray(hist) @ np.arange(10) - 4
    debit = (7 * gain[:, :, 0] - 5 * gain[:, :, 1]) / 2
    x = debit[:, 0] - debit[:, 1] + np.array([0, 1, 0, 0])
    return x[0] + (1 - x[1] - x[2]) / 2, x[3]


def pointer_input(sign, coherent=True):
    """Reduced A input on holders 1 through 4. Ends wait and factor out."""
    words = np.indices((3,) * 4).reshape(4, -1)
    _, rho = pointer.pointer(pointer.regions.prepare(4), words, (0, 2), sign, coherent)
    return rho


def pointer_probe(rho):
    """Rung distributions with uniformly mixed route order. Keep phases separate."""
    # Restrict to 1 through 4. The receiver and bank operations do not
    # couple to either waiting end. The four-site marginal is sufficient.
    z = np.linalg.cholesky(rho)
    grid = np.arange(81).reshape((3,) * 4)
    swaps = {j: grid.swapaxes(j - 1, j).ravel() for j in (1, 2, 3)}
    origin = w.ORIGINS[0]

    def reading(s, f, reverse):
        def turns(y, t):
            for j in origin[::-1] if reverse else origin:
                x = (1 - t, t, 1)[j - 1]
                y = (y + 1j * x * y[swaps[j]]) / (1 + 1j * x)
            return y

        x = np.stack((z, f * z)) / np.sqrt(2)
        incoming = split(x, origin, swaps)
        results = [
            split(np.stack((turns(a, 0), turns(b, s))), origin, swaps)
            for a, b in incoming
        ]
        return bank(np.stack(results, axis=1))

    return np.array(
        [
            [(reading(s, f, False) + reading(s, f, True)) / 2 for f in (1j, -1j)]
            for s in (1 / 4, 1 / 2, 3 / 4, 1)
        ]
    )


def slope(hist):
    """Initial raw gain slopes. The cleared numerator has degree at most four."""
    s = np.arange(1, 5) / 4
    coef = np.array([8, -6, 8 / 3, -0.5]) * (1 + (1 - s * (1 - s)) ** 2)
    gain = np.asarray(hist) @ np.arange(10) - 4
    return np.tensordot(coef, gain, axes=1)


def pointer_report():
    return dict(
        fields="Mixed orders at A. Axes s=1/4,1/2,3/4,1 then receiver i,-i then packet +,- then rung 0 through 9.",
        **{
            name: np.rint(UNIT * pointer_probe(pointer_input(sign, coherent)))
            .astype(int)
            .tolist()
            for name, sign, coherent in (
                ("sum", 1, True),
                ("difference", -1, True),
                ("classical", 1, False),
            )
        },
    )


def report():
    parent = w.OUT.read_bytes()
    return dict(
        chart=json.loads(parent)["chart"],
        receiver_sha256=sha256(parent).hexdigest(),
        denominator=UNIT,
        pointers=pointer_report(),
        fields="Final rung frequencies at A, axes order abc/cba, setting (1,i),(swaps,1),(swaps,i),(1/2,i), phase sign +/-, packet sign +/-, rung 0 through 9.",
        arms={
            name: [
                np.rint(UNIT * record(z, w.ORIGINS[0], reverse)).astype(int).tolist()
                for reverse in (False, True)
            ]
            for name, z in w.relay.launches()
            if name in ARMS
        },
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report()) + "\n")
