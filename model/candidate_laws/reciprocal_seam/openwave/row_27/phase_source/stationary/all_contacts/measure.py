"""Apply a calibrated delay reader to every contact exchanging at each field step."""

import argparse
import json
from pathlib import Path
from itertools import combinations
import numpy as np

from ......electric import CHARGE_THIRDS, swap_term
from .....receipts import matches
from .....row_26.vacuum_release.band_drift.measure import clean
from .....row_26.vacuum_release.resonant.measure import HERE as SOURCE
from ..measure import OWNERS, WORDS, forecast, require

HERE = Path(__file__).resolve().parent
DELTA = 2.0**-42


def controls(gap):
    """Independently enumerate the two density matrices on the four stocks.
    Store each real off-diagonal once. Outside swaps have no initial partner.
    """
    a, b = map(tuple, WORDS)
    adjacent = [(0, 1), (1, 2), (2, 3)]

    def exchange(w, i, j):
        x = list(w)
        t = swap_term(x[i], x[j])
        x[i], x[j] = t.left, t.right
        return tuple(x), t.flux

    c = exchange(a, 2, 3)[0]
    d = exchange(b, 0, 1)[0]
    out = []
    for sign in (-1, 1):
        for tag in ("charge", "colour"):
            if tag == "charge":
                prob = {a: 0.5, b: 0.5}
                coh = {(a, b): sign * 0.5}
            else:
                prob = dict.fromkeys([a, b, c, d], 0.25)
                coh = {(a, c): sign * gap / 4, (b, d): sign * gap / 4}
            q = {}
            for w, p in prob.items():
                key = tuple(CHARGE_THIRDS[j] for j in w)
                q[key] = q.get(key, 0) + p
            work = 6 * 8.5 + 1.5
            writes = []
            for left, r in combinations(prob, 2):
                h = coh.get((left, r), 0)
                if h == 0:
                    continue
                require(h * h <= prob[left] * prob[r], "Nonpositive preparation")
                matches = [
                    (i, j, k)
                    for i, j in adjacent
                    for y, k in [exchange(left, i, j)]
                    if y == r
                ]
                ((i, j, k),) = matches
                work -= h * (gap if k != 0 else 1)
                writes.append([OWNERS[i], OWNERS[j], k])
            out.append(
                dict(
                    tag=tag,
                    sign=sign,
                    charges=sorted([list(v) + [p] for v, p in q.items()]),
                    energy=work,
                    swaps=writes,
                )
            )
    require(all(u["charges"] == out[0]["charges"] for u in out), "Charge mismatch")
    require(
        all(out[i]["energy"] == out[i + 1]["energy"] for i in (0, 2)), "Different work"
    )
    return out


def readers(F, stop):
    """Output two linear functionals on the seven recorded sequences.
    A translated template gives its signed delay to first order.
    """
    slopes = np.gradient(F, axis=0)
    n = np.argmax((F[:-1] > 0) & (F[1:] < 0), axis=0)
    cols = np.arange(7)
    x, y = F[n, cols], F[n + 1, cols]
    require(min(x) > 0 > max(y), "Missing directional crossing")
    t = n + x / (x - y)
    theta = np.exp(1j * np.arange(6) * np.pi / 3)
    normal = theta @ t[1:]
    require(abs(normal) > 1, "Weak incident bearing")
    w = np.zeros_like(F)
    s = slice(6, stop + 1)
    A = F[s]
    g = slopes[s]
    g = g - A * ((A * g).sum(axis=0) / (A * A).sum(axis=0))
    w[s] = -g / (g * g).sum(axis=0)
    time = w.copy()
    time[:, 1:] = 0
    turn = w.copy()
    turn[:, 0] = 0
    turn[:, 1:] *= np.imag(theta / normal) * 180 / np.pi
    require(np.max(abs((w * F).sum(axis=0))) < 1e-11, "Gain")
    require(np.max(abs((w * slopes).sum(axis=0) + 1)) < 1e-11, "Timing")
    return time, turn


def run():
    optical = json.loads((HERE.parent / "readings.json").read_text())
    body = json.loads((SOURCE / "readings.json").read_text())
    require(all(optical["run"][k] == v for k, v in body["run"].items()), "Source")
    scale = optical["scale"]
    pilot = np.array(optical["pilots"]) / scale
    gap = (optical["odd"][0] - optical["odd"][1]) / scale
    lo, hi = body["calibration"]["stationary"]["4"]["gap"]
    require(lo < gap < hi, "Independent odd energy")
    rows = []
    for row in optical["rows"]:
        if row["loops"] != 1:
            continue
        i = int(row["sender"] == 429)
        a, b, c, d = np.array(row["four_means"]).transpose(2, 0, 1) / scale
        F = (a - b + c - d) / 4
        actual = (a - b - c + d) * optical["gates"] / 2
        unit = forecast(1.0, pilot, i, 1 - i, 1, row["echo"])
        require(np.max(abs(pilot)) < 1, "Pilot budget")
        records = []
        for end in (16, 18, 21, 25, 31, 36):
            values = dict(stop=end)
            for label, w in zip(("delay", "degrees"), readers(F, end), strict=True):
                u = float(np.sum(unit * w))
                slope = float(np.sum(actual * w))
                scale1 = float(np.sum(abs(w)))
                # Sine is 1-Lipschitz. Outward pad for pilot bins,
                # displayed gap bins and floating arithmetic in the dot product.
                rem = scale1 * (3024 * end**2 * DELTA + 1e-10)
                x, y = sorted([lo * u, hi * u])
                require(
                    x - rem < slope < y + rem and abs(slope) > 2 * rem, "Unresolved"
                )
                values[label] = dict(
                    slope=slope, full=[x - rem, y + rem], control_abs=rem
                )
            records.append(values)
        rows.append(dict(sender=row["sender"], echo=row["echo"], tests=records))
    return clean(dict(denominator=2**42, controls=controls(gap), rows=rows))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    data = run()
    if p.parse_args().verify:
        require(matches(HERE / "readings.json", data), "Changed forecast")
        print("Checked matched energy, all timing windows and finite exposure.")
    else:
        print(json.dumps(data, indent=2))
