"""Calibrate seven active prices on fresh copies of the longest crossed flight."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import crossed_flight as flight

OUT = Path(__file__).with_suffix(".json")
WEIGHTS = (1, 3, 5, 7, 5, 3, 1)


def stops(sector, xy, control, calibrate):
    """Keep each coherent launch. No monitoring during flight."""
    x, y = xy.T
    state = np.column_stack(
        [
            ((x == 0) + z * (x == 9)) * (y == j)
            for z in (1, 1j, -1, -1j)
            for j in (2, 11)
        ]
    ) / np.sqrt(2)
    extra = np.zeros(len(xy))
    if control == "one_body":
        extra = 0.17 * np.sin(x) + 0.13 * np.cos(y)
    ops = [
        expm(-1j * (sector._generator(layer) + np.diag(extra)))
        for layer in sector.layers
    ]
    panels = []
    for t in range(1, 5):
        op = ops[(t - 1) % 2]
        if (control, t) in (("active", 4), ("idle", 1), ("opposed", 1), ("opposed", 2)):
            flux = np.array(sector.fluxes)[:, sector.edges.index(flight.EDGES[5])]
            delta = flux**2 / (216 if control == "active" else 432)
            if t == 2:
                delta = -delta
            op = expm(
                -1j * (sector._generator(sector.layers[(t - 1) % 2]) + np.diag(delta))
            )
        state = op @ state
        if not calibrate:
            continue

        def compare(a, b, tag):
            # Incoming X and Y sites on the two extreme routes.
            px, py = (t - 1, 10 - t)[a], (t + 1, 12 - t)[b]
            pair_x = (px - a, px + 1 - a)
            pair_y = (py - b, py + 1 - b)
            keep = np.isin(x, pair_x) & np.isin(y, pair_y)
            e = (pair_x, pair_y)[tag][0]
            perm = sector.swaps[sector.edges.index(flight.EDGES[e])]
            assert np.array_equal(keep, keep[perm])
            z = state[:, b]
            hit = keep & ((x != px) if tag == 0 else (y != py))
            return (
                np.array(
                    [
                        np.sum(abs(z[keep]) ** 2),
                        np.sum(abs(z[hit]) ** 2),
                        np.sum(abs((z - z[perm])[keep]) ** 2) / 4,
                    ]
                )
                .round(14)
                .tolist()
            )

        rows = [compare(0, 0, 1), compare(1, 0, 1), compare(1, 1, 0)]
        if t < 4:
            rows.append(compare(1, 0, 0))
        panels.append(rows)
    end = (ops[0] @ state)[(x == 5) & (y == 7)]
    return panels, (abs(end.reshape(4, 2).T) ** 2).round(14).tolist()


def decode(rows):
    mask, hit, odd = np.asarray(rows).T
    p = hit / mask
    ratio = (mask - 2 * odd) / hit
    scale = np.sqrt(1 + ratio**2 / 4)
    g = np.arcsin(scale * np.sqrt(p)) / scale
    return g * ratio, g


def infer(panels):
    prices = np.empty(7)
    for k, rows in enumerate(panels):
        delta, g = decode(rows)
        if k < 3:
            prices[k] = (delta[1] - delta[0]) / (-6)
            prices[6 - k] = (delta[3] - delta[2]) / (-6)
        else:
            prices[3] = (delta[1] - delta[0] - delta[2]) / (-6)
    return prices, g[1]


def report():
    guide = flight.apparatus(-3)
    other = flight.apparatus(1)
    out = {}
    for control in ("native", "one_body", "active", "idle", "opposed"):
        rows, lower = stops(*guide, control, True)
        _, positive = stops(*other, control, False)
        prices, g = infer(rows)
        predicted = np.pi / 2 - g - np.array([1, -3]) * (prices @ WEIGHTS)
        out[control] = dict(
            rows=rows,
            terminal=[positive, lower],
            prices=prices.round(11).tolist(),
            exchange=round(float(g), 11),
            predicted=predicted.round(10).tolist(),
            measured=flight.phases([positive, lower]).round(10).tolist(),
        )
    return out


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
