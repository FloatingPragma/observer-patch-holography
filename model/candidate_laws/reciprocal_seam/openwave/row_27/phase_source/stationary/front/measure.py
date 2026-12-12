"""Read both edges of one lobe, with and without channel gain calibration."""

import argparse
import json
from pathlib import Path

import numpy as np

from ..measure import Detector, Survey, evolve, require
from .....receipts import matches

HERE = Path(__file__).resolve().parent
SEED = 207526
RING = np.exp(1j * np.arange(6) * np.pi / 3)


def peak(y):
    """Index of the first positive maximum of each column."""
    tops = (y[1:-1] > 0) & (y[1:-1] > y[:-2]) & (y[1:-1] > y[2:])
    require(tops.any(axis=0).all(), "Missing peak")
    return 1 + tops.argmax(axis=0)


def crossing(y, height, rising):
    """Linear interpolation between two registered samples at the receiver."""
    z = (y - height) * (1 if rising else -1)
    mask = (z[:-1] < 0) & (z[1:] > 0)
    require(mask.any(axis=0).all(), "Missing crossing")
    j = np.arange(z.shape[1])
    n = mask.argmax(axis=0)
    x, w = z[n, j], z[n + 1, j]
    require(min(-x.max(), w.min()) > 1e-8, "Marginal crossing")
    return n - x / (w - x)


def compare(pair, half, inward, rising):
    high, low = (crossing(y, h, rising) for y, h in zip(pair, half, strict=True))
    require(np.array_equal(np.floor(high), np.floor(low)), "Changed bracket")
    a, b = RING @ high[1:], RING @ low[1:]
    require(min(abs(a), abs(b), abs(inward)) > 1, "Weak gradient")
    cosine = (a / abs(a) - b / abs(b)) * abs(inward) / inward
    return dict(
        lag=round(float(high[0] - low[0]), 10),
        turn_deg=round(float(np.angle(a / b, deg=True)), 9),
        toward=round(float(cosine.real), 10),
    )


def run():
    raw = json.loads((HERE.parent / "readings.json").read_text())
    unit = raw["scale"]
    det = Detector(Survey(4))
    det.rng = np.random.default_rng(SEED)
    require(det.digests == raw["collider"], "Changed instrument")
    pilots = np.array(raw["pilots"]) / unit
    rows = []
    for row in raw["rows"]:
        tx, rx = row["sender"], row["receiver"]
        i = [r[0] for r in raw["apertures"]].index(rx)
        ports = [det.faces[f] for f in raw["apertures"][i]]
        # Independent phase-blind calibration, before reading the coherent pair.
        drive = det.ch.C[:, [det.faces[tx]]].toarray().astype(float)
        F = evolve(det, ports, drive)[:, :, 0]
        quiet = F * row["loops"]
        quiet[1:] += F[:-1] * row["echo"]
        p = peak(quiet)
        cols = np.arange(7)
        fixed = quiet[p, cols] / 2
        rise_level = round(quiet[p[0] - 1, 0] * unit)
        inward = -(RING @ crossing((-1) ** i * pilots[:, i], 0, False)[1:])

        a, b, c, d = np.array(row["four_means"]).transpose(2, 0, 1)
        pair = np.array([a - b, c - d]) / (2 * unit)
        require(abs(pair.mean(axis=0) - quiet).max() < 2e-13, "Wrong blank")
        require(all(np.array_equal(peak(y), p) for y in pair), "Peak moved")
        hits = []
        for y in pair[:, :, 0]:
            start = int(np.flatnonzero(y > 1e-7)[0])
            stop = int(np.flatnonzero(y > rise_level / unit)[0])
            margin = y[stop] - rise_level / unit
            require(min(margin, rise_level / unit - max(y[:stop])) > 1.2e-6, "Margin")
            hits.append(
                dict(start=start, stop=stop, hand=det.hand(rx, tx, start, stop))
            )
        record = dict(
            sender=tx,
            receiver=rx,
            loops=row["loops"],
            echo=row["echo"],
            rise_level=int(rise_level),
            hits=hits,
        )
        for name, half in [
            ("blank", [fixed, fixed]),
            ("own", pair[:, p, cols] / 2),
        ]:
            record[name] = {
                key: compare(pair, half, inward, rising)
                for key, rising in [("rise", True), ("fall", False)]
            }
        rows.append(record)
    return dict(run=raw["run"], scale=unit, seed=SEED, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    data = run()
    if parser.parse_args().verify:
        require(matches(HERE / "readings.json", data), "Changed front comparison")
        print("Verified both edges and 12 rising clock intervals.")
    else:
        print(json.dumps(data, separators=(",", ":")))
