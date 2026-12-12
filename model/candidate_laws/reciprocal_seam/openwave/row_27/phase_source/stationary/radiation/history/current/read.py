"""The charged clock and the signed work currents on the same two pulses."""

import argparse
from functools import lru_cache
import json
from pathlib import Path
import numpy as np

from .. import history as h
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.causal.moment import (
    transport as m,
)

HERE = Path(__file__).resolve().parent


def differences(y):
    return np.stack([m.adjacent(y, d) - y for d in m.AXES])


def meter(n, edge):
    """Two readouts. One averages both signs, the other opens calibration labels."""
    P = h.CLOCK
    F = h.fringe(n)
    theta = -h.Q / h.K * edge
    assert np.max(abs(theta)) < np.pi / 2

    # Each charge hand has real and imaginary quadratures recorded separately.
    def read(x):
        return np.angle(np.cos(P) + 1j * F * x * np.sin(P))

    real = np.cos(theta)
    # Contrasts are recovered on the blank and equal-sign mixture.
    ref = read(np.ones_like(real))
    hidden = np.tan(read(real)) / np.tan(ref)
    assert np.max(abs(hidden)) <= 1 + 1e-14
    # This gap is certified for the two supplied pulses in the integer test.
    hidden[1 - hidden < 3.93e-13] = 1.0
    unsigned = np.arccos(np.clip(hidden, -1, 1)) * h.K / h.Q
    # On separate matched calibration copies choose an analyzer 90 degrees
    # away and difference the phase quadratures for opposite source signs.
    s = np.sin(theta)
    imag = (np.tan(read(s)) - np.tan(read(-s))) / (2 * np.tan(ref))
    signed = -np.arctan2(imag, hidden) * h.K / h.Q
    return unsigned, signed


def reconstruct(magnitude, first_square):
    """Use only unsigned hand data and the excess flux square at face (1,0)."""
    points = [tuple(pos) for pos in np.argwhere(magnitude > 0)]
    graph = {p: [] for p in points}
    size = magnitude.shape[1]
    # Each nonzero edge belongs to two triangles. Their shared edge along
    # (1,-1) runs from (x,y+1) to (x+1,y).
    bases = set()
    for k, x, y in points:
        if k != 2:
            bases.add((x, y))
        if k != 1:
            bases.add((x, (y - 1) % size))
        else:
            bases.add(((x - 1) % size, y))
    for x, y in sorted(bases):
        u, v = (x + 1) % size, (y + 1) % size
        d = (2, x, v)
        for triangle in [((0, x, y), (1, x, y), d), ((0, x, v), (1, u, y), d)]:
            # First oriented difference equals the sum of the other two.
            scale = (1, -1, -1)
            for i, j, k in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
                a, b, c = (triangle[idx] for idx in (i, j, k))
                if a not in graph or b not in graph:
                    continue
                cross = (
                    scale[i]
                    * scale[j]
                    * (magnitude[c] ** 2 - magnitude[a] ** 2 - magnitude[b] ** 2)
                )
                assert abs(cross) > 1.98 * magnitude[a] * magnitude[b]
                graph[a].append((b, np.sign(cross)))
                graph[b].append((a, np.sign(cross)))
    parts = []
    signs = {}
    for p in points:
        if p in signs:
            continue
        signs[p] = 1
        stack = [p]
        piece = np.zeros_like(magnitude)
        while stack:
            v = stack.pop()
            piece[v] = signs[v] * magnitude[v]
            for u, reversal in graph[v]:
                s = signs[v] * reversal
                if u in signs:
                    assert signs[u] == s
                else:
                    signs[u] = s
                    stack.append(u)
        parts.append(piece)
    assert len(parts) <= 2
    if len(parts) < 2:
        return (parts[0] if parts else magnitude), len(parts), 0.0

    def at_first(piece):
        return sum(
            np.roll(e, d, (0, 1))[1, 0] - e[1, 0]
            for e, d in zip(piece, m.AXES, strict=True)
        )

    x, y = map(at_first, parts)
    gap = 4 * abs(x * y)
    assert gap > 0
    relation = np.sign((first_square - x * x - y * y) * x * y)
    assert abs((x + relation * y) ** 2 - first_square) < gap / 1000
    return parts[0] + relation * parts[1], len(parts), gap


@lru_cache(None)
def response(n):
    lam, _, v = m.sector(n)
    return (1 - 3 * v) * (1 - lam / 18) / 36


def correction(signed):
    power = np.sum(abs(np.fft.fft2(signed, norm="ortho")) ** 2, axis=0)
    return np.sum(response(len(power)) * power)


def bounds(blank_subtracted_sum, b, centred):
    norm = np.vdot(b, b).real
    grad = np.sum(differences(b) ** 2)
    cost = centred + blank_subtracted_sum / 72
    return [cost + (norm - grad / 9) / 1728, cost + (norm - 7 * grad / 108) / 1728]


def trial(name, stop):
    start, _, _ = h.sources(name)
    z = np.fft.ifftshift(np.pad(start, (h.P - len(start)) // 2))
    b = np.zeros_like(z)
    history = np.zeros_like(z)
    r = m.radius(h.P)
    previous = running = 0.0
    rows = []
    for n in range(stop + 1):
        # Midpoint change of the local moment, from all previous currents.
        centred = (running + previous) / 2
        # Only these two types of readout enter the clock estimate.
        unsigned, signed = meter(n, differences(history))
        seam = np.sum(unsigned**2)
        local = bounds(seam, b, centred)
        restored, count, gap = reconstruct(unsigned, b[1, 0] ** 2)
        full = correction(signed)
        blind = correction(restored)
        rows.append(
            dict(
                age=n,
                centred=centred,
                clock=seam / 72,
                hand_only=[centred + seam / 72, centred + 25 * seam / (21 * 72)],
                with_local_flux=local,
                signed_correction=full,
                total=centred + full,
                blind=centred + blind,
                components=count,
                square_gap=gap,
                smallest_angle_deficit=(
                    2 * np.sin(abs(signed[unsigned > 0]).min() * h.Q / (2 * h.K)) ** 2
                )
                if count
                else 0.0,
                reversed=centred + correction(-signed),
                wrong_signs=centred + correction(abs(signed)),
            )
        )
        if n == stop:
            break
        y, P, _, flows = m.signals(z, b)
        previous = running
        running += np.sum(differences(r) * np.stack(flows))
        history = history - z * h.H
        z, b = y, P
    return rows


def run():
    results = {name: trial(name, stop) for name, stop in (("one", 6), ("smooth", 2))}
    # Held comparison. Neither measured transport nor entropy sets an angle.
    independent = json.loads((m.HERE / "readings.json").read_text())
    ref = next(x["profiles"] for x in independent if x["period"] == h.P)
    clocks = json.loads((h.HERE / "readings.json").read_text())
    for name, rows in results.items():
        for row, old, hand in zip(
            rows, ref[name]["records"], clocks[name]["ages"], strict=True
        ):
            assert row["age"] == old["age"] == hand["age"]
            np.testing.assert_allclose(
                row["clock"], hand["clock"]["rms_estimate"] / 6, atol=1e-13, rtol=0
            )
            np.testing.assert_allclose(
                row["total"], old["corrected_change"], atol=1e-13, rtol=0
            )
            if row["age"]:
                row.update(disk_estimates=old["estimated_from_disks"])
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    if not __debug__:
        raise RuntimeError("Assertions required")
    result = run()
    if parser.parse_args().verify:
        h.f.verify(result, json.loads((HERE / "readings.json").read_text()))
        print("Verified the unsigned clock bounds and signed current identity.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
