"""Two freely moving admitted charges on the commissioned 20-cell parity workbench."""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import beta

from ..flux_work.geometry import geometry

HERE = Path(__file__).resolve().parent
STOPS = (0, 8, 32, 128)
SEEDS = (221911, 221929)
STARTS = 16384
# Reserve 240 families for work contrasts and binomial screening intervals.
RADIUS = math.sqrt(math.log(2 * 240 / 0.005) / (2 * STARTS))
STOCK = HERE.parent / "flux_work" / "RECORDS.json"


def calendar(g):
    """Uniform choice of mover and incident gateway; the other mover excludes it."""
    pairs = [(a, b) for a in range(g["n"]) for b in range(g["n"]) if a != b]
    index = {p: i for i, p in enumerate(pairs)}
    dest = np.empty((len(pairs), 6), dtype=int)
    edge = np.zeros_like(dest, dtype=np.uint32)
    for i, pair in enumerate(pairs):
        for mover in (0, 1):
            u = pair[mover]
            for k, v in enumerate(sorted(g["adj"][u])):
                j = 3 * mover + k
                q = list(pair)
                if v != pair[1-mover]:
                    q[mover] = v
                    edge[i, j] = 1 << g["idx"][tuple(sorted((u, v)))]
                dest[i, j] = index[tuple(q)]
    return np.array(pairs), index, dest, edge


def exact(g, pairs, index, dest, edges):
    """Propagate ordinary endpoint probabilities and each bond's signed parity mass."""
    m = g["m"]
    mass = np.zeros(len(pairs))
    signed = np.zeros((len(pairs), m))
    for e, (a, b) in enumerate(g["edges"]):
        for pair in ((a, b), (b, a)):
            i = index[pair]
            mass[i] = 1 / (2*m)
            signed[i] = mass[i]
            signed[i, e] *= -1
    flags = 1 << np.arange(m, dtype=np.uint32)
    out = {}
    for step in range(STOPS[-1] + 1):
        if step in STOPS:
            out[step] = mass.copy(), signed.sum(axis=0)
        if step < STOPS[-1]:
            after = np.zeros_like(mass)
            after_signed = np.zeros_like(signed)
            for j in range(6):
                sign = np.where(edges[:, j, None] == flags, -1., 1.)
                np.add.at(after, dest[:, j], mass / 6)
                np.add.at(after_signed, dest[:, j], sign * signed / 6)
            mass, signed = after, after_signed
    return out


def commissioned_error(cal):
    """99.5% family upper bound per elementary write or full transfer on the code."""
    totals = []
    for station in cal["stations"].values():
        for direction in ("charged_neutral", "neutral_charged", "neutral_neutral"):
            bank = station["writer"]["contacts"][direction]
            for before, row in enumerate(bank["original"]):
                total = sum(row["even_odd_other"])
                target = before if direction == "neutral_neutral" else 1-before
                assert row["even_odd_other"][target] == total
                code_law = bank["even_odd_other_and_sharp_odd_by_input"][before]
                assert code_law[target] == 1 and sum(code_law[:3]) == 1
                totals.append(total)
        for source, target in (("charged_neutral", 1), ("neutral_neutral", 0)):
            row = station["hardware"]["receiver"][source+"/active"]["field_receiver_00_01_10_11"]
            assert row[target] == sum(row)
            totals.append(sum(row))
    return -math.expm1(math.log(0.005 / len(totals)) / min(totals)) + 4e-12


def acquire():
    g = geometry(0)
    pairs, index, dest, edges = calendar(g)
    predicted = exact(g, pairs, index, dest, edges)
    marks = np.array(g["edges"])
    dist_data = [(d, path[-1], g["mask"](path)) for d, path in sorted(g["paths"].items())]
    raw = bytearray()
    summary = {"starts_per_station": STARTS, "seed_by_station": SEEDS, "stops": STOPS,
               "pins_by_distance": {d: [0, pin] for d, pin, _ in dist_data},
               "calibration_sha256": hashlib.sha256(STOCK.read_bytes()).hexdigest(),
               "frequency_radius": RADIUS, "per_operation_error_bound": commissioned_error(json.loads(STOCK.read_bytes())),
               "stations": {}}
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        initial = rng.integers(g["m"], size=STARTS)
        flipped = rng.integers(2, size=STARTS)
        where = np.array([index[tuple(marks[e][::(-1 if rev else 1)])] for e, rev in zip(initial, flipped)])
        field = np.left_shift(np.uint32(1), initial.astype(np.uint32))
        # Separate identically driven specimens at each separation, each with its own
        # initialized field. Distance zero is the source-free background. A second
        # bank keeps the pair present and the writer parked throughout the walk.
        pins = np.array([mask for _, _, mask in dist_data], dtype=np.uint32)
        fields = field[:, None] ^ pins[None, :]
        parked = fields.copy()
        report = {}
        for step in range(STOPS[-1] + 1):
            if step in STOPS:
                mass, signed = predicted[step]
                a, b = pairs[where].T
                # Read all thirty disjoint cold receivers after verified full-pair
                # exchanges. Keep the two resolved mobile sectors and all receiver
                # words per trial so the count-only test can check every divergence.
                receivers = fields.copy()
                payload = np.empty(STARTS, dtype=[("mobile", "u1", 2),
                                                   ("receiver", "<u4", len(pins))])
                payload["mobile"] = pairs[where]
                payload["receiver"] = receivers
                raw.extend(payload.tobytes())
                blank_work = np.fromiter((int(v).bit_count() for v in receivers[:, 0]), int)
                level = {}
                old = None
                for d, pin, path_mask in dist_data:
                    receiver = receivers[:, d]
                    work = np.fromiter((int(v).bit_count() for v in receiver), int)
                    screened = ((a == 0) & (b == pin)) | ((a == pin) & (b == 0))
                    exact_screen = 0 if d == 0 else mass[index[0, pin]] + mass[index[pin, 0]]
                    exact_excess = sum(signed[e] for e in range(g["m"]) if (path_mask >> e) & 1)
                    contrast = float(np.mean(work - blank_work))
                    assert abs(screened.mean() - exact_screen) <= RADIUS
                    assert abs(contrast - exact_excess) <= 2*d*RADIUS + 1e-12
                    count = int(screened.sum())
                    tail = .005 / (2 * 240)
                    screen_ci = [0 if count == 0 else beta.ppf(tail, count, STARTS-count+1),
                                 1 if count == STARTS else beta.ppf(1-tail, count+1, STARTS-count)]
                    parked_excess = np.fromiter((int(x).bit_count()-int(y).bit_count()
                                                 for x,y in zip(parked[:, d], parked[:, 0])), int)
                    row = {"screen_interval": screen_ci, "parked_writer_excess": float(parked_excess.mean()),
                           "no_auxiliary_charge_work": path_mask.bit_count(), "both_pins_screened": int(screened.sum()), "exact_screen_probability": exact_screen,
                           "screened_with_receiver_still_positive": int(np.sum(screened & (work > 0))),
                           "full_work_mean": float(work.mean()), "paired_excess": contrast,
                           "exact_excess": exact_excess}
                    if old is not None:
                        # The two shortest routes need not be nested.
                        width = 2 * (path_mask ^ old[0]).bit_count()
                        row.update(marginal=contrast-old[1], marginal_halfwidth=width*RADIUS)
                    level[d] = row
                    old = (path_mask, contrast)
                report[step] = level
            if step < STOPS[-1]:
                choice = rng.integers(6, size=STARTS)
                fields ^= edges[where, choice, None]
                where = dest[where, choice]
        summary["stations"][seed] = report
    return summary, gzip.compress(bytes(raw), compresslevel=9, mtime=0)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result, raw = acquire()
    for name, data in (("records.bin.gz", raw), ("results.json", (json.dumps(result, indent=2) + "\n").encode())):
        target = HERE / name
        if args.write:
            target.write_bytes(data)
        elif target.read_bytes() != data:
            raise SystemExit(f"Replay mismatch in {name}")


if __name__ == "__main__":
    main()
