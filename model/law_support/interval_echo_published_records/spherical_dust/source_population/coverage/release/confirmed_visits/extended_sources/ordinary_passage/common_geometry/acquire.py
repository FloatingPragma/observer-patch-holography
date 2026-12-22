"""Retained ordinary publication, crossing, transit and regional survey records."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.executable_model import federation
from .....ordinary_probes import measure as ordinary
from .. import flight
from ..contacts import instruments
from ..measure import draw
from . import balls, readers

HERE = Path(__file__).resolve().parent
SOURCE = 2**38
ARRIVALS = 2**32
CLOCK = 2**48
SCOUT = 2**12
ARMS = ("dense", "sparse")


def binomial(rng, n, p):
    # Fix the sampling grid for identical integer receipts across numeric libraries.
    p = np.rint(np.clip(p, 0, 1) * 2**40) / 2**40
    return rng.binomial(n, p)


def publications(rng, pulse, arm, starts):
    """Count actual delay and pointer branches. Dense reads after each intermediate tick."""
    remaining = starts
    rows = []
    for delay in range(1, 10):
        group = binomial(rng, remaining, 0.5) if delay < 9 else remaining
        remaining -= group
        ones = binomial(rng, group, pulse[1, 1, 0])
        words = np.zeros((2, 2), dtype=np.int64)
        for old, n in enumerate((group - ones, ones)):
            population = [0, 0]
            population[old] = n
            for step in [1] * delay if arm == "dense" else [delay]:
                arrived = sum(
                    binomial(rng, size, pulse[step, 1, x])
                    for x, size in enumerate(population)
                )
                population = [n - arrived, arrived]
            words[1 - old] = population
        rows.append(words.ravel().tolist())
    assert remaining == 0 and np.sum(rows) == starts
    return rows


def clock_bank(rng, times):
    h = ordinary.law.seam_term(8)[np.ix_([1, 3], [1, 3])]
    bank = []
    for t in times:
        wave = ordinary.expm(-1j * t * h)[:, 0]
        z, y = 2 * abs(wave[0]) ** 2 - 1, 2 * (wave[0].conj() * wave[1]).imag
        bank.append([int(binomial(rng, CLOCK, (1 + x) / 2)) for x in (z, y)])
    return bank


def tomography(rng, pulse, q, table):
    read = table.mean(axis=1) if q == 1 else table[[readers.TICKS // 2]].mean(axis=1)
    # A complete outcome is (clock appointment, terminal crossing bit).
    columns = [np.stack((1 - v, v), axis=1).ravel() / len(read) for v in read.T]
    result = {}
    for arm in ARMS:
        pub = publications(rng, pulse, arm, SOURCE)
        counts = sum(
            draw(rng, n, np.kron(columns[i], columns[j]))
            for n, (i, j) in zip(np.sum(pub, axis=0), balls.MASKS, strict=True)
        )
        result[arm] = dict(starts=SOURCE, by_delay=pub, paired_terminal=counts.tolist())
    return result


def route(rng, pulse, tables):
    """Each pulse touches fresh head material. A failed earlier crossing stays behind."""
    out = {}
    for q in (1, 2):
        single = tables[q][readers.TICKS // 2]
        # Source signs and native coins are fair. Both oriented link calibrations are retained.
        calibration = [[int(binomial(rng, ARRIVALS, p)) for p in row] for row in single]
        acts = {}
        for arm in ARMS:
            pub = publications(rng, pulse, arm, ARRIVALS)
            bins = np.zeros(4, dtype=np.int64)
            for n, (left, right) in zip(np.sum(pub, axis=0), balls.MASKS, strict=True):
                at = n
                for pos, p in enumerate(
                    (single[0, left], single[0, 0], single[1, right])
                ):
                    passed = binomial(rng, at, p)
                    bins[pos] += at - passed
                    at = passed
                bins[3] += at
            assert sum(bins) == ARRIVALS
            acts[arm] = dict(by_delay=pub, terminal_ports=bins.tolist())
        out[str(q)] = dict(local_calibrations=calibration, banks=acts)
    return out


def survey_readers(level, rng, tables):
    car = federation(level)
    sites, _, _ = flight.layout(car)
    seam_order = [tuple(sorted(e)) for e in car.seams]
    jleft, jright = (seam_order.index(tuple(sorted(e))) for e in sites)
    scores = -4 * np.cos(2 * np.pi * np.arange(readers.TICKS) / readers.TICKS)
    receipts, observed = [], []
    for mask in balls.MASKS:
        written = np.zeros(len(car.seams), dtype=int)
        written[[jleft, jright]] = mask
        single = binomial(rng, SCOUT, tables[1].mean(axis=1)[:, written])
        double = binomial(
            rng,
            readers.TICKS * SCOUT,
            tables[2][readers.TICKS // 2].mean(axis=0)[written],
        )
        s = scores @ single / (readers.TICKS * SCOUT)
        d = double / (readers.TICKS * SCOUT)
        opened = s > 0.5
        np.testing.assert_array_equal(opened, d > 0.5)
        np.testing.assert_array_equal(opened, written == 0)
        observed.append(np.array(car.seams)[opened])
        raw = np.r_[single.ravel(), double].astype("<i8").tobytes()
        receipts.append(
            dict(
                mask=list(mask),
                links=len(opened),
                open_count=int(sum(opened)),
                single_min_threshold_margin=round(float(np.min(abs(s - 0.5))), 8),
                double_min_threshold_margin=round(float(np.min(abs(d - 0.5))), 8),
                count_sha256=sha256(raw).hexdigest(),
            )
        )
    return receipts, observed


def run():
    rng = np.random.default_rng(19042891)
    pulse, _ = ordinary.transport.source.native_apparatus()
    records = dict(
        seed=19042891,
        source_starts=SOURCE,
        arrival_starts=ARRIVALS,
        clock_starts=CLOCK,
        scout_starts_per_single_tick=SCOUT,
        source={arm: publications(rng, pulse, arm, SOURCE) for arm in ARMS},
        clock=clock_bank(rng, 2 * np.pi * np.arange(readers.TICKS) / readers.TICKS),
        flight_clock=clock_bank(rng, flight.TIMES),
        price={},
        boards={},
    )
    for kappa in (8, 7):
        effect = readers.projection_certificate(kappa)
        tables = readers.crossing(kappa)
        # A separate evacuated-contact energy clock reads the native mark installed by each bit.
        _, _, _, ordinary_energy, _ = instruments(kappa)
        spectrum = {
            key: draw(rng, ARRIVALS, ordinary_energy[i]).tolist()
            for key, i in (("blank", 0), ("write", 3))
        }
        records["price"][str(kappa)] = dict(
            effect=effect,
            parked_clock=spectrum,
            tomography={str(q): tomography(rng, pulse, q, tables[q]) for q in (1, 2)},
            route=route(rng, pulse, tables),
        )
    for level in (0, 1):
        receipts, observed = survey_readers(level, rng, readers.crossing(8))
        records["boards"][str(level)] = dict(
            scouts=receipts, survey=balls.survey(level, observed)
        )
    return records


def store_or_check(path, data, write):
    raw = json.dumps(data, separators=(",", ":"), allow_nan=False) + "\n"
    if write:
        path.write_text(raw)
    elif raw != path.read_text():
        raise ValueError(f"Replay disagrees with {path.name}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    store_or_check(HERE / "records.json", run(), args.write)
    print(
        "Verified two ordinary aperture readers, complete source and transit banks, and both area surveys."
    )
