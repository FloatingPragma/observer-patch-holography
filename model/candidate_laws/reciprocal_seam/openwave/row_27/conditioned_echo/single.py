"""Independent first returns using only one electric pickup at either end."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import json
import numpy as np

from ....electric import swap_term
from ...row_26.operational_coarea.consensus_code import instrument as op, optics
from .bench import Bench, UNIT, TRIGGER
from .clocks import Clocks, MAX_BANKS, SEED
from .routes import Chart, HERE, PEERS, CENTER, require
from .measure import ARCHIVE


def exact(chart, src, target, launch):
    """Direct rational E,B update on the independent wiring reconstruction."""
    ch = chart.chart
    e = (
        ch.circuit({chart.ids[launch]: 1})
        if launch
        else [Q(int(i == src)) for i in ch.seams]
    )
    b = [Q(0)] * ch.faces
    readings = []
    for _ in range(7):
        val = ch.reading(e, *target)
        readings.append(str(val))
        if val:
            return readings
        b = [
            z - sum(e[i] * s for i, s in row.items()) / (3 * ch.areas[j])
            for j, (row, z) in enumerate(zip(ch.curl, b, strict=True))
        ]
        e = [u + v / 3 for u, v in zip(e, ch.circuit(dict(enumerate(b))), strict=True)]
    raise ValueError("No electric contact")


def electric(bench, c, clock, material, reverse):
    chart = bench.c
    idx = {optics.edge(chart, i): i for i in range(chart.S)}
    if material:
        pairs = ((42, 43), (74, 75))
        timers = ((42, 60), (74, 33))
        launch = (None, None)
    else:
        pairs = ((41, 43), (74, 75))
        timers = ((43, 42), (74, 33))
        launch = (22, 16)
    if reverse:
        pairs = pairs[::-1]
        launch = launch[::-1]
        timers = timers[::-1]
    for pair in pairs + timers:
        require(pair in idx or pair[::-1] in idx, "Unenrolled contact")
    expected = [exact(c, pairs[j], pairs[1 - j], launch[j]) for j in range(2)]
    sources = bench.E.copy()
    D = np.zeros((chart.owners, chart.S))
    D[chart.seam_a, np.arange(chart.S)] = 1
    D[chart.seam_b, np.arange(chart.S)] = -1
    if material:
        # Both upper ends receive +1/3 color singles. A further color and
        # a charge −1 lower weak single keep the total charge zero.
        shifts = np.zeros(chart.owners)
        shifts[[43, 75, 30]] = 1
        shifts[31] = -3
        require(
            np.max(abs((D @ sources)[[42, 43, 74, 75, 60, 33, 30, 31]])) < 1e-10,
            "Occupied clock or compensator",
        )
        g = D[1:]
        sources += (g.T @ np.linalg.solve(g @ g.T, shifts[1:]))[:, None]
    m = sources.shape[1]
    E = np.tile(sources, (1, 5))
    B = np.zeros((chart.F, 5 * m))
    initial = D @ E
    seen = []
    send = None

    def drive(j, copy, turn):
        if material:
            # Swapping the two stocks first puts a color on the lower
            # address. Swapping back one booking later restores both.
            i = idx[pairs[j]]
            labels = (1, 0) if turn else (0, 1)
            pulse = swap_term(*labels, Q(5, 11))
            amplitude = pulse.flux - Q(5, 11)
            require(
                (pulse.left, pulse.right) == labels[::-1] and amplitude == 1 - 2 * turn,
                "Wrong exchange impulse",
            )
            E[i, copy * m :] += int(amplitude)
        else:
            E[:, copy * m :] += (1 - 2 * turn) * bench.launch[launch[j]][:, None]

    def read(j, copy):
        i = idx[pairs[1 - j]]
        counts = (
            np.rint(E[i, (copy - 1) * m : (copy + 1) * m] * UNIT)
            .reshape(2, m)
            .astype(np.int64)
        )
        delta = counts[1] - counts[0]
        require(np.ptp(delta) <= 2, "Background-dependent directed reading")
        return int(delta[0]), counts[:, 0].tolist()

    for t in range(15):
        if t <= 1:
            drive(0, 1 + t, t)
        if send is not None and t - send in (0, 1):
            drive(1, 3 + t - send, t - send)
        bench.step.step(E, B)
        n = t + 1
        j = len(seen) // 2
        turn = len(seen) % 2
        v, counts = read(j, len(seen) + 1)
        if abs(v) > TRIGGER:
            require(
                n == (0 if not j else send) + len(expected[j]) - 1 + turn,
                "Wrong single-contact time",
            )
            require(
                abs(v - (1 - 2 * turn) * Q(expected[j][-1]) * UNIT) <= 1,
                "Wrong signed pulse",
            )
            seen.append(dict(appointment=n, counts=counts))
            if len(seen) == 2:
                send = n
            if len(seen) == 4:
                break
    require(len(seen) == 4, "Unconfirmed mark")
    # Both charged marks have been reversed on the complete paired trial.
    np.testing.assert_allclose((D @ E)[:, -m:], initial[:, -m:], atol=5e-11, rtol=0)
    start = int(material)
    return dict(
        pickups=pairs,
        home_clock=timers[0],
        first_series=expected,
        marks=seen,
        start_after_inverse=bool(start),
        elapsed=clock.read(start, n),
    )


def run(archive=None):
    w, _ = op.release(1, CENTER, archive)
    build, step, digests = optics.collider()
    clock = Clocks()
    panels = []
    for k, x in enumerate(PEERS):
        trial = op.enroll(w, CENTER, x)
        c = Chart(trial)
        bench = Bench(trial, k, build, step)
        panels.append(
            dict(
                closed=x,
                rings=[electric(bench, c, clock, False, r) for r in (False, True)],
                transfers=[electric(bench, c, clock, True, r) for r in (False, True)],
            )
        )
    return dict(
        sha256_main=sha256((HERE / "measurements.json").read_bytes()).hexdigest(),
        journal_sha256=op.JOURNALS[1],
        manifest_sha256=op.run.MANIFESTS[1],
        collider_sha256=digests,
        clock_seed=SEED,
        clock_budget=MAX_BANKS,
        clock_banks=clock.banks,
        panels=panels,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    cli.add_argument("--archive", nargs="?", const=ARCHIVE, type=Path)
    args = cli.parse_args()
    data = json.dumps(run(args.archive), indent=1, allow_nan=False) + "\n"
    if args.verify:
        require(data == (HERE / "single.json").read_text(), "Changed local results")
        print(
            "Verified reciprocal electric contacts with loop launches and two local exchange pulses."
        )
    else:
        print(data, end="")
