"""Map ordinary insertion frequencies at every accessible port and release localized probes."""

import argparse
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.contrast_memory_spherical_v1 import law
from model.executable_model import federation
from ....acquire import ordinary, store_or_check
from ...measure import CLOCK, clocks, counts
from .. import apparatus, positions
from ..measure import N, enroll

HERE = Path(__file__).resolve().parent
SEED = 69134021
FLIGHT_SEED = 69134103
SETTINGS = ("blank", "ordinary", "linked/dense", "linked/sparse")


@lru_cache(maxsize=2)
def private_receiver(k):
    """Prepare an actual zero-contrast memory, then read its complete energy register."""
    _, contrast = law.local_term_parts()
    tick = expm(-2j * np.pi * k * contrast / 64)
    basis = np.eye(99)
    source = law.echo() @ basis[:, law.SRC.index((0, 0))]
    head = source.reshape(11, 9)[:, 0]
    np.testing.assert_allclose(source, np.kron(head, basis[0, :9]), atol=2e-14)
    np.testing.assert_allclose(law.echo() @ source, basis[:, 0], atol=2e-14)
    distributions = {}
    for quiet in (False, True):
        for q in range(3):
            i = law.SRC.index((q, 0))
            initial = np.kron(head, np.eye(9)[i]) if quiet else basis[:, i]
            wave = [initial]
            for _ in range(63):
                wave.append(tick @ wave[-1])
            prob = (abs(np.fft.ifft(wave, axis=0)) ** 2).sum(axis=1)
            line = 0 if quiet else k * q * q
            np.testing.assert_allclose(prob, np.eye(64)[line], atol=2e-13)
            distributions[quiet, q] = prob
    return distributions


def joint_law(pulse, setting):
    """Use the native pointer transition at each enrolled delay and read appointment."""
    if setting in ("blank", "ordinary"):
        return {(0, 0): 1.0} if setting == "blank" else {(0, -1): 0.5, (0, 1): 0.5}
    totals = np.zeros((2, 2))
    for delay in range(1, 10):
        weight = 2 ** -min(delay, 8)
        for old in (0, 1):
            p = float(old)
            steps = [1] * delay if setting == "linked/dense" else [delay]
            for step in steps:
                p = (1 - p) * pulse[step, 1, 0] + p * pulse[step, 1, 1]
            initial = pulse[1, 1, 0] if old else 1 - pulse[1, 1, 0]
            totals[1 - old] += weight * initial * np.array([1 - p, p])
    sign = pulse[1, 1, 0]
    return {
        (a, t): totals[a, int(t != 0)] * ({-1: 1 - sign, 0: 1, 1: sign}[t])
        for a in (0, 1)
        for t in (-1, 0, 1)
    }


def frequencies(rng, pulse, car, k):
    x, w, _ = apparatus.ports(car)
    spectra, _ = apparatus.instruments(k)
    reference = private_receiver(k)
    laws = {setting: joint_law(pulse, setting) for setting in SETTINGS}

    @lru_cache(maxsize=None)
    def forecast(degree, writes_here, next_to_stock, quiet, q, setting):
        # At most one physical contact leads to w. Only x can see its memory.
        prob = (6 - degree) * reference[quiet, q].copy()
        prob += (degree - int(next_to_stock)) * spectra[0, q, 1]
        if next_to_stock:
            for (bit, stock), prob_source in laws[setting].items():
                prob += prob_source * spectra[int(writes_here) * bit, q, 1 + stock]
        return prob / 6

    record = {}
    for quiet in (False, True):
        settings = {}
        for setting in SETTINGS:
            rows = []
            for p in range(car.n):
                if p == w:
                    continue
                trials = []
                for q in range(3):
                    probs = forecast(
                        int(car.degree[p]),
                        p == x,
                        w in car.neighbours[p],
                        quiet,
                        q,
                        setting,
                    )
                    hist = counts(rng, N, probs)
                    trials.append({str(i): int(v) for i, v in enumerate(hist) if v})
                rows.append(trials)
            settings[setting] = rows
        record["quiet" if quiet else "blank"] = settings
    sources = {}
    for setting in SETTINGS:
        delays, stock = enroll(rng, pulse, setting)
        sources[setting] = dict(delays=delays, stock=stock.tolist())
    return dict(
        ports=car.n,
        edge=[x, w],
        seams=[list(e) for e in car.seams],
        sources=sources,
        readings=record,
    )


def run():
    rng = np.random.default_rng(SEED)
    pulse, _ = ordinary.transport.source.native_apparatus()
    times = [2 * np.pi * j / 64 for j in range(64)]
    boards = {}
    for level, k in ((0, 8), (1, 8), (0, 7)):
        car = federation(level)
        boards[f"{car.cells}_{k}"] = frequencies(rng, pulse, car, k)
    return dict(
        seed=SEED,
        starts=N,
        clock_starts=CLOCK,
        times=times,
        clocks=clocks(times, rng),
        boards=boards,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bank", choices=("clocks", "flights"))
    parser.add_argument("--write", action="store_true")
    opts = parser.parse_args()
    if opts.bank == "flights":
        bank = positions.run(quiet_private=True, seed=FLIGHT_SEED)
        bank.update(seed=FLIGHT_SEED, private_preparation="native zero-contrast writes")
    else:
        bank = run()
    store_or_check(HERE / (opts.bank + ".json"), bank, opts.write)
    print(f"Verified exterior {opts.bank} on both boards and the changed material law.")
