"""Acquire two observer currents, deposited material, recovery and ordinary work."""

import argparse
from pathlib import Path

import numpy as np

from model.executable_model import federation
from ...acquire import binomial, ordinary, publications, store_or_check
from ..measure import CLOCK, clocks, counts
from . import apparatus, flight

HERE = Path(__file__).resolve().parent
N = 2**46
SEED = 3897416
SETTINGS = tuple(
    f"{wire}/{arm}"
    for wire in ("linked", "inverted", "independent")
    for arm in ("sparse", "dense")
) + ("blank", "ordinary", "ordinary+", "ordinary-")


def enroll(rng, pulse, setting):
    totals = np.zeros((4, 3), dtype=np.int64)
    delays = []
    if "/" in setting:
        wire, arm = setting.split("/")
        delays = publications(rng, pulse, arm, N)
        words = np.sum(delays, axis=0)
        for word, n in enumerate(words):
            right = word % 2
            if wire == "independent":
                delivered = binomial(rng, n, pulse[1, 1, 0])
            else:
                delivered = n if right == int(wire == "linked") else 0
            plus = binomial(rng, delivered, pulse[1, 1, 0])
            totals[word] = [delivered - plus, n - delivered, plus]
    elif setting == "blank":
        totals[0, 1] = N
    else:
        plus = {"ordinary+": N, "ordinary-": 0}.get(setting)
        if plus is None:
            plus = binomial(rng, N, pulse[1, 1, 0])
        totals[0] = [N - plus, 0, plus]
    assert totals.sum() == N
    return delays, totals


def current_bank(rng, pulse, car, y, probe, k):
    curves = {
        (bit, t): flight.terminal(car, y, probe, t, k, bit)
        for bit in (0, 1)
        for t in (-1, 0, 1)
    }
    banks = {}
    for setting in SETTINGS:
        frames = []
        for j in range(len(flight.TIMES)):
            phases = []
            for phase in range(2):
                _, totals = enroll(rng, pulse, setting)
                hist = np.zeros((4, 3, 3), dtype=np.int64)
                for word, col in np.argwhere(totals):
                    hist[word, col] = counts(
                        rng, totals[word, col], curves[word // 2, col - 1][j, phase]
                    )
                assert hist.sum() == N
                phases.append(hist.tolist())
            frames.append(phases)
        banks[setting] = frames
    return banks


def source_bank(rng, pulse, k, degree):
    spectra, recover = apparatus.instruments(k)
    bank = {}
    for setting in SETTINGS:
        delays, totals = enroll(rng, pulse, setting)
        returns = np.zeros((4, 3), dtype=np.int64)
        energy = np.zeros(64, dtype=np.int64)
        for word, col in np.argwhere(totals):
            n = totals[word, col]
            bit = word // 2
            returns[word, col] = binomial(rng, n, recover[bit, 1, col])
            # Fresh uniform addresses across every contact incident to the
            # delivered port. It has six actual neighbours and zero private cost.
            prob = (spectra[bit, 1, col] + (degree - 1) * spectra[0, 1, col]) / degree
            energy += counts(rng, n, prob)
        bank[setting] = dict(
            by_delay=delays,
            source_and_stock=totals.tolist(),
            recovered=returns.tolist(),
            energy={str(i): int(v) for i, v in enumerate(energy) if v},
        )
    return bank


def insertion_clocks(rng, k):
    spectra, _ = apparatus.instruments(k)
    result = {}
    for bit in (0, 1):
        for sign in (-1, 0, 1):
            for stock in (-1, 0, 1):
                hist = counts(rng, N, spectra[bit, 1 + sign, 1 + stock])
                result[f"{bit}/{sign}/{stock}"] = {
                    str(i): int(v) for i, v in enumerate(hist) if v
                }
    return result


def whole_board(rng, pulse, car, k):
    """Census all material ports and weigh a uniform complementary active contact on fresh copies."""
    spectra, _ = apparatus.instruments(k)
    x, w, _ = apparatus.ports(car)
    route = apparatus.delivery_route(car)
    # A native writer leaves (1,1) before any stock is sent.
    from model.candidate_laws.contrast_memory_spherical_v1 import law

    for p in ((2, 0), (0, 2)):
        out = law.echo()[:, law.SRC.index(p)].reshape(11, 9)
        assert np.sum(abs(out[:, law.SRC.index((1, 1))]) ** 2) > 1 - 1e-13
    words = {}
    for t in (-1, 0, 1):
        ports = np.ones(car.n, dtype=int)
        ports[route[0]] += t
        for a, b in zip(route[:-1], route[1:], strict=True):
            ports[a], ports[b] = ports[b], ports[a]
        words[t] = ports
    others = [e for e in car.seams if w not in e]
    result = {}
    for setting in ("linked/dense", "linked/sparse"):
        _, totals = enroll(rng, pulse, setting)
        positions = {}
        complement = np.zeros(64, dtype=np.int64)
        for col, n in enumerate(totals.sum(axis=0)):
            loads = words[col - 1]
            named = (
                ",".join(f"{i}={loads[i]}" for i in np.flatnonzero(loads != 1))
                or "uniform"
            )
            positions[named] = int(n)
            assert loads[x] == 1
            assert all(loads[a] == loads[b] == 1 for a, b in others)
            complement += counts(rng, n, spectra[0, 1, 1])
        result[setting] = dict(
            port_words=positions,
            complementary_energy={
                str(i): int(v) for i, v in enumerate(complement) if v
            },
        )
    return dict(
        active_contacts=len(car.seams), complement_contacts=len(others), reads=result
    )


def run():
    rng = np.random.default_rng(SEED)
    pulse, _ = ordinary.transport.source.native_apparatus()
    data = dict(
        seed=SEED,
        starts=N,
        clock_starts=CLOCK,
        times=flight.TIMES,
        clocks=clocks(flight.TIMES, rng),
        columns=apparatus.verify_columns(),
        boards={},
    )
    for level, k in ((0, 8), (1, 8), (0, 7)):
        car = federation(level)
        x, w, ys = apparatus.ports(car)
        assert car.degree[w] == 6 and car.degree[x] == 5
        banks = {
            name: {
                str(probe): current_bank(rng, pulse, car, y, probe, k)
                for probe in (-1, 1)
            }
            for name, y in ys.items()
        }
        data["boards"][f"{car.cells}_{k}"] = dict(
            ports=car.n,
            x=x,
            stock=w,
            receivers=ys,
            degrees=[int(car.degree[i]) for i in (x, w, *ys.values())],
            delivery_route=apparatus.delivery_route(car),
            insertions=insertion_clocks(rng, k),
            source=source_bank(rng, pulse, k, 6),
            current=banks,
        )
    for level, k in ((0, 8), (1, 8), (0, 7)):
        car = federation(level)
        data["boards"][f"{car.cells}_{k}"]["census"] = whole_board(rng, pulse, car, k)
    data["spectral_times"] = [2 * np.pi * j / 64 for j in range(64)]
    data["spectral_clock"] = clocks(data["spectral_times"], rng)
    return data


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    store_or_check(HERE / "records.json", run(), args.write)
    print(
        "Verified every enrollment, ordinary source and freely released signed probe on both boards."
    )
