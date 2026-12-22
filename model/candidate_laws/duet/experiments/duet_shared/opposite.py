"""Clock distribution through the opposite home and back, without travel units."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
import json
from pathlib import Path

import numpy as np
from scipy.signal import fftconvolve
from scipy.special import betainc
from scipy.stats import nbinom

from . import echo, echo_clocks, flight, ranging, range_test


def geometric_means():
    """Transient shells from the departure end of each leg.

    Outbound a first step leaves the origin for free. Each failed return
    to it re-enters shell 1 without charging any face answers at home.
    Inbound count every visit before reaching home.
    """
    t = (
        np.array(
            [
                [0, 3, 0, 0, 0],
                [1, 0, 2, 0, 0],
                [0, 1, 1, 1, 0],
                [0, 0, 1, 1, 1],
                [0, 0, 0, 2, 0],
            ]
        )
        / 3
    )
    away = t[1:, 1:].copy()
    away[0, 0] = t[1, 0]
    eigenvalues = np.concatenate([np.linalg.eigvals(matrix) for matrix in (away, t)])
    assert np.isrealobj(eigenvalues) and np.max(np.abs(eigenvalues)) < 1
    return echo_clocks.FACE / (1 - eigenvalues)


def lower_tail(n, marks):
    """Finite convolution through the observed sum. No cyclic wraparound."""
    pmf = np.ones(1)
    for mean in geometric_means():
        part = nbinom.pmf(np.arange(marks + 1), n, 1 / (1 + mean))
        pmf = fftconvolve(pmf, part)[: marks + 1]
    return float(pmf.sum())


def away_lengths(links, a, b):
    """Independent enumeration on homes, keeping the two legs apart."""
    step = np.zeros((20, 20))
    for h, adj in enumerate(links):
        step[h, list(adj)] = 1 / len(adj)
    outbound = step[a].copy()
    assert a != b and not outbound[b]
    back = np.zeros(20)
    weights = [0.0]
    for _ in range(4096):
        outbound = outbound @ step
        back = back @ step
        weights.append(back[a])
        back[a] = 0
        back[b] += outbound[b]
        outbound[b] = 0
        retry = outbound[a]
        outbound[a] = 0
        outbound += retry * step[a]
        if outbound.sum() + back.sum() < 1.0e-16:
            break
    else:
        raise ArithmeticError("Visit tail unresolved")
    return np.array(weights)


def mixed_tail(weights, n, marks):
    """Convolve the distribution of visit counts, then condition on the sum."""
    total = np.ones(1)
    power = weights
    while n:
        if n % 2:
            total = fftconvolve(total, power)
        n //= 2
        if n:
            power = fftconvolve(power, power)
    assert abs(total.sum() - 1) < 1e-10
    k = np.arange(1, len(total))
    return float(total[1:] @ betainc(k, marks + 1, 1 / (1 + echo_clocks.FACE)))


def scan(rows, a, b):
    """Audit the sender's paused count directly, without publication order."""
    launched = met = False
    holding = True
    faces = visits = 0
    for kind, _, choice, homes, bits, _, _, _, outcome in rows:
        if kind == "face" and a in homes and not holding:
            faces += bits[homes.index(a)]
        if outcome != "transferred":
            continue
        payer, receiver = homes[choice], homes[1 - choice]
        assert holding == (payer == a)
        if not launched:
            assert payer == a
            launched = True
        visits += int(payer != a)
        met |= receiver == b
        holding = receiver == a
        if met and holding:
            return faces, visits
    raise ValueError("Missing opposite return")


def panel(directory, runs, links, forecast):
    measurements = []
    for r in runs:
        a = r["origin"]
        b = forecast["shell"][a].index(5)
        rows = echo.packet(directory, r)
        observed = scan(rows, a, b)
        reports, _ = echo.observed(rows)
        assert observed[0] == range_test.via(reports, a)[b][0]
        measurements.append(observed)
    n = len(runs)
    marks, visits = np.array(measurements).T
    k = int(marks.sum())
    mu = geometric_means()
    prob = lower_tail(n, k)
    weights = away_lengths(links, 0, forecast["shell"][0].index(5))
    check = mixed_tail(weights, n, k)
    assert abs(prob - check) < 1.0e-9
    return dict(
        n=n,
        total=k,
        mean=float(marks.mean()),
        se=float(marks.std(ddof=1) / np.sqrt(n)),
        theory=float(mu.sum()),
        theory_se=float(np.sqrt(mu @ (1 + mu) / n)),
        visits=int(visits.sum()),
        expected_visits=n * 66.5,
        face_z=float(
            (k - echo_clocks.FACE * visits.sum())
            / np.sqrt(echo_clocks.FACE * (1 + echo_clocks.FACE) * visits.sum())
        ),
        lower=prob,
        check=check,
        upper=1 - lower_tail(n, k - 1),
    )


def cases():
    for s in range(261020000, 261020128):
        yield ranging.duet.NAME, (0, 13)[s % 2], s


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("action", choices=("run", "verify", "score"))
    args = parser.parse_args()
    base = args.directory
    original = base / "ranges"
    folder = base / "replicate"
    spec = json.loads((original / "manifest.json").read_bytes())
    name = ranging.duet.NAME
    if args.action == "run":
        (folder / name).mkdir(parents=True)
        with ProcessPoolExecutor(max_workers=4) as pool:
            runs = list(pool.map(ranging.release, ((folder, c) for c in cases())))
        data = dict(pins=spec["pins"], runs=runs, numpy=np.__version__)
        (folder / "manifest.json").write_bytes(flight.encode(data))
    else:
        runs = json.loads((folder / "manifest.json").read_bytes())["runs"]
        assert [(r["law"], r["origin"], r["seed"]) for r in runs] == list(cases())
        assert all(r["arm"] == "cover" for r in runs)
        if args.action == "verify":
            with ProcessPoolExecutor(max_workers=4) as pool:
                print(
                    sum(pool.map(partial(echo.replay, folder), runs)),
                    "repeat contacts checked",
                )
        else:
            links = json.loads((base / "native" / "direct.json").read_bytes())[name][
                "links"
            ]
            forecast = json.loads((original / "ranges.json").read_bytes())[name]
            prior = [r for r in spec["runs"] if r["law"] == name]
            print(
                json.dumps(
                    dict(
                        original=panel(original, prior, links, forecast),
                        repeat=panel(folder, runs, links, forecast),
                        ranges=range_test.analysis(folder, runs, forecast),
                    )
                )
            )
