"""Held unsteered material flights on the same two paid recording contacts."""

import argparse
from itertools import product

import numpy as np
from scipy.sparse.linalg import expm_multiply

from model.executable_model import federation
from .. import flight
from ..measure import draw
from .acquire import ARMS, ARRIVALS, HERE, ordinary, publications, store_or_check
from .balls import MASKS


def terminal(h, car, start, end):
    v = np.zeros((4 * car.n, 4), complex)
    for i in range(4):
        v[i * car.n + start, i] = 1
    rows, previous = [], 0
    for t in flight.TIMES:
        if t > previous:
            v = expm_multiply(-1j * (t - previous) * h, v)
        previous = t
        ports = (abs(v) ** 2).sum(axis=1).reshape(4, car.n).sum(axis=0) / 4
        bins = ports.reshape(car.cells, 12).sum(axis=1)
        bins[end // 12] -= ports[end]
        row = np.r_[bins, ports[end]]
        assert min(row) > -3e-12 and abs(sum(row) - 1) < 4e-10
        rows.append(np.maximum(row, 0) / np.maximum(row, 0).sum())
    return np.array(rows)


def run():
    pulse, _ = ordinary.transport.source.native_apparatus()
    seed = 19180373
    rng = np.random.default_rng(seed)
    out = dict(seed=seed, starts=ARRIVALS, times=list(flight.TIMES), panels={})
    for level, kappa in ((0, 8), (1, 8), (0, 7)):
        car = federation(level)
        edges, start, end = flight.layout(car)
        panel = {}
        for q in (1, 2):
            raw = []
            for mask in MASKS:
                active = [e for e, w in zip(edges, mask, strict=True) if w]
                trajectories = []
                first_h = None
                for sector in product(range(2), repeat=len(active)):
                    h = flight.hamiltonian(car, active, q, kappa, sector)
                    if q == 2 and first_h is not None:
                        delta = h - first_h
                        assert delta.nnz == 0 or max(abs(delta.data)) < 3e-12
                        trajectories.append(trajectories[0])
                        continue
                    first_h = h
                    trajectories.append(terminal(h, car, start, end))
                # Tracing the fair sign and coin of each independently sharp write
                # gives equal weights on both reversal sectors and both coins.
                raw.append(trajectories)
            cal = [
                [draw(rng, ARRIVALS, p).tolist() for p in np.mean(sectors, axis=0)]
                for sectors in raw
            ]
            banks = {}
            for arm in ARMS:
                records = []
                for j in range(len(flight.TIMES)):
                    pub = publications(rng, pulse, arm, ARRIVALS)
                    bins = np.zeros(car.cells + 1, dtype=np.int64)
                    for n, sectors in zip(np.sum(pub, axis=0), raw, strict=True):
                        allocation = draw(rng, n, np.ones(len(sectors)) / len(sectors))
                        for nsector, read in zip(allocation, sectors, strict=True):
                            bins += draw(rng, nsector, read[j])
                    assert sum(bins) == ARRIVALS
                    records.append(dict(by_delay=pub, terminal=bins.tolist()))
                banks[arm] = records
            panel[str(q)] = dict(calibration=cal, held=banks)
        out["panels"][f"{car.cells}_price_{kappa}"] = dict(
            contacts=[list(e) for e in edges], launch=start, far_port=end, readers=panel
        )
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    store_or_check(HERE / "passive.json", run(), args.write)
    print(
        "Verified complete held owner histograms on both free ordinary boards and the price control."
    )
