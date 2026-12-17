"""Read the number of matched comparisons from either independent bank of locations."""

from functools import lru_cache

import numpy as np
from scipy.linalg import expm

from ... import records, replay
from ...charge import release as law
from ...passage import route
from . import junction, release

LAST = 90
COPIES = 2**20
# 64 histograms, at most ten binary marginals each.
ERROR = np.sqrt(np.log(2*640/.01)/(2*COPIES))+1e-9


def rates(k, mark, deposited, *, collider):
    """Report homes in seat order, independently of the ordering of words in the sector."""
    j = junction.selection(k)
    stock = dict.fromkeys(range(len(j.homes)), 4)
    stock[0 if mark == 0 else 2*k+1] = mark
    s = law.Sector(j.edges, stock, j.field if deposited else (0,)*len(j.edges))
    order = np.argsort([w.index(mark) for w in s.words])
    if collider:
        gates = tuple(release.gates(s))
    else:
        gates = tuple(expm(-1j*s._generator(layer)) for layer in s.layers)
    v = s.launch()
    result = [abs(v[order])**2]
    for t in range(LAST):
        v = gates[t % len(gates)] @ v
        result.append(abs(v[order])**2)
    return np.array(result)


@lru_cache(maxsize=4)
def calibration(k, mark):
    return np.array([rates(k, mark, f, collider=False) for f in (False, True)])


def decode(k, mark, counts):
    if len(counts) != 3*k+1 or min(counts) < 0 or sum(counts) != COPIES:
        raise ValueError("Incomplete home counts")
    discrepancy = np.abs(calibration(k, mark)-np.array(counts)/COPIES).max(axis=-1)
    return [(bool(f), int(t)) for f, t in np.argwhere(discrepancy <= ERROR)]


def separation(k, mark):
    p = calibration(k, mark)
    distances = abs(p[:, None, :, None, :]-p[None, :, None, :, :]).max(axis=-1)
    return float((distances+np.eye(LAST+1)).min())


def simulate():
    rng = np.random.default_rng(413857)
    banks = []
    for k in (2, 3):
        stop = release.STOPS[k][0]
        dates = [0, 2, 3, {2: 12, 3: 20}[k], stop-1, stop, stop+1, LAST]
        for field in (True, False):
            vacancy, negative = (rates(k, m, field, collider=True) for m in (0, 5))
            for t in dates:
                histograms = []
                for p in (vacancy[t], negative[t]):
                    rounded = np.round(p, 12)
                    histograms.append(rng.multinomial(COPIES, rounded/rounded.sum()).tolist())
                banks.append(dict(length=k, reports=histograms, key=[field, t]))
    rng.shuffle(banks)
    return dict(manifest=route.lens.stream.PIN, collider=replay.VERSION, copies=COPIES, banks=banks)


def audit(data):
    readings = {}
    for bank in data["banks"]:
        k = bank["length"]
        vacancy, negative = bank["reports"]
        a, b = decode(k, 0, vacancy), decode(k, 5, negative)
        field, t = bank["key"]
        assert a == [(False, t), (True, t)]
        assert (field, t) in b and {s for _, s in b} == {t}
        if t in (0, 2, 3):
            assert b == a
        else:
            assert b == [(field, t)]
        readings[k, field, t] = [{s for _, s in dates} for dates in (a, b)]
    assert len(readings) == 32
    # Compare one bank at the intended stop to the other at a neighbouring stop.
    for k, (t, _) in release.STOPS.items():
        for field in (False, True):
            for clock in (0, 1):
                for shift in (-1, 1):
                    assert readings[k, field, t][clock].isdisjoint(
                        readings[k, field, t+shift][1-clock])


if __name__ == "__main__":
    results = simulate()
    audit(results)
    records.save("dimer/exchange/dates.json", results)
    print("Allowance", ERROR)
    for length in (2, 3):
        print(length, [separation(length, label) for label in (0, 5)])
