"""Compare two electrical apertures at each of five Level 202 stations."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np

from . import aperture_clock as a
from . import fork_light as f

OUT = Path(__file__).with_suffix(".json")
STATIONS = (
    (1549354419, (3, 10, 1)),
    (1549354399, (1, 3, 10)),
    (1549365869, (1, 10, 3)),
    (1549365881, (3, 10, 1)),
    (1549365839, (0, 8, 2)),
)
PAIRS = tuple(combinations(range(5), 2))


def chart(read):
    """All 15 incident faces and their neighbours. Exact legs through write four."""
    darts = [(x, p) for x, ports in STATIONS for p in ports]
    owner, regions = {}, []

    def back(d):
        x, p = d
        return read(x)[p][0], f.OTHER[p]

    def close(d):
        if d not in owner:
            w = f.cells(read, d)
            assert not (owner.keys() & w)
            owner.update(dict.fromkeys(w, len(regions)))
            regions.append(w)

    for d in darts:
        assert read(d[0])[d[1]][1]
        close(d)
    assert len(regions) == 15
    for d in sorted(owner):
        close(back(d))
    n = len(regions)
    lap = np.zeros((n, n), dtype=int)
    for d, i in owner.items():
        j = owner.get(back(d))
        if i != j:
            assert read(d[0])[d[1]][1]
            lap[i, i] += 1
            if j is not None:
                lap[i, j] -= 1
    assert np.array_equal(lap, lap.T)
    basis = np.eye(n, dtype=int)
    bank = np.array([basis[owner[d]] - basis[owner[back(d)]] for d in darts])
    assert not bank.reshape(5, 3, n).sum(axis=1).any()
    return bank, np.array([Q(1, 3 * (len(w) // 6)) for w in regions]), lap


def fronts(bank, d, lap):
    last = np.zeros_like(bank)
    now = bank * d
    result = []
    for _ in range(4):
        result.append(now @ bank.T)
        last, now = now, 2 * now - last - (now @ lap) * d / 3
    return np.array(result)


def report(mounted=False):
    prior = json.loads(f.OUT.read_bytes())
    known = prior["ports"] | json.loads(a.OUT.read_bytes())["extra_ports"]
    read = (
        f.mounted()
        if mounted
        else f.cached(known | json.loads(OUT.read_bytes())["extra_ports"])
    )
    extra = {}

    def track(x):
        deck = read(x)
        keys = f.PORTS[:3] if 3 in deck else f.PORTS[3:]
        assert set(deck) == set(keys)
        row = [keys[0]] + [deck[p][0] * (1 if deck[p][1] else -1) for p in keys]
        if str(x) in known:
            assert known[str(x)] == row
        else:
            extra[str(x)] = row
        return deck

    taps = fronts(*chart(track))
    assert np.array_equal(taps, taps.transpose(0, 2, 1))
    legs = {}
    odd, even = [], []
    for i, j in PAIRS:
        sub = taps[:, 3 * i : 3 * i + 3, 3 * j : 3 * j + 3]
        start = next(t for t, row in enumerate(sub, 1) if row.any())
        block = sub[start - 1, :2, :2]
        assert block.all()
        for u, v in product(range(2), repeat=2):
            z = block[u, v] ** 2
            odd.append(z)
            even.extend(z * taps[0, m, m] for m in (3 * i + u, 3 * j + v))
        legs[f"{i}{j}"] = {
            "odd_even_writes": [2 * start, 2 * start + 1],
            "first_block": block.tolist(),
            "det": block[0, 0] * block[1, 1] - block[0, 1] * block[1, 0],
        }
    return {
        "manifest_sha256": f.MANIFEST,
        "run": prior["run"],
        "seed": prior["seed"],
        "observer_ports": STATIONS,
        "returns": legs,
        "smallest_odd_even": [min(odd), min(even)],
        "mixed_123_at_7": 2 * taps[1, 3, 6] * taps[1, 6, 9] * taps[2, 9, 3],
        "held_port_10_to_2_3": taps[:, 5, [6, 9]].T.tolist(),
        "extra_ports": dict(sorted(extra.items())),
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    print(json.dumps(report(parser.parse_args().mounted), default=str, indent=2))
