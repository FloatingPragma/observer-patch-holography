"""The full straight line, and a clock local to each marked source contact."""

import itertools
import json
from fractions import Fraction as F
from hashlib import sha256
from math import log, pi
from pathlib import Path

import numpy as np

from ......openwave.world import lens_archive as lens
from ..relay.signal import dynamics, stream
from ..residence.certificate import HOMES, check_natural

HERE = Path(__file__).resolve().parent
PIN = "1cd50eb7958cbed07ce2a23c147255b22dd42020e21bd3d6f2a5b288e03c1110"
SHORT = 1600534000
RADII = {3384777: 8, 3384782: 8}
SITES = (558, 559, 556, 550, 729, 731, 730, 777, 782, 783, 780, 774)
CONTACTS = (5, 6, 7)  # AC, AB, BD. Position at the midpoint of the named release.
X = 7
M = len(SITES) - 1


def read():
    payload = (HERE / "sites.json").read_bytes()
    assert sha256(payload).hexdigest() == PIN
    data = json.loads(payload)
    assert data["manifest"] == stream.PIN and data["join"] == lens.assess.HASH
    natural = check_natural()
    rows = {r[0]: r for r in data["rows"]}
    core = json.loads(
        (HERE.parents[4] / "openwave/world/fork_archive.json").read_bytes()
    )
    assert all(rows[r[0]] == r for r in core["rows"])
    views = lens.ldc(rows)["views"]
    assert len(views) == 28 and len(rows) == 111
    path = [SHORT + i for i in SITES]
    assert path[5:9] == [HOMES[i] for i in (2, 0, 1, 3)]
    first = np.array(
        [
            lens.assess.record(
                np.frombuffer(bytes.fromhex(rows[k - lens.BASE][7]), stream.ROW)[0]
            )["versions"]
            for k in path
        ]
    )
    assert np.all(np.diff(first, axis=0) == 1)
    directions = []
    for view in views:
        diff = np.diff(np.array([view[h] for h in path]), axis=0)
        assert np.all(diff == diff[0]) and np.any(diff[0])
        directions.append(diff[0].tolist())
    stamps = []
    for u, v in itertools.pairwise(path):
        a, b = u - lens.BASE, v - lens.BASE
        t = lens.links(rows[a])[b]
        assert t and t == lens.links(rows[b])[a]
        stamps.append(t)
    assert all(t != u for t, u in itertools.pairwise(stamps))
    return {
        **natural,
        "line": path,
        "visits": stamps,
        "receipts": first.tolist(),
        "directions": directions,
    }


def path_edges(stamps):
    return [(i, i + 1) for i in sorted(range(M), key=lambda i: (stamps[i], i))]


def kernel(stamps):
    """Integrate out the idle contacts using exact v5 one-link probabilities."""
    edges = path_edges(stamps)

    def following(edge, home):
        t = edges.index((edge, edge + 1))
        return next(z[0] for z in edges[t + 1 :] + edges[:t] if home in z)

    for k in range(1, M - 1):
        assert following(k, k) == k - 1 and following(k, k + 1) == k + 1
    # A continuously monitored 4 advances with probability 1/2 for
    # either incoming orientation. All other operations see vacancies.
    for pos in (0, 1):
        pulse = dynamics.Sector([(0, 1)], {i: 4 * int(pos == i) for i in (0, 1)}, [0])
        assert all(abs(abs(z) ** 2 - 0.5) < 1e-14 for z in pulse.evolve(1))
    return edges


def solve_left(n):
    """Invert the measured nearest-contact recursion over the rationals."""
    k = n - 1
    a = [
        [F(i == j) - F(abs(i - j) == 1, 2) for j in range(k)]
        + [F(i == j, 2) for j in range(k)]
        for i in range(k)
    ]
    for j in range(k):
        row = [v / a[j][j] for v in a[j]]
        for i in range(k):
            if i != j:
                a[i] = [v - a[i][j] * w for v, w in zip(a[i], row, strict=True)]
        a[j] = row
    return [F(0), *(a[j][k + j] for j in range(k)), F(0)]


def exposure(a, b, k):
    if not a < k < b:
        return F(0)
    return solve_left(b - a)[k - a]


def target(a, b, k):
    R = F(b - a, 2)
    r = abs(F(a + b, 2) - k)
    return max(F(0), (R**2 - r**2) / (2 * R))


def paths():
    data = read()
    data["order"] = kernel(data["visits"])
    bank = {}
    for a in range(M - 1):
        for b in range(a + 1, M):
            for k in range(M):
                assert exposure(a, b, k) == target(a, b, k)
            w = [exposure(a, b, k) for k in CONTACTS]
            bank[f"{a}-{b}"] = {
                "AC_AB_BD": list(map(str, w)),
                "weight_difference": str(w[2] - w[0]),
                "slope": float(w[2] - w[0]) * log(2),
            }
    return {
        "inputs": data,
        "windows": len(bank),
        "source_positions": M,
        "per_right_record": 2 * log(2) / pi**2,
        "both": 4 * log(2) / pi**2,
        "cuts": bank,
    }


def sample():
    """Fresh surveys to check the contact clock and its conditioning."""
    np_rng = np.random.default_rng(2026121707)
    count = 1 << 17
    out = {}
    for a, b in ((3, 9), (4, 10), (2, 8), (0, 10), (5, 9), (6, 8)):
        for k in (5, 7):
            if not a < k < b:
                continue
            pos = np.full(count, k, np.int8)
            visits = np.zeros(count, np.int32)
            index = np.arange(count)
            while index.size:
                step = np_rng.integers(0, 2, len(index), dtype=np.int8)
                visits[index] += (pos == k) * step
                pos += 2 * step - 1
                keep = (pos > a) & (pos < b)
                pos, index = pos[keep], index[keep]
            mu = exposure(a, b, k)
            # P(N=0) and the first two moments are also determined by one
            # excursion. The right step is decided before the next return.
            v = F(2) * mu**2 * F(b - k - 1, b - k) + mu - mu**2
            assert v > 0
            out[f"{a}-{b}@{k}"] = {
                "visits": int(visits.sum()),
                "theory": str(mu),
                "mean": float(visits.mean()),
                "variance": str(v),
                "zero": int((visits == 0).sum()),
                "one_copy": str(F(k - a, k - a + 1)),
            }
    return {"trials": count, "seed": 2026121707, "returns": out}


if __name__ == "__main__":
    print(json.dumps({**paths(), "bank": sample()}, indent=2))
