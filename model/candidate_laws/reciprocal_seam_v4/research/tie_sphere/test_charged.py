"""Compare the packed charged replay with direct branching and exact Gauss records."""

from collections import defaultdict
import json

import numpy as np

from .charged import OUT, ARMS, apparatus, launch, run, transfer, visit, check
from ..work.rule import exchange


def test_all_funded_branches():
    # Expand individual ordered pairs for the eight-seat launch.
    _, edges, home, paths = apparatus()
    packed = launch(home, paths)
    assert max(abs(t - 32) for c, f in packed for t in f) <= 3
    amp = {
        (c, u, f): w for (c, f), a in packed.items() for u, w in enumerate(a[:, 2]) if w
    }
    for _ in range(4):
        for k, (i, j) in enumerate(edges):
            out = defaultdict(complex)
            for (c, u, f), w in amp.items():
                if (i in (c, u)) == (j in (c, u)):
                    out[c, u, f] += w
                    continue
                a, b = (i, j) if i in (c, u) else (j, i)
                out[c, u, f] += (1 - 1j) * w / 2
                if a == u:
                    out[c, b, f] += (1 + 1j) * w / 2
                else:
                    x = f[k] - 32
                    term = exchange(
                        5 if c == i else 0, 5 if c == j else 0, x, 225 - x * x
                    )
                    assert term.admitted
                    dest = f[:k] + bytes([32 + int(term.term.flux)]) + f[k + 1 :]
                    out[b, u, dest] += (1 + 1j) * w / 2
            amp = {t: w for t, w in out.items() if w}
            visit(packed, i, j, k, 225)
    # The new block representation must agree before reading any position.
    for (c, f), data in packed.items():
        for u, w in enumerate(data[:, 2]):
            assert abs(w - amp.pop((c, u, f), 0)) < 1e-13
        charge = np.zeros(80, int)
        for arm in ARMS:
            charge[arm[1]] -= 1
        for (i, j), z in zip(edges, f, strict=True):
            charge[i] += z - 32
            charge[j] -= z - 32
        assert charge[c] == -3 and np.count_nonzero(charge) == 1
    assert sum(abs(w) ** 2 for w in amp.values()) < 1e-22
    for (c, u), route in paths.items():
        assert transfer(transfer(home, route), paths[u, c]) == home


def test_paid_return_and_reversal():
    _, edges, home, paths = apparatus()
    for cap in (9, 225):
        v = launch(home, paths)
        for k, (i, j) in enumerate(edges):
            visit(v, i, j, k, cap)
        for k, (i, j) in reversed(list(enumerate(edges))):
            visit(v, i, j, k, cap, reverse=True)
        for x, w in launch(home, paths).items():
            assert np.linalg.norm(v.pop(x) - w) < 1e-13
        assert sum(np.linalg.norm(w) ** 2 for w in v.values()) < 1e-22


def test_records():
    r = run()
    check(r, json.loads(OUT.read_text()))
    for rows in r["records"].values():
        assert rows[0]["odd"] == [1.0] * 3
        assert rows[-1]["odd_and_within_four"][2] < 0.27
