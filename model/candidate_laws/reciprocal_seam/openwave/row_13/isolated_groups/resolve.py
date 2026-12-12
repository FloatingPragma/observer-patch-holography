"""A finite comparison of close stationary prices using single-contact clocks."""

from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
import json
import sys

import networkx as nx
import numpy as np
import mpmath as mp

from . import study as st

HERE = Path(__file__).resolve().parent
WAITS = tuple(5**k for k in range(18))


def route(g, start, end):
    # Move the two lower labels first, then the six colours. Each pair uses
    # forward swaps and all but the last on return, restoring intermediates.
    q = np.zeros(80, dtype=int)
    q[list(start[0])] = 1
    q[list(start[1])] = -3
    for group, charge in [(1, -3), (0, 1)]:
        old = set(np.flatnonzero(q == charge))
        target = set(end[group])
        left = sorted(map(int, old - target))
        right = sorted(target - old)
        paths = {(a, b): nx.shortest_path(g, a, b) for a in left for b in right}
        order = min(
            permutations(right),
            key=lambda p: sum(len(paths[a, b]) for a, b in zip(left, p, strict=True)),
        )
        for src, dst in zip(left, order, strict=True):
            p = paths[src, dst]
            for i in [*range(len(p) - 1), *reversed(range(len(p) - 2))]:
                x, y = sorted(p[i : i + 2])
                if q[x] == q[y]:
                    continue
                before = q.copy()
                q[x], q[y] = q[y], q[x]
                yield before, (x, y), q.copy()
        assert set(np.flatnonzero(q == charge)) == target


def decode(readings):
    # No gradient, distance, frequency or source inputs.
    last = 0.0
    for n, (x, y) in zip(WAITS, readings, strict=True):
        z = complex(x, y)
        if not 0.39 <= abs(z) <= 1.004:
            raise ValueError("clock visibility")
        phi = np.angle(z)
        phi += 2 * np.pi * round((last * n - phi) / (2 * np.pi))
        if abs(last * n - phi) > 2.8:
            raise ValueError("inconsistent winding")
        last = phi / n
    return -6 * last


def price(m, q):
    return F(int(q @ m.exact @ q), 18 * m.den)


def rotations(c, area, field, digits=45):
    # Extra precision at the long waits. Bound the decoder independently of
    # the phase estimates. Areas are enrolled multiples of one sixth.
    with mp.workdps(digits):
        a = [mp.mpf(round(float(x) * 6)) / 6 for x in area]
        mat = mp.matrix(
            [
                [int(z) / mp.sqrt(a[i] * a[j]) for j, z in enumerate(row)]
                for i, row in enumerate(c.T @ c)
            ]
        )
        k = mp.eigsy(mat, eigvals_only=True)
        assert abs(k[0]) < mp.mpf("1e-25")
        np.testing.assert_allclose(
            [float(x) for x in k[1:]], field.k, atol=1e-12, rtol=0
        )
        return {
            n: np.array(
                [
                    complex(mp.exp(-2 * mp.j * n * mp.asin(mp.sqrt(x) / 6)))
                    for x in k[1:]
                ]
            )
            for n in WAITS
        }


def compare(m, field, start, end, key, phases):
    reads = []
    for before, edge, after in route(m.graph, start, end):
        i = field.edges.index(edge)
        d = int(after[edge[0]] - before[edge[0]])
        assert (
            st.prior.swap_term(
                {1: 1, 0: 0, -3: 5}[before[edge[0]]],
                {1: 1, 0: 0, -3: 5}[before[edge[1]]],
            ).flux
            == d
        )
        delta = price(m, after) - price(m, before)
        powers = abs(field.write[:, i] * d) ** 2
        assert abs(delta) <= F(32, 9) and powers.sum() <= 4 / 9
        signals = []
        for n in WAITS:
            with mp.workdps(45):
                carrier = complex(
                    mp.exp(-mp.j * n * delta.numerator / (6 * delta.denominator))
                )
            v = carrier * np.exp(powers @ (phases[n] - 1))
            signals.append([round(v.real, 9), round(v.imag, 9)])
        reads.append({"edge": list(edge), "write": d, "signs": signals})
    actual = m.work(end) - m.work(start)
    # Use exact float ratios for the telescoping sum to avoid cancellation.
    estimated = sum(F(float(decode(r["signs"]))) for r in reads)
    error = F(6 * 46 * len(reads), 100 * WAITS[-1])
    assert abs(actual - estimated) < error and abs(estimated) > error
    return {
        "key": key,
        "contacts": len(reads),
        "measured": float(estimated),
        "radius": float(error),
        "true": str(actual),
        "readings": reads,
    }


def run(mounted=False):
    t, c, a, _, _, sha = st.prior.loc.src.chart(1, mounted)
    m = st.prior.Meter(nx.Graph(t.seams))
    field = st.prior.loc.Field(c.toarray(), a, t.seams, 1)
    source = json.loads((HERE / "result.json").read_bytes())
    assert (
        source["manifest_sha256"] == st.prior.loc.src.PINS[0]
        and source["archive_sha256"] == sha
    )
    phases = rotations(c.toarray(), a, field)
    z = []
    for r in source["gaps"]["records"]:
        i = st.KEYS.index(r["key"])
        sites = sum(r["groups"], [])
        end = (
            tuple(sites[1::3] + sites[2::3]),
            (sites[6], r["probe"]) if i % 2 else tuple(sites[:4:3]),
        )
        read = compare(m, field, st.charges(st.MAIN)[i], end, r["key"], phases)
        assert read["true"] == r["delta"]
        z.append(read)
    return {
        "release": source["release"],
        "manifest_sha256": source["manifest_sha256"],
        "archive_sha256": sha,
        "waits": WAITS,
        "records": z,
    }


if __name__ == "__main__":
    data = run("--mounted" in sys.argv)
    f = HERE / "clocks.json"
    if "--write" in sys.argv:
        f.write_text(json.dumps(data, separators=(",", ":")) + "\n")
    prior = json.loads(f.read_bytes())
    assert json.loads(json.dumps(data)) == prior
    for a, b in zip(data["records"], prior["records"], strict=True):
        assert a["true"] == b["true"] and a["contacts"] == b["contacts"]
        print(a["key"], a["contacts"], a["measured"], a["radius"])
