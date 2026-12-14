"""Stationary price lower bounds outside the symmetric upper/vacancy sector."""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import kron, eye

from . import band_cost as band

c = band.c
s = band.s
OUT = Path(__file__).with_suffix(".json")
BATCH = 96


def complementary(side):
    """Use differences of neutral slot assignments, with distinct physical occupations."""
    m = {"N": 2, "P": 3}[side]
    w, stride, _, fields = s.Guide().data if side == "N" else c.layouts()
    x = np.repeat(w, m, axis=0)
    x[np.arange(len(x)), np.where(w == 4)[1]] = 0
    order = np.argsort(x @ stride)
    x = x[order]
    g = c.Positive((x, stride, x @ stride, np.repeat(fields, m, 0)[order]))
    v = np.array([[1, -1, 0], [1, 1, -2]], float)[: m - 1, :m].T
    v /= np.linalg.norm(v, axis=0)
    return g, kron(kron(eye(len(w)), v, format="csr")[order], eye(5), format="csr")


def proposal(b, mid):
    """Real symmetric calendar proposal. Trust only the residuals on native visits."""
    n = b.shape[1]
    h = np.empty((n, n), order="F")
    for i in range(0, n, BATCH):
        v = (b.T @ (mid @ b[:, i : i + BATCH])).toarray()
        h[:, i : i + BATCH] = v.real + 0.271 * v.imag
    return eigh(h, driver="evd", overwrite_a=True, check_finite=False)[1]


def calculate(side):
    g, slots = complementary(side)
    d = s.drift(0.5 * g.y)
    r = g.layer(range(0, 9, 2), 0.5) @ d
    mid = d @ g.layer(range(1, 9, 2)) @ d
    a = r.T @ slots
    steps = [g.layer(row) for row in s.LAYERS]
    gens = [g.generator(row) for row in s.LAYERS]
    costs = []
    phases = []
    res = []
    groups = (
        s.Guide().reflection() if side == "N" else [eye(slots.shape[1], format="csr")]
    )
    for proj in groups:
        b = (a @ proj).tocsr()
        v = proposal(b, mid)
        for i in range(0, len(v), BATCH):
            x = g.undo(b.conj() @ v[:, i : i + BATCH])
            assert np.max(abs(np.linalg.norm(x, axis=0) - 1)) < 1e-10
            y = x
            p = np.zeros(x.shape[1])
            for t, k in zip(steps, gens, strict=True):
                p += np.einsum("ij,ij->j", y.conj(), k @ y).real
                y = t @ y
            z = np.einsum("ij,ij->j", x.conj(), y)
            z /= abs(z)
            res.extend(np.linalg.norm(y - x * z, axis=0))
            costs.extend(p)
            phases.extend(z)
        del v
    z = np.array(phases)
    order = np.argsort(np.angle(z))
    ds = abs(z[order] - np.roll(z[order], 1))
    gap = np.empty_like(ds)
    gap[order] = np.minimum(ds, np.roll(ds, -1))
    return np.array(costs), np.array(res), gap


def summarize(p, t, gap):
    """Save outward summaries. Grouping does not require the same sort within a group."""
    result = []
    ids = np.argsort(p)
    for batch in [ids[:1], ids[1:2], ids[2:3], ids[3:]]:
        result.append(
            dict(
                lines=len(batch),
                price_min_micro=int(np.floor(min(p[batch]) * 1e6)),
                chord_min_nano=int(np.floor(min(gap[batch]) * 1e9)),
                residual_max_pico=int(np.ceil(max(t[batch]) * 1e12)),
            )
        )
    return result


def header():
    raw = Path(band.__file__).with_suffix(".json").read_bytes()
    chart = s.wiring(False)
    assert all(json.loads(raw)[k] == v for k, v in chart.items())
    return dict(
        **chart,
        companion=json.loads(raw)["companion"],
        band_sha256=sha256(raw).hexdigest(),
    )


def verify(data):
    assert all(data[k] == v for k, v in header().items())
    for side, count, floor in [("N", 6300, 3395), ("P", 8400, 3975)]:
        assert [row["lines"] for row in data[side]] == [1, 1, 1, count - 3]
        for row in data[side]:
            assert row["chord_min_nano"] > 0 and row["residual_max_pico"] >= 0
            # Use even the largest residual against the smallest chord in a group.
            r = F(row["residual_max_pico"] + 110, 1000 * row["chord_min_nano"])
            assert r < F(1, 100)
            assert F(row["price_min_micro"], 10**6) - 80 * r - F(1, 10**8) > F(
                floor, 1000
            )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = dict(**header(), **{side: summarize(*calculate(side)) for side in "NP"})
    verify(result)
    if args.write:
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    expected = json.loads(OUT.read_bytes())
    verify(expected)
    for side in "NP":
        for new, old in zip(result[side], expected[side], strict=True):
            assert new["lines"] == old["lines"]
            assert abs(new["price_min_micro"] - old["price_min_micro"]) <= 2
            assert abs(new["chord_min_nano"] - old["chord_min_nano"]) <= 2
    print("Verified both slot complements on the native four visits.")
