"""Forecast a full-record entropy differential using independent endpoint returns."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from math import log, sqrt, isclose
from pathlib import Path

from .. import law
from ..entropy.check import times, plus, scaled
from ..fields.readings import OPP, NEAR
from .ordinary import turns, MASS, PORTS

ROOT = Path(__file__).resolve().parents[1] / "records" / "modular"
MENUS = ("00", "11", "55", "10", "15")
A = (1 + 1 / sqrt(5)) / 2
B = 1 - A
H = -A * log(A) - B * log(B)
ZERO = (0, 0)


def real(m):
    return float(m[0]) + float(m[1]) * sqrt(5)


def close(x, y):
    assert isclose(x, y, abs_tol=2e-13, rel_tol=2e-13), (x, y)


def oblique(p, q):
    return q not in (p, OPP[p])


def load(menu):
    data = (ROOT / f"menu{menu}.json").read_bytes()
    doc = json.loads(data)
    e, f = map(int, menu)
    words = doc.pop("words")
    views = doc.pop("prefix_lengths")
    assert doc == dict(
        size=20,
        seed=321,
        order=2,
        author=0,
        first=[e] * 3,
        last=f,
        order_of_inputs="second request, second pole, third pole, 0..11 last fastest",
        columns="x y w in each slot",
        versions=list(range(4, 10)),
    )
    assert len(views) == 20 and all(
        len(row) == 6 and row == sorted(row) and row[-1] == 3 for row in views
    )
    assert views[5][:2] == [2, 3] and views[19] == [0, 0, 0, 0, 3, 3]
    tables = [defaultdict(lambda: ZERO) for _ in PORTS]
    flat = Counter()
    for (q, u, v), w in zip(product(PORTS, repeat=3), words, strict=True):
        assert len(w) == 9 and w[:3] == "+++" and set(w) <= set("+-")
        x, y, b, r, s, c = [1 if t == "+" else -1 for t in w[3:]]
        assert x * y == b and r * s == c
        outcome = ((x, q, y, b), (r, f, s, c))
        m = times(law.weight(q, u), law.weight(f, v))
        tables[q][outcome] = plus(tables[q][outcome], m)
        if c < 0:
            flat[q] += 1
    return tables, views, sha256(data).hexdigest(), [flat[q] / 144 for q in PORTS]


def profile(e, tables, length):
    # Each conditional table has denominator 1600. The complete word includes q.
    entries = []
    sector_mass = {}
    dims = Counter()
    for q, table in enumerate(tables):
        distinct = defaultdict(lambda: ZERO)
        for outcome, m in table.items():
            distinct[outcome[: length - 1]] = plus(distinct[outcome[: length - 1]], m)
        assert plus(*distinct.values()) == (1600, 0)
        for rows, m in distinct.items():
            name = turns(((1, e, 1, 1),) + rows)
            check = times(MASS[name[0]], MASS[name[1]] if length == 3 else (40, 0))
            assert m == check and sector_mass.setdefault(name, m) == m
            dims[name] += 1
            entries.append((q, name, m))
    # Score of the recorded word, score of its sector, and log cardinality
    # are read separately. Only at the reference is conditional uniformity needed.
    slopes = [[0.0] * 12 for _ in range(3)]
    for q, name, m in entries:
        cond = real(m) / 1600
        word = cond / 12
        sector = real(sector_mass[name]) * dims[name] / (12 * 1600)
        for row, cost in zip(
            slopes, (-log(word), -log(sector), log(dims[name])), strict=True
        ):
            row[q] += cond * cost
    for whole, bulk, edge in zip(*slopes, strict=True):
        close(whole, bulk + edge)
    return dict(dims=dict(dims), count=len(entries), scores=slopes)


def mismatch(table):
    return scaled(
        F(1, 1600), plus(ZERO, *(m for (_, last), m in table.items() if last[-1] < 0))
    )


def contrast(row, e):
    yes = [x for q, x in enumerate(row) if oblique(e, q)]
    no = [x for q, x in enumerate(row) if not oblique(e, q)]
    return sum(yes) / len(yes) - sum(no) / len(no)


def blind_test(e, f, ms, full):
    # Unit transfer from the first axis to a signed mixture of the other four.
    assert f in NEAR[e] and f != e
    extra = [q for q in PORTS if oblique(e, q) and oblique(f, q)]
    pos = [q for q in extra if (q in NEAR[e]) == (q in NEAR[f])]
    neg = [q for q in extra if q not in pos]
    assert len(pos) == len(neg) == 4
    shift = [ZERO] * 12
    shift[e] = (-1, 0)
    shift[pos[0]] = (F(1, 2), F(1, 2))
    shift[neg[0]] = (F(1, 2), -F(1, 2))
    assert (
        plus(*shift) == ZERO
        and plus(*(times(x, m) for x, m in zip(shift, ms, strict=True))) == ZERO
    )
    assert all(abs(real(x)) / 24 < 1 / 12 for x in shift)
    response = [
        sum(real(x) * v for x, v in zip(shift, row, strict=True))
        for row in full["scores"]
    ]
    close(response[0], H)
    close(response[2], log(4))
    return dict(ports=[e, pos[0], neg[0]], final_mismatch=0, derivatives=response)


def relocation(e, f, tables, short, full):
    # Move probability from the first request to the last. All four
    # endpoint signs, not only the mean mismatch, keep their distribution.
    def project(q):
        dist = defaultdict(lambda: ZERO)
        for (_, last), m in tables[q].items():
            dist[last] = plus(dist[last], m)
        return dict(dist)

    assert project(e) == project(f)
    before, after = ([row[f] - row[e] for row in r["scores"]] for r in (short, full))
    for a, b in zip(before, (H, H - log(5), log(5)), strict=True):
        close(a, b)
    for x in after:
        close(x, 0)
    # Both zero and nonzero changes of one-turn entropy can give the same
    # full-book derivative, although the middle-page distribution changes.
    return dict(
        short=before,
        full=after,
        full_record_double_radius_error_min=H / 3,
        reverse_angular_double_radius_error_min=(log(5) - H) / 3,
    )


def analyze():
    if not __debug__:
        raise RuntimeError("Use enabled assertions")
    results = {}
    returns = {}
    masks = None
    for name in MENUS:
        e, f = map(int, name)
        tables, views, digest, flat = load(name)
        if masks is None:
            masks = views
        assert masks == views
        # Receiver projection uses only the final sign and the fixed first sign.
        ms = list(map(mismatch, tables))
        if e == f:
            assert ms == [(F(2, 5) if oblique(e, q) else 0, 0) for q in PORTS]
            close(contrast(flat, e), 4 / 9)
            returns[e] = [real(x) for x in ms]
        short = profile(e, tables, 2)
        full = profile(e, tables, 3)
        assert short["dims"] == dict(S=4, A=20, B=20)
        # Held-out calculation. Each vector comparison includes eleven independent
        # transfers relative to the first port. No coefficient is fitted to them.
        small = [2.5 * x for x in returns[e]]
        both = [2.5 * (x + y) for x, y in zip(returns[e], returns[f], strict=True)]
        for data, gain, edge_unit in [
            (short, small, log(5)),
            (full, both, log(5) / 2 if e == f else log(4)),
        ]:
            for q in range(1, 12):
                dn = gain[q] - gain[0]
                for row, factor in zip(
                    data["scores"], [H, H - edge_unit, edge_unit], strict=True
                ):
                    close(row[q] - row[0], dn * factor)
        result = dict(
            receipt_sha256=digest,
            runs=1728,
            short=short["dims"],
            full=full["dims"],
            signed_mismatch=[real(m) for m in ms],
            mismatch_contrast=contrast([real(m) for m in ms], e),
            uniform_poles_contrast=contrast(flat, e),
            short_response=[contrast(s, e) for s in short["scores"]],
            full_response=[contrast(s, e) for s in full["scores"]],
            directions=11,
        )
        if e != f:
            close(result["mismatch_contrast"], 2 / (5 * sqrt(5)))
            result["blind_transfer"] = blind_test(e, f, ms, full)
            result["relocation"] = relocation(e, f, tables, short, full)
        results[name] = result
    return dict(
        menus=results,
        H=H,
        complete_runs=sum(d["runs"] for d in results.values()),
        derivative_columns="full record, angular sector, log multiplicity",
        home5=masks[5],
        home19=masks[19],
        plateau_two_radius_lower=2 * H / 3,
    )


if __name__ == "__main__":
    print(json.dumps(analyze(), indent=2, sort_keys=True))
