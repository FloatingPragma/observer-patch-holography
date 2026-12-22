"""Predict the terminal work and phase from the travelling observer's records."""

from collections import defaultdict
from functools import cache
import gzip
from hashlib import sha256
from itertools import combinations
import json
from math import sqrt
from pathlib import Path
import sys

import numpy as np

from ... import candidate as law
from ...receipts import same
from .. import work_phase
from . import launch
from .launch import KINDS, OUT

PATH = Path(__file__).with_suffix(".json")
GRAPH = law.ExponentialRepair(np.ones(20, int), *law.graph())
PHASE = np.array([1, 1j, -1, -1j])
ETA = (2 + 2 * sqrt(22)) / 15
ENERGY = np.array([0, 1, 1, law.GAMMA, law.GAMMA])


@cache
def turn(port, sign):
    return law.pulse(port, sign * np.pi / 6)


@cache
def meter(halves, ready):
    p = np.exp(law.BETA * (ENERGY - halves / 2))
    return np.sqrt(p) * np.exp(-1j * law.BETA * ENERGY) if ready else np.sqrt(1 - p)


def follow(t, rows):
    """No edge record, detector answer or branch probability is read here."""
    v = (np.eye(5)[0] + np.eye(5)[3]).astype(complex) / sqrt(2)
    r = rows[0][6]
    home = moves = ticks = other = face = 0
    for n, (kind, k, bit, ready, result, swap, before, after) in enumerate(rows):
        op = law.Opportunity(KINDS[kind], k, bit)
        homes = GRAPH.actors(op)
        j = homes.index(home)
        result = OUT[result]
        assert (result == "strict") == (n + 1 == len(rows))
        assert r == before and min(before, after) >= law.MINIMUM2
        assert ready or result == "waiting"
        ticks += ready
        v *= meter(before, ready)
        v /= np.linalg.norm(v)
        if result in ("strict", "odd"):
            assert ready and op.kind == "load"
            v = turn(int(GRAPH.mesh.port[k]), (2 * bit - 1) * (1 - 2 * j)) @ v
        if swap:
            assert result in ("strict", "odd")
            if result == "odd":
                assert (2 * bit - 1) * (1 - 2 * j) == -t
                moves += 1
            home = homes[1 - j]
        elif op.kind != "load":
            other += after - before
            face += (after - before) if op.kind == "face" else 0
        else:
            assert after == before
        r = after
    assert swap and result == "strict"
    # The other travelling sign arrived wholly in the doublet.
    v[3:] *= -1
    c = 2 * ETA * np.conj((1j if home % 2 else 1) * v[0]) * v[3]
    numerator = t * (rows[0][6] - r + other + 1 - moves)
    assert numerator % 2 == 0 and (1 + before - r) % 2 == 0
    return dict(
        t=t,
        detector=home,
        edge=k,
        setting=bit,
        ticks=ticks,
        questions=len(rows),
        moves=moves,
        B=other,
        face=face,
        end=r,
        R=r - before,
        I=numerator // 2,
        final=t * (1 + before - r) // 2,
        c=c,
        v=v,
    )


def table(v, home, theta, index):
    """Independently predict the full three-work by five-tag table."""
    weights = np.array(
        [(1 - law.STRENGTH) / 3 + law.STRENGTH * (law.GROUP == k) for k in law.LEVELS]
    )
    ray = np.tile(v, (4, 1))
    ray[:, 3:] *= (PHASE * np.exp(1j * theta * index))[:, None]
    return abs((ray[:, None, :] * np.sqrt(weights)) @ law.basis(home).conj()) ** 2


def fit_bound(base, coefficient, count):
    """Upper bound a rival log likelihood over the closed complex unit disk.

    Concavity gives a supporting plane at any trial point. Maximize that
    plane exactly over the disk, regardless of convergence of the search.
    """
    x = np.column_stack([coefficient.real, -coefficient.imag])
    assert np.all(base > abs(coefficient))
    if not len(base):
        return 0.0
    limit = np.sum(count * (abs(coefficient) / (base - abs(coefficient))) ** 2)
    z = np.zeros(2)
    for _ in range(20000):
        p = base + x @ z
        g = x.T @ (count / p)
        gap = np.linalg.norm(g) - g @ z
        if gap < 1e-7:
            return np.log(p) @ count + max(0.0, gap)
        step = z + g / limit
        z = step / max(1.0, np.linalg.norm(step))
    raise AssertionError("Loose likelihood bound")


def scores(records, theta, repeat):
    """Score only tags 0 and 3. The probability of inclusion is common."""
    args = []
    for a in records:
        for k, tags in enumerate(a["draws"]):
            if not repeat:
                tags = [a["tag"]] if k == a["coin"] else []
            for y in (0, 3):
                count = tags.count(y)
                if count:
                    args.append(
                        (
                            a,
                            PHASE[k] * (1 if y == 0 else -1) * a["c"] / a["pair"],
                            count,
                        )
                    )
    coeff = np.array([b for _, b, _ in args])
    count = np.array([n for _, _, n in args])
    t = np.array([a["t"] for a, _, _ in args])
    m = np.array([a["moves"] for a, _, _ in args])
    full = np.array([a["I"] for a, _, _ in args])

    def ll(c):
        return np.log((1 + c.real) / 2) @ count

    native = ll(coeff * np.exp(1j * theta * full))
    result = dict(
        draws=len(records) * (4 * launch.REPEATS if repeat else 1),
        informative=int(sum(count)),
        log_likelihood=float(native),
        dephased=float(native + sum(count) * np.log(2)),
        controls={},
    )
    if "outside" in records[0]:
        outside = np.array([a["outside"] for a, _, _ in args])
        alternatives = [("omit_outside", full - t * outside / 2)]
    else:
        final = np.array([a["final"] for a, _, _ in args])
        alternatives = [
            ("no_link", 0),
            ("final_only", final),
            ("omit_moves", full + t * m / 2),
            ("moves_only", -t * m / 2),
            ("reverse", -full),
        ]
    for name, alt in alternatives:
        z = coeff * np.exp(1j * theta * alt)
        upper = 0.0
        for s in (-1, 1):
            c = z[t == s]
            upper += fit_bound(np.full(len(c), 0.5), c / 2, count[t == s])
        assert upper >= ll(z) - 1e-9
        result["controls"][name] = dict(
            gain=float(native - ll(z)),
            gain_lower=float(np.floor((native - upper - 1e-8) * 1e4) / 1e4),
        )
    return result


def witnesses(records, theta):
    """Worst pair for any common complex offset within each stated class."""
    result = {}
    for name, keys in [
        ("ticks", ("t", "ticks")),
        ("balances", ("t", "B", "end", "R")),
        ("detector", ("t", "detector", "edge", "setting", "end", "R")),
    ]:
        groups = defaultdict(list)
        for n, a in enumerate(records):
            groups[tuple(a[k] for k in keys)].append(n)
        best = 0.0
        for ids in groups.values():
            for i, j in combinations(ids, 2):
                a, b = records[i], records[j]
                diff = abs(1 - np.exp(1j * theta * (a["I"] - b["I"])))
                floor = diff / (1 / abs(a["c"]) + 1 / abs(b["c"])) / sqrt(2)
                if floor > best:
                    best = floor
                    result[name] = dict(
                        runs=[i, j],
                        minimum_error=float(best),
                        summaries=[
                            {
                                k: q[k]
                                for k in (
                                    "t",
                                    "ticks",
                                    "moves",
                                    "B",
                                    "end",
                                    "R",
                                    "detector",
                                    "edge",
                                    "setting",
                                    "I",
                                )
                            }
                            for q in (a, b)
                        ],
                    )
        assert best > 0
    return result


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    raw = gzip.decompress(launch.ARCHIVE.read_bytes())
    theta = json.loads(work_phase.RECEIPT.read_text())["unit_angle"]
    records = []
    max_error = 0.0
    for n, (t, coin, rows, (work, tag), audit, observed, draws) in enumerate(
        json.loads(raw)
    ):
        assert t == 2 * (n % 2) - 1 and 0 <= coin < 4
        assert len(draws) == 4 and all(len(arm) == launch.REPEATS for arm in draws)
        a = follow(t, rows)
        assert len(audit) == a["moves"] + 1 and a["I"] == t * sum(audit)
        assert a["final"] == t * audit[-1]
        predicted = table(a.pop("v"), a["detector"], theta, a["I"])
        max_error = max(max_error, float(np.max(abs(predicted - np.array(observed)))))
        assert predicted[coin, work, tag] > 0
        actual = np.sum(observed, axis=1)
        contrast = actual[:, 0] - actual[:, 3]
        pair = predicted[0, :, 0].sum() + predicted[0, :, 3].sum()
        np.testing.assert_allclose(
            (PHASE * a["c"] * np.exp(1j * theta * a["I"])).real,
            contrast,
            atol=2e-12,
            rtol=0,
        )
        a.update(
            tag=tag,
            coin=coin,
            draws=draws,
            pair=pair,
            four=np.mean(2 * PHASE.conj() * a["c"].conjugate() * contrast),
        )
        records.append(a)
    assert len(records) == launch.N and max_error < 2e-12
    indices = sorted(set(a["I"] for a in records))
    angles = []
    for i in indices:
        group = [a for a in records if a["I"] == i]
        den = sum(abs(a["c"]) ** 2 for a in group)
        z = sum(a["four"] for a in group) / den
        angles.append(
            dict(
                index=i,
                n=len(group),
                weight=float(den),
                angle=float(np.angle(z)),
                error=float(abs(z - np.exp(1j * theta * i))),
            )
        )
    return dict(
        sha256=sha256(raw).hexdigest(),
        releases=len(records),
        angle=theta,
        max_probability_error=max_error,
        indices=angles,
        totals={
            k: sum(a[k] for a in records)
            for k in ("questions", "ticks", "moves", "face")
        },
        detectors=sorted(set(a["detector"] for a in records)),
        travelled=sum(a["moves"] > 0 for a in records),
        changed_before_last=sum(a["I"] != a["final"] for a in records),
        matched=witnesses(records, theta),
        free=scores(records, theta, False),
        omit_29=scores(records[:29] + records[30:], theta, False)["controls"][
            "moves_only"
        ],
        conditional=scores(records, theta, True),
    )


def verify():
    result = collect()
    if not same(result, json.loads(PATH.read_text())):
        raise ValueError("Flight or detector comparison changed")
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        PATH.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
