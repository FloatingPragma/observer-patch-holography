"""Uniform agreement of finite event probabilities from two endpoint scans."""

import json
from itertools import combinations

import numpy as np
from flint import acb_mat, arb, arb_mat, ctx

from . import birth_paths as paths
from . import drift_signal as d
from .registration import HERE, digest

ANCHORS = (0, 4)
INDEX = [i for i, w in enumerate(d.ORD) if set(w).isdisjoint(ANCHORS)]
PAIRS = [d.ORD[i] for i in INDEX]
EPS = "0.00000021"
FLOORS = (312, 331)


def upper(v):
    return float(np.nextafter(float(v.upper()), np.inf))


def lower(v):
    return float(np.nextafter(float(v.lower()), -np.inf))


def pivots(G, floor):
    """Positive interval Schur pivots certify the lower frame bound."""
    a = G.tolist()
    out = []
    for j, row in enumerate(a):
        p = row[j] - floor * floor
        if not p > 0:
            raise ValueError("Frame bound not certified")
        out.append(lower(p))
        for k in range(j + 1, len(a)):
            r = a[k][j] / p
            for l in range(k, len(a)):
                a[l][k] = a[k][l] = a[k][l] - r * row[l]
    return out


def coordinates(M):
    # Real orthonormal coordinates for the trace pairing.
    root = arb(2).sqrt()
    return [M[i, i].real for i in range(M.nrows())] + [
        root * v
        for i, j in combinations(range(M.nrows()), 2)
        for v in (M[i, j].real, M[i, j].imag)
    ]


def frame(steps, site):
    keep = [i for i, w in enumerate(d.ORD) if site not in w]
    rows = []
    for s in steps:
        x = acb_mat([[s[k][j] for j in INDEX] for k in keep])
        rows.append(coordinates(x.conjugate().transpose() * x))
    return arb_mat(rows)


def fit(panel, site, floor, local, steps):
    M = frame(steps, site)
    G = M.transpose() * M
    proof = pivots(G, arb(floor) / 1000)
    prefix = arb_mat(M.tolist()[:36])
    first = pivots(prefix.transpose() * prefix, arb(0))
    scan, markers, gap = d.tag(panel["records"], local["reference_tag"])
    assert scan[0] == 1 and len(scan) == 144
    # The counts divided by 2^48 are exact dyadics.
    y = arb_mat([[float(z)] for z in scan])
    x = G.inv() * (M.transpose() * y)
    z = [r[0] for r in x.tolist()]
    correction = (1 - sum(z[:6])) / 6
    z = [q + correction if i < 6 else q for i, q in enumerate(z)]
    residual = max(
        abs(q[0]).upper() for q in (M * arb_mat([[v] for v in z]) - y).tolist()
    )
    if residual >= arb(EPS):
        raise ValueError("Incompatible calibration")
    # Open the strict launch only for the independent consistency check.
    b, c = PAIRS.index((1, 2)), PAIRS.index((2, 1))
    launch = acb_mat([[int(i == b) - int(i == c)] for i in range(6)])
    odd = coordinates((launch * launch.transpose()) / 2)

    def check(q):
        return upper(
            max(abs(t[0]).upper() for t in (M * arb_mat([[v] for v in q]) - y).tolist())
        )

    direct = check(odd)
    mixed = check(odd[:6] + [arb(0)] * 30)
    assert direct < float(EPS) and mixed > 0.01
    # Return to the odd strict order, omitted from the colour fit.
    score = sum(a * b for a, b in zip(z, odd, strict=True))
    assert panel["calibration"]["bare"][0] == local["digits"]
    return z, {
        "home": panel["home"],
        "singular_floor": floor / 1000,
        "min_pivot": min(proof),
        "first_36_min_pivot": min(first),
        "fit_residual": upper(residual),
        "strict_residual": direct,
        "dephased_max_miss": mixed,
        "odd_return_linear_score": float(score),
        "odd_residual": upper(abs(1 - score)),
        "tags": markers,
        "wrong_gap": gap,
        "score": [float(v) for v in z],
    }


def budget(gap, miss):
    eps = arb(EPS)
    t = miss.sqrt()
    # Trace-one LS projection contracts Frobenius distance. All event
    # effects cost half the trace norm on the trace-zero difference.
    r = [t + arb(6).sqrt() / 2 * 12 * (eps + t) * 1000 / s for s in FLOORS]
    return {
        "outside": upper(miss) if miss != 0 else 0.0,
        "single_event_radii": [upper(v) for v in r],
        "any_event_difference": upper(sum(r) + gap),
    }


def private_fit(panel, reference, site, steps):
    # This alternative uses ONLY this home's support trial, even if the
    # two sets of preparations need not agree outside the fitted sector.
    keep = [i for i, w in enumerate(d.ORD) if site not in w]
    ix = keep + [
        20 + 2 * k + t
        for k, (i, j) in enumerate(combinations(range(20), 2))
        if i in keep and j in keep
        for t in (0, 1)
    ]
    outside = [i for i in range(400) if i not in ix]
    data = []
    for s in steps:
        a = acb_mat([s[i] for i in keep])
        data.append(coordinates(a.conjugate().transpose() * a))

    def restrict(columns):
        return arb_mat([[row[k] for k in columns] for row in data])

    R = restrict(ix).inv()
    gain = sum(sum(abs(x) for x in row) ** 2 for row in R.tolist()).sqrt()
    rem = R * restrict(outside)
    loss = sum(x * x for row in rem.tolist() for x in row).sqrt()
    scan = d.tag(panel["records"], reference)[0]
    estimates = (R * arb_mat([[float(v)] for v in scan])).tolist()
    vec = [arb(0)] * 400
    for i, x in zip(ix, estimates, strict=True):
        vec[i] = x[0]
    # The identity is the first own measurement on this support.
    assert sum(vec[:20]).contains(arb(1))
    error = gain * arb(EPS) + (loss + 1) * arb("1.04e-11").sqrt()
    return (
        vec,
        error,
        {
            "own_gain": upper(gain),
            "own_leakage_gain": upper(loss),
            "own_frobenius_radius": upper(error),
        },
    )


def histories(path, steps, labels, solutions):
    # Neither intermediate records nor these terminal counts enter the fit.
    ts = [j for _, j in labels[:4]]
    assert path["start"] == ts[0] and [i for i, _ in labels[:4]] == [0, 1, 2, 4]
    numbers = []
    for h, panel in enumerate(path["panels"]):
        letters = [d.ORD.index(paths.decode(q, h == 0)) for q in panel["alphabet"]]
        n = np.zeros((20,) * 4, dtype=np.int64)
        for row in panel["reports"]:
            by = dict(row["links"])
            n[tuple(letters[by[k]] for k in ts)] += row["copies"]
        assert n.sum() == path["trials"]
        numbers.append(n)
    assert np.array_equal(*numbers)
    measured = n / path["trials"]
    one, two = [abs(np.asarray(steps[i], complex)) ** 2 for i in (1, 2)]
    # Sum over all 160000 paths, including paths with no observed counts.
    law = one.T[:, :, None, None] * one.T[None, :, :, None] * two.T[None, None, :, :]
    assert abs(law.sum(axis=(1, 2, 3)) - 1).max() < 1e-12
    forecast = []
    for z in solutions:
        p = np.zeros(20)
        p[INDEX] = [float(v) for v in z[:6]]
        # Euclidean projection on the probability simplex of the first mark.
        order = np.sort(p[INDEX])[::-1]
        delta = np.max((np.cumsum(order) - 1) / np.arange(1, 7))
        p[INDEX] = np.maximum(p[INDEX] - delta, 0)
        assert abs(p.sum() - 1) < 1e-12
        forecast.append(law * p[:, None, None, None])
    tv = lambda a, b: float(abs(a - b).sum() / 2)
    return {
        "trials": path["trials"],
        "nonempty": int(np.count_nonzero(n)),
        "cells": int(n.size),
        "cross_tv": tv(*forecast),
        "tv_to_counts": [tv(p, measured) for p in forecast],
    }


def adaptive(steps, solutions):
    # A numerical forecast with certified linear scores. No joint
    # outcome counts from this particular instrument were collected.
    def mask(site):
        return np.diag([int(site not in w) for w in d.ORD])

    A, E = map(mask, ANCHORS)
    U = np.asarray(steps[1], complex)
    I = np.eye(20)
    values = []
    for k, left in enumerate((A, I - A)):
        for right in (E, I - E):
            branch = (right @ np.asarray(steps[k + 1], complex) @ left @ U)[:, INDEX]
            effect = coordinates(acb_mat((branch.conj().T @ branch).tolist()))
            values.append(
                [
                    float(sum(v * w for v, w in zip(z, effect, strict=True)))
                    for z in solutions
                ]
            )
    tv = float(abs(np.diff(values, axis=1)).sum() / 2)
    return {
        "scope": "Predicted branches only. Read A at cycle one, wait one more cycle on yes and two on no, then read E.",
        "yy_yn_ny_nn": values,
        "tv": tv,
    }


def report():
    source, trial, local = d.panels()
    path = json.loads(paths.INPUT.read_bytes())
    assert path["colour_sha256"] == digest(d.HELD)
    assert json.loads(d.HELD.read_bytes())["pair_clock_source_sha256"] == digest(
        d.LOCAL
    )
    assert path["manifest_sha256"] == source["manifest_sha256"]
    assert path["guide"] == source["guide"]
    assert d.bridge(source) == [7, 5, 3, 1]
    assert len(PAIRS) == 6
    with ctx.workprec(192):
        steps = d.series(d.transfer(trial["schedule"]))
        own = []
        errors = []
        inputs = []
        rows = []
        for panel, site, floor in zip(local["panels"], ANCHORS, FLOORS, strict=True):
            assert panel["home"] == source["guide"][site]
            x, r = fit(panel, site, floor, local, steps)
            private, e, detail = private_fit(panel, local["reference_tag"], site, steps)
            own.append(private)
            errors.append(e)
            r.update(detail)
            inputs.append(x)
            rows.append(r)
        assert rows[0]["tags"] == rows[1]["tags"]
        gap = sum((x - y) ** 2 for x, y in zip(*inputs, strict=True)).sqrt()
        event = arb(6).sqrt() * gap / 2
        private_gap = sum((x - y) ** 2 for x, y in zip(*own, strict=True)).sqrt()
        own_radius = arb(20).sqrt() / 2 * (sum(errors) + private_gap)
        assert own_radius < arb(".015")
        stats = histories(path, steps, rows[0]["tags"], inputs)
        shots = arb(local["shots"])
        tail = (
            576 * (-2 * shots * arb("2e-7") ** 2).exp()
            + 2 * (-shots * arb("1e-13")).exp()
        )
        return {
            "source": {
                k: source[k]
                for k in ("release", "run", "seed", "guide", "manifest_sha256")
            },
            "inputs": {
                p.name: digest(p)
                for p in (
                    d.LOCAL,
                    HERE / "free_pair.json",
                    HERE / "opening.json",
                    paths.INPUT,
                    d.HELD,
                )
            },
            "scope": "Internal ABCDE comparisons with the same calibrated future operations. Own-support and pooled bilateral checks separated. No human laboratory data.",
            "scan_shots": local["shots"],
            "scan_tag": local["reference_tag"],
            "support": PAIRS,
            "panels": rows,
            "sampling_failure": upper(tail),
            "fit_distance": upper(gap),
            "event_fit_gap": upper(event),
            "own_support_only": {
                "frobenius_gap": upper(private_gap),
                "any_event_difference": upper(own_radius),
            },
            "calibrated_support": budget(event, arb(0)),
            "both_support_tests": budget(event, arb("1.04e-11")),
            "adaptive": adaptive(steps, inputs),
            "held_history": stats,
        }


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
