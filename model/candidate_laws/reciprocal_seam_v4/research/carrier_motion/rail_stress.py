"""Axial work and an independent line-ratio control on the six-positive return."""

import json
from fractions import Fraction as F
from itertools import product
from math import acos, pi, sin, sqrt

import numpy as np

from ...charts import pulse
from ...dynamics import Sector
from ...openwave.row_26 import free_return as fr
from .flight import spectrum
from .registration import HERE, digest

ORDER = "GABCDEHJKLF"
C = 1 / sqrt(5)
U = sqrt((1 + C) / 2)
CONTROL = [
    (1597177432, 1597177435, -2),
    (1597177765, 1597177773, 3),
    (1597177412, 1597177456, 1),
    (1597177408, 1597177411, 1),
]
GRID = 10**7


def lines(edge, labels, E):
    model = Sector([edge], {k: labels[k] for k in edge}, [int(E[edge])])
    assert E[edge].denominator == 1
    n = int(model.swaps[0, 0])
    assert n != 0
    return [round(abs(model.evolve(j)[n]) ** 2 * GRID) for j in range(1, 4)]


def decode(raw):
    p, q, r = [v / GRID for v in raw]
    omega = acos(sqrt(q / (4 * p)))
    A = 4 * p * p / (4 * p - q)
    return omega, A, abs(r - (q - p) ** 2 / p)


def rates(raw):
    de, dl, bc = [decode(raw[key]) for key in ["DE", "DL", "BC"]]
    # On the positive branch, the DE detuning determines launch e independently of work.
    estimated = 108 * sqrt(de[0] ** 2 - dl[0] ** 2) + 0.5
    e = round(estimated)
    w = sqrt(dl[0] ** 2 + ((e + 2) / 27) ** 2)
    pred = [(dl[0] * sin(j * w) / w) ** 2 for j in range(1, 4)]
    return {
        "inferred_flux": e,
        "continuous_estimate": round(estimated, 8),
        "held_BC_error": round(
            max(abs(v - u / GRID) for v, u in zip(pred, raw["BC"], strict=True)), 10
        ),
        "D_ratio": round(de[0] / dl[0], 9),
        "D_corrected": round(de[0] * sqrt(de[1]) / (dl[0] * sqrt(dl[1])), 9),
        "max_held_error": round(max(de[2], dl[2], bc[2]), 10),
    }


def control():
    p = fr.launch(0)[0]
    g = p.chart
    h = p.faces["homes"]
    faces = [(g.face(a, b), n) for a, b, n in CONTROL]
    ans = {}
    for key in ["BK", "DL", "BC", "DE"]:
        a, b = [h[x] for x in key]
        ans[key] = [
            str(sum(n * r.get(j, 0) for j, n in faces)) for r in g.series((a, b), 2)
        ]
    return ans


def probe(rail, names, labels):
    # The six positives in the release are all label 1. Only the terminal
    # analyser is varied. Its reference settings read twelve polarizations.
    H = rail["guide"]
    ports = {}
    for i, j, p, q, _ in rail["edges"]:
        a, b = ORDER[i], ORDER[j]
        ports[a + b], ports[b + a] = p, q
    P = spectrum()
    states = np.array([pulse(i, pi / 2)[:3, 0] for i in range(12)])
    ans = {}
    for k in names:
        if labels[H[ORDER.index(k[0])]] != 1:
            raise ValueError("no positive at the analyser")
        R = P[ports[k]]
        p = np.einsum("ai,ij,aj->a", states.conj(), R, states).real
        m = np.einsum("ai,ij,aj->a", states.conj(), R.conj(), states).real
        assert np.min(1 - p - m) > -1e-12
        ans[k] = np.rint(GRID * (p - m)).astype(int).tolist()
    return ans


def bank():
    P = spectrum()
    V = np.array([np.array([1, 0, 0]) + (1j - 1) * P[k, :, 0] for k in range(12)])
    response = np.einsum("ai,kij,aj->ak", V.conj(), P - P.conj(), V).real
    gram = np.einsum("aij,kji->ak", P, P - P.conj()).real
    return response, gram


def survey(raw, continuous=False):
    # Only settings 5,6,7 are supplied for identification. No site assignments.
    response, gram = bank()
    data = response[5:8]
    M = np.linalg.pinv(data).T @ gram / 2

    def row(v):
        y = np.array(v) / GRID
        if continuous:
            return y[5:8] @ M
        match = np.flatnonzero(abs(data - y[5:8, None]).max(axis=0) <= 0.51 / GRID)
        if len(match) != 1:
            raise ValueError("unresolved directional contrast")
        k = int(match[0])
        if max(abs(response[:, k] - y)) > 0.51 / GRID:
            raise ValueError("held polarimeter mismatch")
        return gram[k] / 2

    return project({k: row(v) for k, v in raw.items()})


def project(d):
    axis = d["CD"] - d["CB"]
    axis /= np.linalg.norm(axis)
    x = {k: v @ axis for k, v in d.items()}
    b = x["AB"] - x["AG"]
    e = b + x["CD"] - x["CB"]
    k = b + (x["BK"] if "BK" in x else -x["KB"])
    l = e + (x["DL"] if "DL" in x else -x["LD"])
    return np.array([b, k, e, l])


def challenge(t, s, reference):
    extra = [(a, b, n * (s - t)) for a, b, n in CONTROL]
    p, state = fr.launch(t, extra)
    g = p.chart
    H = p.faces["homes"]
    assert reference["guide"] == [H[k] for k in ORDER]
    start = {H[k]: v for k, v in zip(ORDER, fr.TYPES, strict=True)}
    labels = start.copy()
    fr.check_charges(state[0], labels)
    raw = {
        key: lines(tuple(H[z] for z in key), labels, state[0])
        for key in ["DE", "DL", "BC"]
    }
    # The co-located line comparison is on launch copies, before the field writes.
    assert state[0][H["B"], H["C"]] == state[0][H["D"], H["E"]] == 8 + s
    parked = state
    ga = fr.outside.LINKS[0]
    assert ga == (H["G"], H["A"])
    blank = []
    rows = []
    angles = []
    for stage in range(3):
        current = ["AG", "AB", "CB", "CD"] + (
            ["BK", "LD"] if stage == 1 else ["KB", "DL"]
        )
        angles.append(probe(reference, current, labels))
        if stage == 2:
            break
        old, _ = state
        E, z = fr.balance.step(g, state)
        prev = parked[0][ga]
        parked = fr.balance.step(g, parked)
        blank.append(str(parked[0][ga] - prev))
        out = E.copy()
        assert [E[k] for k in p.pairs] == [(-1) ** stage * i for i in [-2, 2]]
        for k in p.pairs:
            fr.release(p, k, out, labels)
        fr.check_charges(out, labels)
        state = out, z
        rows.append([out[k] - old[k] for k in fr.outside.LINKS])
    assert start == labels
    j, k, x, y = p.infer(rows)
    assert (j, k, x, y) == (4, -4, t, 0)
    a, b = fr.pw.CHI * j * x, fr.pw.CHI * k * y
    W, pulse = fr.outside.prices((j, k, x, y))
    assert a + b == W == F(t, 27) and b == 0 and pulse == F(8, 81)
    # Compare the entire two-write material versus parked field difference.
    active = state[0]
    sham = parked[0]
    pairs = sorted(k for k in set(active) | set(sham) if k[0] < k[1])
    diff = [
        [*k, str(active.get(k, 0) - sham.get(k, 0))]
        for k in pairs
        if active.get(k, 0) != sham.get(k, 0)
    ]
    assert all(F(v).denominator != 1 for _, _, v in diff)
    X = survey(angles[0])
    moment = (X[0] - 3 * U) * float(a) + (X[2] - 3 * U) * float(b)
    return (
        {
            "t": t,
            "s": s,
            "parked_GA": blank,
            "launch_lines": raw,
            "comparison": rates(raw),
            "outside": [list(map(str, r)) for r in rows],
            "inferred": list(map(str, (j, k, x, y))),
            "work": str(W),
            "pulse": str(pulse),
            "first_moment_in_u": str(-W),
            "first_moment": round(float(moment), 12),
        },
        angles,
        diff,
    )


def screen(rows):
    words = []
    first = set()
    subtracted = set()
    for r in rows:
        t, s = r["t"], r["s"]
        u, v = [F(z[0]) for z in r["outside"]]
        x, y = map(F, r["parked_GA"])
        assert x == u == F(-61 - 63 * t + 11 * s, 9)
        assert v - y == F(-4, 9)
        first.add(u)
        words.extend([(u, v), (x, y)])
        subtracted.add((u - x, v - y))

    def gap(a):
        return str(
            min(
                max(abs(x - y) for x, y in zip(v, w, strict=True))
                for i, v in enumerate(a)
                for w in a[i + 1 :]
            )
        )

    ratios = [(v / u,) for u, v in words]
    return {
        "preparations": len(first),
        "including_parked": len(set(words)),
        "active_minus_parked": len(subtracted),
        "first_gap": gap([(v,) for v in first]),
        "two_increment_gap": gap(words),
        "ratio_gap": gap(ratios),
    }


def make():
    path = HERE / "rail_signals.json"
    reg = json.loads(path.read_text())
    source = json.loads(fr.OUT.read_text())
    rows = []
    common = None
    for t, s in product((-1, 0, 1), repeat=2):
        r, ang, delta = challenge(t, s, reg)
        if s == t:
            ref = source["cases"][t + 1]
            assert r["outside"] == ref["increments"]
            assert r["work"] == ref["work"]
        rows.append(r)
        if common is None:
            common = (ang, delta)
        assert common == (ang, delta)
    X = np.stack([survey(o) for o in ang])
    continuous = np.stack([survey(o, True) for o in ang])
    response, gram = bank()
    data = response[5:8]
    separation = min(
        max(abs(a - b)) for i, a in enumerate(data.T) for b in data.T[i + 1 :]
    )
    dual = np.linalg.pinv(data).T @ gram / 2
    np.testing.assert_allclose(data.T @ dual, gram / 2, atol=1e-12)
    np.testing.assert_allclose(
        X, np.tile(np.array([2, 2, 4, 4]) * U, (3, 1)), atol=1e-12, rtol=0
    )
    for s in (-1, 0, 1):
        v = [row for row in rows if row["s"] == s]
        assert all(o["launch_lines"] == v[0]["launch_lines"] for o in v)
    return {
        "source": {k: reg[k] for k in ["release", "run", "seed", "manifest_sha256"]},
        "inputs": {p.name: digest(p) for p in [path, fr.OUT]},
        "scope": "2a to 2b. Six positives. Terminal trit analyses on stopped copies, two local launch lines and held BC, matched field and material appointments. Fixed contact units.",
        "control_circulations": [list(d) for d in CONTROL],
        "control_response": control(),
        "grid": GRID,
        "trits": ang,
        "panel_check": {
            "min_separation": round(float(separation), 9),
            "dual_norm": round(float(np.linalg.norm(dual, 2)), 9),
            "continuous_error": round(float(abs(continuous - X).max()), 12),
        },
        "X_BKDL": X.round(12).tolist(),
        "after_return_changed_links": delta,
        "GA_screen": screen(rows),
        "settings": rows,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2, allow_nan=False))
