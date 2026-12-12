"""Two-copy field write. Exact seam readback and a separate full-mode pilot."""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from types import SimpleNamespace
from itertools import product
from math import ceil, log
import json
import os
import numpy as np
from scipy.sparse import csr_matrix

from ....electric import swap_term
from ..quantum_words import measure as loop, survey
from ..vacuum_balance import measure as pilot

HERE = Path(__file__).resolve().parent
LDC = Path(os.environ.get("OPH_COLLIDER", pilot.LDC))
RAW = HERE.parent / "quantum_words/ports.json"
REFERENCE = json.loads((RAW.parent / "readings.json").read_bytes())
TRIALS = 320
FLOOR = F(3, 100)
KAPPA = 18


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def shift():
    m = loop.previous
    assert digest(m.RAW) == survey.PRIOR["material_sha256"]
    graph, seams, rings, rim, inc, k, _ = m.survey(json.loads(m.RAW.read_text()))
    stock, field = m.calibration(graph, seams, rings, rim, inc, k)
    first = m.HOMES[0]
    second = rings[0][(rings[0].index(first) + 1) % 6]
    assert first < second and second in graph[first].values()
    before = field.get((first, second), 0)
    x, y = stock[first], stock[second]
    turn = swap_term(x, y, before)
    back = swap_term(turn.left, turn.right, turn.flux)
    assert (back.left, back.right, back.flux) == (x, y, before)
    assert swap_term(y, x, -before).flux == -turn.flux
    assert turn.amplitude == back.amplitude == 1
    return (first, second), int(turn.flux - before)


def response(C, corners, edge, current):
    """E outward at the transmitting end. A fresh comparison for each delay."""
    t = LDC / "science/sphere_light/light.py"
    assert digest(t) == REFERENCE["engines"]["sphere_light/light.py"]
    g = loop.load(t)
    calendar = g.Stepper(
        SimpleNamespace(C=csr_matrix(C), area=lambda _: np.array(corners) / 6)
    )
    assert calendar.h == 1 / 3 and calendar.bound <= 12 + 1e-12
    p = np.zeros(len(C), dtype=object)
    p[edge] = F(current)
    v = p.copy()
    B = np.array([F(0)] * len(corners), dtype=object)
    inv = np.array([F(6, int(n)) for n in corners])
    mat = C.astype(object)
    e, b = v.astype(float), np.zeros(len(B))
    readings = []
    for _ in range(8):
        np.testing.assert_allclose(e, v.astype(float), rtol=0, atol=1e-12)
        readings.append(v[edge])
        B -= inv * (mat.T @ v) / 3
        v += mat @ B / 3
        calendar.step(e, b)
    return readings


def phase(readings, current, dwell):
    # Period m=dwell+1, last occupied tick before undo at d.
    d = dwell
    m = d + 1
    return F(current, 3 * KAPPA) * (sum(readings[m : m + d]) - sum(readings[m - d : m]))


def independent_phase(C, corners, j, current, d):
    """Use only the transverse field of a *returned* stock, in rational coordinates."""
    C = C.astype(object)
    A = np.array([F(6, int(k)) for k in corners])

    def free(q, phi, include=0):
        nxt = phi - (C.T @ (C @ q) + include * C[j]) / 3
        return q + A * nxt / 3, nxt

    q, phi = np.array([F(0)] * len(A)), np.array([F(0)] * len(A))
    for _ in range(d):
        q, phi = free(q, phi, F(current))
    # At the undo, all divergence has returned. The last free step is common.
    x, y = q, phi
    for _ in range(d + 1):
        x, y = free(x, y)
    return (q @ y - phi @ x) / KAPPA


def budget(w):
    drop = w / (2 + 3 * w)

    def enough(n):
        return (1 - drop) ** n < F(1, 100)

    est = ceil(log(0.01) / log(1 - float(drop)))
    assert enough(est) and not enough(est - 1)
    return est


def access(readings):
    j0 = F(9)
    j1 = 9 * (j0 - 3 * readings[1])
    j2 = 81 * (3 * readings[2] - j0 + j1 / 3)
    assert 3 * readings[0] == j0 and j1 == F(27, 2) and j2 == F(189, 2)
    lo, hi = F(7, 400), F(1, 24)
    t = j2 / j1
    assert (j1 / 324) ** 2 > lo**2 * t * (1 - t / 36)
    assert j0 * j1 * F(3, 2) == hi**2 * 324**2
    y = F(3, 11)
    assert 1 - y + y**2 / 2 - y**3 / 6 > F(3, 4)

    def separation(m):
        return (
            F(314, 1000) * (3 * m - 27 * m * m)
            - F(12444, 10**6)
            - F(3, 8) * 91 * m * m / 8
        )

    gaps = [separation(x) for x in (lo, hi)]
    assert min(gaps) > F(138, 10**6)
    return dict(
        moments=list(map(str, (j0, j1, j2))),
        norm_squared=list(map(str, (lo, hi))),
        endpoint_gaps=list(map(str, gaps)),
        single_copy_error_strictly_above=0.010404,
    )


def stream():
    # ln 2 = 2 atanh(1/3). Positive omitted terms.
    lower = 2 * sum(F(1, (2 * i + 1) * 3 ** (2 * i + 1)) for i in range(4))
    owners = 20 * 4**202
    letters = ceil(F(59, 100) * 2 * owners)
    assert lower > F(693, 1000)
    assert letters * F(693, 1000) > 2 * owners * F("1.6309682414") / 4
    pairs = 20_100
    failure = letters * F(206, 209) ** pairs
    assert failure < F(13, 10000)
    return dict(
        owners=owners,
        retained_signs=letters,
        pairs_per_sign=pairs,
        appointments=4 * pairs * letters,
        whole_message_failure_upper=ceil(failure * 10**9) / 10**9,
    )


def registered():
    assert digest(RAW) == REFERENCE["survey_sha256"]
    meta = json.loads(RAW.read_bytes())
    assert meta["manifests"] == REFERENCE["manifests"]
    cols, corners, depth = survey.restore()
    edges = sorted(set.union(*(set(col) for col in cols)))
    C = np.array([[col.get(e, 0) for col in cols] for e in edges])
    pair, current = shift()
    i = edges.index(pair)
    faces = np.flatnonzero(C[i])
    assert len(faces) == 2 and max(depth[f] for f in faces) == 1
    assert current == 3 and survey.DEPTH == 4
    readings = response(C, corners, i, current)
    assert readings[:3] == [3, F(5, 2), F(17, 9)]
    results = []
    # A return of degree <=7 uses at most 6 walks on faces. Exiting
    # depth 4 from the farther incident face and returning costs >=8.
    for d in range(4):
        r = phase(readings, current, d)
        assert r == independent_phase(C, corners, i, current, d)
        assert abs(r) < 1
        w = abs(r) - abs(r) ** 3 / 6
        results.append(
            dict(away=d, angle=str(r), pairs_sufficient=budget(w) if d else None)
        )
    assert results[1]["angle"] == "-11/324"
    a = F(11, 324)
    assert a - a**3 / 6 > F(3394, 100000) > FLOOR
    # For the second sign, norm m of the excursion displacement squared
    # is at most sqrt(18)/36 < .118, hence visibility exp(-m) > 1-.118.
    assert F(118, 1000) ** 2 * 36**2 > 18
    assert (1 - F(118, 1000)) * F(3394, 100000) > F(299, 10000)
    fail = (1 - FLOOR / (2 + 3 * FLOOR)) ** TRIALS
    assert fail < F(98, 10000)
    return dict(
        release=REFERENCE["release"],
        manifests=meta["manifests"],
        port_sha256=digest(RAW),
        surveyed=len(meta["rows"]),
        endpoints=pair,
        incident_corners=[corners[j] for j in faces],
        reciprocal_field_changes=[[str(x), str(-x)] for x in readings],
        comparisons=results,
        phase_sine_floor=str(FLOOR),
        first_quadrature_min_abs=0.0299,
        attempt_pairs=TRIALS,
        appointments=TRIALS * 4,
        failure_upper=ceil(fail * 10**10) / 10**10,
        pairs_sufficient_at_floor=budget(FLOOR),
        marked_odd_upper=0.5,
        access=access(readings),
        continuing_register=stream(),
        unmarked_recovery_lower=0.9902,
    )


def overlap(a, b):
    return np.exp(np.vdot(a, b) - 0.5 * (np.vdot(a, a) + np.vdot(b, b)))


def read_swap(paths):
    norm = 0j
    exchange = 0j
    for u, v in product(paths, repeat=2):
        a, b = u[1], v[1]
        wt = u[0].conjugate() * v[0]
        norm += wt * overlap(a, b)
        exchange += wt * overlap(a, b[::-1])
    assert abs(norm.imag) + abs(exchange.imag) < 1e-11
    return np.real(norm), np.real(exchange)


def detection(x, r):
    """Explicit sum over both assignments at each bright result. No receiver transcript."""
    # We work at attempt ends in the frame of the common idle evolution.
    blank = np.zeros((2, len(x)), complex)
    pair = np.stack((x, blank[1]))

    def step(paths, sign):
        for a, b in paths:
            previous = b * r
            for c, t in ((pair, 1), (pair[::-1], sign)):
                # D(c)|v> = exp(i Im(v* c)) |v+c>
                yield a * t / 2 * np.exp(1j * np.vdot(previous, c).imag), previous + c

    result = []
    paths = [(1.0, blank)]
    lost = 0
    for n in range(1, 5):
        dark = list(step(paths, -1))
        paths = list(step(paths, 1))
        p, s = read_swap(paths)
        q, t = read_swap(dark)
        assert abs(q + t) + abs(p - s) + abs(p + q + lost - 1) < 1e-10
        # Wait different numbers of identical free periods on branches
        # that finish early. Check the same receiver after many more.
        later = [(a, b * r ** (100 + 4 - n)) for a, b in dark]
        np.testing.assert_allclose(read_swap(later), (q, -q), atol=1e-11, rtol=0)
        lost += q
        result.append([n, round(float(q), 10), round(float(lost), 10)])
    # Unsigned recording of which arm. Mix over all four-step words.
    marked = []
    for turns in product((0, 1), repeat=4):
        word = blank.copy()
        for u in turns:
            word *= r
            word[u] += x
        marked.append(0.5 * (1 - abs(overlap(word[0], word[1])) ** 2))
    # Change only one clock after the first dark. The *relative* delay
    # is one attempt period, not an unknown common delay.
    single = list(step([(1.0, blank)], -1))
    delay = [(a, b * np.stack((r, np.ones_like(r)))) for a, b in single]
    norm, ex = read_swap(delay)
    late = 0.5 * (1 - ex / norm)
    return dict(
        first_dark_and_cumulative=result,
        marked_odd=round(float(np.mean(marked)), 10),
        first_dark_odd_with_skew=round(float(late), 10),
    )


def small():
    chart, pairs, model, source = pilot.chart_and_pairs(LDC)
    field = model.Field(chart)
    record = []
    for contact in pairs:
        i = contact["seam"]
        read = response(chart.C.toarray().astype(int), chart.corners, i, 3)
        ang = phase(read, 3, 1)
        p = field.kick(i)
        c = field.mode_kick(p)
        z = c / field.w * (field.Om - 1j * field.w / 6) / np.sqrt(2 * KAPPA * field.Om)
        u = np.exp(-1j * field.phi)
        x = u * (u - 1) * z
        r = u**2
        # Signed overlap of the two alternatives of a second controlled trip.
        # Previous trip in the left copy or in the right.
        meas = []
        for a, b in ((x * r, x * 0), (x * 0, x * r)):
            arm0 = np.stack((a + x, b))
            arm1 = np.stack((a, b + x))
            # <right trip|left trip>
            f = overlap(arm1, arm0) * np.exp(1j * (np.vdot(a, x) - np.vdot(b, x)).imag)
            meas.append(f)
        assert abs(meas[0] - meas[1].conjugate()) < 1e-12
        assert abs(np.angle(meas[0]) + float(ang)) < 1e-12
        out = detection(x, r)
        assert out["marked_odd"] <= 0.5
        assert out["first_dark_odd_with_skew"] < 0.99
        record.append(
            dict(
                owners=contact["owners"],
                rank=contact["rank"],
                first_three=[str(v) for v in read[:3]],
                angle=str(ang),
                second_probe_xy=[
                    [round(float(v.real), 10), round(float(v.imag), 10)] for v in meas
                ],
                **out,
            )
        )
    return dict(source=source, receivers=record)


def run():
    return dict(registered=registered(), full_sphere_check=small())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with checks enabled")
    print(json.dumps(run(), indent=2))
