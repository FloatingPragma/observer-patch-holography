"""Detect an unknown transfer from one incident link with an added coherent memory."""

from fractions import Fraction as Q
from itertools import product
import json
from math import sin
from pathlib import Path

import numpy as np
import sympy as sy

from .. import read as clock
from ......record_ball.recovery.vacuum.ray.first import read as first

HERE = Path(__file__).resolve().parent
G = first.ground
R = G.ray
SOURCES = G.SOURCES
WORDS = tuple(product((0, 1), repeat=6))


def kernel(p):
    # Increasing powers of delay. z^25 p(18-9(z+1/z)) with positive leading term.
    x = [-9, 18, -9]
    a = [1]
    for v in p.all_coeffs()[1:]:
        a = list(np.convolve(np.array(a, dtype=object), x))
        a[len(a) // 2] += int(v)
    d = [-int(v) for v in a]
    assert d == d[::-1] and d[0] == 9**25
    assert sum(d) == -p.eval(0) > 0
    return d


def crossed(c, j, weights, initial):
    # Backpropagate the generator to the appointment at age zero.
    # E_0 includes any instantaneous launched transfer.
    e = sy.zeros(c.rows, 1)
    b = sy.zeros(c.cols, 1)
    rows = []
    for k, a in enumerate(weights):
        if k:
            b += c.T * e / 3
            e -= c * b / 3
        e[j] += a
        rows.append((e, b))
        e, b = e.copy(), b.copy()
    whole = rows[-1]
    if initial:
        assert whole[0].is_zero_matrix and whole[1].is_zero_matrix
    return rows


def codes(c, j, sources, d):
    w = [x - y for x, y in zip(d + [0], [0] + d, strict=True)]
    rows = crossed(c, j, w, True)
    # For a release at zero, the partial pullback at age n uses times 0…n only.
    words = []
    for src in sources:
        i = src["edge"]
        values = [e[i] * int(src["nonzero"]) for e, _ in rows]
        assert all(v.is_integer for v in values)
        words.append([int(v) for v in values])
    # D alone resolves the conserved part. The last tap can use E_-1 from E_0 and B_0.
    # The closed form of the longitudinal response uses D rather than its difference.
    e, b = crossed(c, j, d, False)[-1]
    assert b.is_zero_matrix and (c.T * e).is_zero_matrix
    x = sy.eye(c.rows)[:, j]
    assert e == sum(d) * (x - c * (c.T * c).inv() * c.T * x)
    assert e[j] != 0
    totals = [int(e[t["edge"]] * t["nonzero"]) for t in sources]
    assert totals == list(map(sum, words))
    modulus = next(
        m
        for m in range(2, 100)
        if all((x % m != 0) == (i == 71) for i, x in zip(SOURCES, totals, strict=True))
    )
    for bits in WORDS:
        assert (
            sum(x * y for x, y in zip(totals, bits, strict=True)) % modulus
            == totals[2] * bits[2] % modulus
        )
    return w, rows, words, totals, modulus


def diagnoses(words, shot):
    # The receiver gets a continuous binary stream. Start the decoder on its first one.
    traces = {}
    for bits in WORDS:
        s = "".join(
            str(sum(i * v for i, v in zip(bits, row, strict=True)) % 2)
            for row in zip(*words, strict=True)
        )
        if "1" in s:
            t = s.index("1")
            traces[bits] = (t, s[t:] + "0" * len(s))
        else:
            assert bits[2:] == (0, 0, 0, 0)
    assert len(traces) == 60

    def decide(k, all_bits):
        _, z = traces[k]
        for n in range(1, len(words[0]) + 1):
            rivals = {
                ((i[2:] if all_bits else i[2]), a)
                for i, (a, v) in traces.items()
                if v[:n] == z[:n]
            }
            if len(rivals) == 1:
                return n
        raise AssertionError("indistinguishable streams")

    n = decide(shot, False)
    age, out = traces[shot]
    return dict(
        first=age,
        prefix=out[:n],
        bits_to_source=n,
        source_known_at=age + n - 1,
        live_decision_ages=sorted(
            {a + decide(k, False) - 1 for k, (a, _) in traces.items() if k[2]}
        ),
        bits_to_four=decide(shot, True),
        worst_bits=max(decide(k, True) for k in traces),
    )


def assay(lead, j):
    # A fixed quadrature meter in the negative home sector. Retain both plus readings.
    phi = Q(2, 27) * lead
    port = clock.pulse
    u = np.array([1, 1], complex) / np.sqrt(2)
    probabilities = np.zeros((2, 2))
    for i, phase in enumerate([0, float(phi)]):
        for k, s in enumerate([1, -1]):
            # Probability of + on each of the two opposite phase arms.
            probabilities[i, k] = (
                abs(np.vdot(u, np.array([1, np.exp(1j * s * phase)]) * u)) ** 2
            )
    survive = np.prod(probabilities, axis=1)
    weight = survive.sum() / 2
    x = (survive[0] - survive[1]) / survive.sum()
    r = 1 - sin(float(phi) / 2) ** 2
    assert abs(weight - (1 + r * r) / 2) < 1e-14
    assert abs(x - (1 - r * r) / (1 + r * r)) < 1e-14
    target = next(
        b
        for b in json.loads((port.HERE / "record.json").read_bytes())["stations"]
        if b["edge"] == j
    )
    assert abs(abs(float(phi)) - target["h"]) < 1e-12
    assert abs(x - target["second"]) < 1e-14
    return dict(
        field=str(lead), phase=str(phi), sign=round(x, 13), retained=round(weight, 13)
    )


def record():
    chart = R.marker.FIELD / "manifest.json"
    cat = json.loads(R.marker.CAT.read_bytes())
    assert R.marker.digest(chart) == cat["chart_sha256"]
    src = json.loads(R.MODES.read_bytes())["sharp"]["strict_seams"]
    assert [s["edge"] for s in src] == SOURCES
    shot = tuple(int(s["archived"] != 0) for s in src)
    old = json.loads((first.HERE / "record.json").read_bytes())
    edges, loops, incidence = G.setup()
    c = sy.Matrix(incidence.tolist())
    p = first.frequency(c.T * c, 6)
    assert p == first.frequency(c.T * c, 0) and p.degree() == 25
    d = kernel(p)
    reports = []
    for station in old["receivers"]:
        j, f = station["seam"], station["face"]
        _, t, _ = first.lab(c, edges, loops, station["owner"], f, j, 50)
        w, rows, words, coeffs, m = codes(c, j, src, d)
        assert t == station["first"]
        info = diagnoses(words, shot)
        assert info["first"] == t
        raw = sum(bit * s[t] for bit, s in zip(shot, words, strict=True))
        assert raw == words[2][t] and raw % 2
        lead = Q(raw, d[0])
        assert lead == Q(station["oriented_change"])
        assert all(row[0][71] == 0 for row in rows[:t])
        assert (
            rows[t][0][71] == d[0] * sy.Rational(lead.numerator, lead.denominator) / -3
        )
        # Displacement of source 71 before release, in units of pi for a parity tap.
        # The first arriving row fixes this reaction for any local phase sum
        # cancelling homogeneous inputs. Earlier taps have zero bracket there.
        base = crossed(c, j, [1] + [0] * t, False)
        assert all(e[71] == 0 and (c[71, :] * b)[0] == 0 for e, b in base[:-1])
        assert -3 * base[-1][0][71] == (c[71, :] * base[-1][1])[0] == lead
        kick = 18 * (c[71, :] * rows[t][1])[0]
        assert kick == 18 * raw
        reports.append(
            dict(
                owner=station["owner"],
                edge=j,
                known_zero_count=len(d) - 2,
                residue=coeffs,
                modulus=m,
                source_residue=coeffs[2] % m,
                codes=["".join(str(x % 2) for x in s) for s in words],
                shot=info,
                front=assay(lead, j),
                source_shift_over_pi=int(kick),
            )
        )
    assert cat["manifest_sha256"] == old["manifest_sha256"]
    return dict(
        release=cat["release"],
        run="level202-r3000",
        manifest=cat["manifest_sha256"],
        chart_sha256=cat["chart_sha256"],
        commands=R.marker.digest(clock.pulse.HERE / "record.json"),
        sources=SOURCES,
        shot=list(shot),
        degree=len(w) - 1,
        leading=d[0],
        largest=max(map(abs, w)),
        reports=reports,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(record(), indent=2))
