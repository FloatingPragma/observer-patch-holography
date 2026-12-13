"""Can an ordinary charged launch set a work scale between two readings?"""

from argparse import ArgumentParser
from fractions import Fraction
import json
from pathlib import Path

import networkx as nx
import numpy as np

from ....electric import repair_terms, swap_term
from ...row_04.quantum_flight.launch import Field
from ..charged_standard.study import Meter, standards, unit
from ..phase_scale import study as prev

from ...check_readings import check

TOL = {
    k: 50
    for k in "bills line predicted total two tail sharp phase vacuum half samples echo prediction measured read pole correction error pilot price".split()
}


FILE = Path(__file__).with_name("result.json")
src, pp, U = prev.src, prev.pp, prev.U
N = 4096
RATES = (60, 125, 200, 300, 320, 400)
AGES = (0, 1, 13, 100, 200, 300)
STRIDES = (1, 2)


def census(graph, m):
    resistance, centers, winning = standards(graph, m)
    assert len(centers) == 53 and len(winning) == 4
    # A holder with a colour cannot be the vacancy of a strict opening.
    assert all(len(repair_terms(6, c)) == 1 for c in (1, 2, 3))
    poses = [(h, x, sorted(set(graph[h]) - {x} | {y})) for h, x, y in winning]
    assert poses[0] == (9, 37, [6, 11, 78])
    poses.append((9, 37, [6, 11, 20]))
    return (3 + resistance) / 18, poses


def compare(f, m, h, x, tips):
    e = f.edges.index(tuple(sorted((h, x))))
    direction = 1 if x > h else -1
    q = sum(unit(i) for i in tips) - 3 * unit(h)
    r = q + 3 * (unit(h) - unit(x))
    assert len(set(tips + [h, x])) == 5
    w, v = (Fraction(int(z @ m.exact @ z), 18 * m.den) for z in (q, r))
    gap = float(v - w)

    def sharp(z, a, b):
        j = swap_term(a, b).flux
        mean = float((m.exact[h] - m.exact[x]) @ z) / m.den
        return (2 * j * mean + j * j) / 18

    forward, reverse = sharp(q, 5, 4), sharp(r, 4, 5)
    g = (forward - reverse) / 12
    assert abs(6 * g - gap) < 1e-13
    d = direction * swap_term(5, 4).flux * f.write[:, e]
    p = abs(d) ** 2
    E = 2 * f.nu
    Z = np.exp(-sum(p))
    assert abs(gap + p @ E - forward) < 1e-13
    # Orthogonal blank, stay and move flags of the unmasked c1 adjoint.
    col = repair_terms(6, 0)
    assert [(j.collar[0], j.flux, float(j.amplitude)) for j in col] == [
        (0, 3, 0.5),
        (0, 0, -0.5),
        (1, 3, 0.5),
        (1, 0, -0.5),
    ]
    age = np.arange(N + 1)
    R = f.phase[:, None] ** age
    z = np.exp(-1j * gap / 6 * age)
    fringe = z * np.exp(p @ (R - 1))
    C = ((gap + (p * E) @ R) * fringe).real
    B = (p * E) @ abs(R - 1) ** 2
    marked = 3 * B / 8 + forward / 4
    ordinary = marked - C / 4
    # Direct moved and empty amplitude, including both flags of the private coin.
    empty = abs(np.sqrt(Z / 8) * (1 - z)) ** 2
    moved = (1 - fringe.real) / 4
    assert np.all(empty <= moved + 1e-12)
    assert abs(ordinary[0]) < 1e-13 and min(ordinary) > -1e-13
    # First erase the stationary clock only. Then test a different control,
    # reversing the nonempty sign every count in the moved arm.
    frozen = marked - ((gap + (p * E) @ R) * (fringe / z)).real / 4
    switched = ordinary.copy()
    switched[1::2] += (C[1::2] - gap * Z * z.real[1::2]) / 2
    # Reversing just the vacuum-to-one link changes the kick at undo.
    switched[1::2] += 1.5 * Z * ((p * E) @ R[:, 1::2]).real
    assert abs(switched[1] - ordinary[1]) > 0.028
    raw = np.stack([ordinary, marked, moved, empty, switched, frozen])
    bands = []
    for step in STRIDES:
        for rate in RATES:
            s = rate / 1e4
            a = age[::step]
            weight = np.tanh(s * step / 2) * np.exp(-s * a)
            weight[1:] *= 2
            means = raw[:, ::step] @ weight
            pred = np.sinh(s * step / 2) ** 2 / (
                np.sinh(s * step / 2) ** 2 + np.sin(g * step / 2) ** 2
            )
            # Use the *observed* empty report, with a finite tail correction.
            line = weight.sum() - 4 * means[3] / Z
            total = 4 * (means[1] - means[0]) / (gap * Z)
            assert abs(line - pred) < 5e-11

            # One and two quanta by sharp calibration, remainder by positivity.
            def kernel(t):
                return np.sinh(s * step / 2) ** 2 / (
                    np.sinh(s * step / 2) ** 2 + np.sin(t * step / 2) ** 2
                )

            t = g - np.angle(f.phase)
            single = p @ ((1 + E / gap) * kernel(t))
            double = (
                p[:, None]
                * p
                * (1 + (E[:, None] + E) / gap)
                * kernel(t[:, None] + t - g)
            ).sum() / 2
            A = p.sum()
            tail = np.exp(A) - 1 - A - A * A / 2 + (p @ E / gap) * (np.exp(A) - 1 - A)
            assert -3e-10 < total - pred - single - double < tail + 3e-10
            bands.append(
                dict(
                    stride=step,
                    rate=rate,
                    bills=pp(means),
                    line=pp(line),
                    predicted=pp(pred),
                    total=pp(total),
                    two=pp(single + double),
                    tail=pp(tail),
                )
            )
    return dict(
        contact=[h, x],
        tips=tips,
        stationary=list(map(str, [w, v])),
        sharp=pp([forward, reverse]),
        phase=pp(g),
        vacuum=pp(Z),
        half=pp([2 * np.arcsinh(abs(np.sin(b * g / 2))) / b for b in STRIDES]),
        samples=pp(raw[:, AGES].T),
        bands=bands,
    )


def single_count(graph, m, f, rows, delta):
    # A single colour pulse on star 6 instead of a three-unit ordinary birth.
    q = sum(unit(i) for i in graph[6]) - 3 * unit(6)
    assert q[9] == 1 and q[37] == 0
    j = swap_term(1, 4).flux
    r = q + j * (unit(9) - unit(37))

    def sharp(v, k):
        return (k * k + 2 * k * float((m.exact[9] - m.exact[37]) @ v) / m.den) / 18

    control = pp([sharp(q, j), sharp(r, -j)])
    g = (control[0] - control[1]) / (12 * U)
    p = abs(f.write[:, f.edges.index((9, 37))]) ** 2
    slope = float((r @ m.exact @ r - q @ m.exact @ q) / (108 * m.den))
    gates = []
    for age in (100, 300):
        n = np.arange(age - 1, age + 2)
        pulse = np.exp(-1j * slope * n + p @ (f.phase[:, None] ** n - 1))
        reads = pp(np.column_stack((pulse.real, pulse.imag)))
        a, b = np.array(reads).T / U
        wave = ((a + 1j * b) * np.exp(1j * n * g)) ** 9
        assert max(abs(np.angle(wave))) < 0.04
        work = 3j * np.log(wave[2] / wave[0])

        def projected(row):
            gap = (row["sharp"][0] - row["sharp"][1]) / (2 * U)
            return np.real((gap + work) * wave[1] * np.exp(-1j * gap * age / 6))

        forecast = 1 - (projected(rows[-1]) - projected(rows[0])) / delta
        ix = AGES.index(age)
        price = (
            4 * (rows[-1]["samples"][ix][0] - rows[0]["samples"][ix][0]) / (delta * U)
        )
        assert abs(price - forecast) < 2e-9
        gates.append(
            dict(age=age, echo=reads, prediction=pp(forecast), measured=pp(price))
        )
    return dict(star=6, sharp=control, gates=gates)


def crossed(graph, m, f, rows):
    h, x, a, b = 9, 37, 78, 20
    assert a in graph[b] and set([h, x]).isdisjoint([a, b])
    q = unit(6) + unit(11) + unit(a) - 3 * unit(h)

    def swap(z):
        j = swap_term(1, 4).flux
        mean = float((m.exact[a] - m.exact[b]) @ z) / m.den
        return (2 * j * mean + j * j) / 18

    pilot = [swap(q), swap(q + 3 * (unit(h) - unit(x)))]
    delta = pilot[1] - pilot[0]
    assert abs(delta - (rows[-1]["sharp"][0] - rows[0]["sharp"][0]) / U) < 2e-12
    gaps = np.array([6 * rows[j]["phase"] / U for j in [0, -1]])
    assert abs(gaps[1] - gaps[0] - delta) < 1e-11
    Z = rows[0]["vacuum"] / U

    def diff(x):
        return Z * (gaps[1] * x[1] - gaps[0] * x[0]) / delta

    bands = []
    mid = []
    for step in STRIDES:

        def estimate(s):
            v = np.sinh(s * step / 2) ** 2
            return 1 - diff(v / (v + np.sin(gaps * step / 12) ** 2))

        lo, hi = 0.03, 0.032
        for _ in range(48):
            mm = (lo + hi) / 2
            if estimate(mm) > 0.5:
                lo = mm
            else:
                hi = mm
        mid.append((lo + hi) / 2)
    for a1, a2 in zip(rows[0]["bands"], rows[-1]["bands"], strict=True):
        assert (a1["stride"], a1["rate"]) == (a2["stride"], a2["rate"])
        r1, r2 = [np.array(a["bills"]) / U for a in (a1, a2)]
        rate = a1["rate"]
        scales = (4 * (r2 - r1) / delta)[[0, 1, 5]]
        line = 1 - diff([a1["predicted"] / U, a2["predicted"] / U])
        correction = diff([a1["two"] / U, a2["two"] / U])
        error = Z * max(gaps * [a1["tail"] / U, a2["tail"] / U]) / delta + 1e-8
        assert abs(scales[1] - 1) < 1e-9 and -1e-9 < scales[2] < 2 * (1 - Z)
        assert abs(scales[0] - line + correction) < error
        if rate in (300, 320):
            assert (line - correction - 0.5) * (310 - rate) > 10 * error
        bands.append(
            dict(
                stride=a1["stride"],
                rate=rate,
                read=pp(scales),
                pole=pp(line),
                correction=pp(correction),
                error=pp(error),
            )
        )
    return dict(
        probe=[a, b],
        pilot=pp(pilot),
        price=pp(delta),
        half=pp(mid),
        bands=bands,
        direct=single_count(graph, m, f, rows, delta),
    )


def run(mounted=False):
    t, c, A, _, _, sha = src.chart(1, mounted)
    prior = json.loads(prev.FILE.read_bytes())
    assert sha == prior["archive_sha256"] and prior["manifest_sha256"] == src.PINS[0]
    assert prior["prior_sha256"] == src.digest(prev.prev.FILE)
    f = Field(c.toarray(), A, t.seams, 1)
    graph = nx.Graph(t.seams)
    meter = Meter(graph)
    floor, poses = census(graph, meter)
    rows = [compare(f, meter, *pose) for pose in poses]
    assert all(Fraction(a["stationary"][0]) == floor for a in rows[:4])
    assert Fraction(rows[-1]["stationary"][0]) > floor
    assert rows[-1]["vacuum"] == rows[0]["vacuum"]
    return dict(
        release=src.native.RELEASE,
        seed=prior["seed"],
        level=1,
        archive_sha256=sha,
        manifest_sha256=src.PINS[0],
        prior_sha256=src.digest(prev.FILE),
        unit=U,
        rate_unit=10000,
        ages=list(AGES),
        horizon=N,
        floor=str(floor),
        columns=["all", "marked", "moved", "moved_empty", "changed", "frozen"],
        cases=rows,
        cross=crossed(graph, meter, f, rows),
    )


if __name__ == "__main__":
    a = ArgumentParser(description=__doc__)
    a.add_argument("--write", action="store_true")
    a.add_argument("--mounted", action="store_true")
    args = a.parse_args()
    result = run(args.mounted)
    if args.write:
        FILE.write_text(json.dumps(result, indent=2) + "\n")
    check(result, json.loads(FILE.read_bytes()), TOL)
    print("Replayed five charges, two sampling grids and 12 price contrasts.")
    for row in result["cross"]["bands"]:
        print(row["stride"], row["rate"] / 1e4, np.array(row["read"]) / U)
