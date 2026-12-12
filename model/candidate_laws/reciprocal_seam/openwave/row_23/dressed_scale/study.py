"""Can observers see scale dependence at zero total field work?"""

from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations
import json
from math import comb
from pathlib import Path

import networkx as nx
import numpy as np
from sympy import Matrix

from ....electric import CHARGE_THIRDS, repair_terms
from ...row_04.equal_visit import acquire
from ...row_04.quantum_flight.launch import Field
from ...row_13.released_field.complete_sphere import Meter
from ...row_13.radiation_exchange import spectrum

FILE = Path(__file__).with_name("result.json")
UNIT = 10**12
TOL = 10**-4


def pp(x):
    return np.rint(UNIT * np.asarray(x)).astype(np.int64).tolist()


def survey(t, m):
    # A single -3 at i, one vacancy at j, three +1s at distinct other sites.
    active = 0
    equal = []
    means = []
    for i, j in t.seams:
        x = m.exact[i] - m.exact[j]
        if x[i] - x[j] == m.den:
            continue
        active += 1
        sites = [a for a in range(80) if a not in (i, j)]
        lookup = {}
        for a in sites:
            lookup.setdefault(2 * x[a], []).append(a)
        for goal, output in [
            (3 * (x[i] + x[j]), equal),
            (6 * x[i] - 3 * m.den, means),
            (6 * x[j] + 3 * m.den, means),
        ]:
            for a, b in combinations(sites, 2):
                for d in lookup.get(goal - 2 * (x[a] + x[b]), ()):
                    if d > b:
                        output.append((i, j, a, b, d))
    return active, equal, means


def spacing(e, certificate):
    # Isolate all roots ±e to within 2/UNIT, then exclude every non-elastic final work.
    h = list(map(int, certificate["coefficients"]))

    def poly(z):
        return sum(c * z ** (52 - i) * UNIT**i for i, c in enumerate(h))

    nums = pp(e)
    assert len(h) == 53 and h[0] and not any(h[1::2])
    assert len(nums) == 26 and min(np.diff(nums)) > 5 and min(nums) > 2 * UNIT
    assert all(poly(x - 2) * poly(x + 2) < 0 for x in nums)
    # A difference involving two emitted quanta has at most three rounded terms.
    gap = min(
        3 * nums[0] - nums[-1],
        min(np.diff(nums)),
        min(abs(x - y - z) for x in nums for y in nums for z in nums),
    )
    return int(gap) - 6


def readings(e, p, offset):
    """Unconditional joint event and moments of the whole field work change."""
    base = offset + e @ p
    variance = (e * e) @ p
    meansq = (variance + base**2) / 2
    elastic = 0 if offset else np.exp(-sum(p)) / 2
    return dict(
        mean=pp(base / 2),
        second=pp(np.r_[meansq, meansq + e * e * p]),
        zero_and_moved=pp(np.r_[elastic, elastic * (1 - p) ** 2]),
    )


def forecast(data, e):
    s = np.array(data["second"]) / UNIT
    p = (s[1:] - s[0]) / (e * e)
    return p, np.exp(-sum(p)) / 2 * np.r_[1, (1 - p) ** 2]


def control(t, f, setups):
    # Same altered power gain on both seams. Rational projection of the
    # rounded profiles prevents numerical cancellation in the six constraints.
    E = pp(2 * f.nu)
    P = [pp(abs(3 * f.write[:, t.seams.index((i, j))]) ** 2) for i, j, *_ in setups]
    M = Matrix(
        [
            [p * e**d for p, e in zip(profile, E, strict=True)]
            for profile in P
            for d in range(3)
        ]
    )
    x = Matrix(E)
    h = x - M.T * (M * M.T).inv() * M * x
    assert M * h == Matrix([0] * 6)
    return 1 + np.array(h / (2 * max(abs(z) for z in h)), dtype=float).ravel()


def fixture(t, f, m, setup, margin, gain):
    i, j, a, b, d = setup
    k = t.seams.index((i, j))
    stocks = np.full(80, 4)
    stocks[[i, j, a, b, d]] = [6, 0, 1, 2, 3]
    q = np.array(CHARGE_THIRDS)[stocks]
    terms = repair_terms(6, 0)
    moved = [s for s in terms if s.flux == 3]
    assert len(moved) == 2 and all((s.left, s.right) == (4, 5) for s in moved)
    assert sum(s.amplitude**2 for s in moved) == Fraction(1, 2)
    assert sum(s.amplitude**2 for s in terms if s.flux == 0) == Fraction(1, 2)
    assert all(
        repair_terms(u, v)[0].flux == 0 for u in range(1, 6) for v in range(1, 6)
    )

    def charge_price(q):
        return Fraction(q @ m.exact @ q, 18 * m.den)

    shift = np.zeros(80, dtype=int)
    shift[[i, j]] = [3, -3]
    assert q.sum() == 0 and charge_price(q + shift) == charge_price(q)

    def move(u, v):
        r = q.copy()
        r[u], r[v] = 0, 1
        return charge_price(r + shift) - charge_price(r)

    delta, u, v = min(
        ((move(u, v), u, v) for u in [a, b, d] for v in range(80) if v not in setup),
        key=lambda w: abs(w[0]),
    )
    assert 3 * TOL < abs(delta) < margin - 3 * TOL
    e = 2 * f.nu
    p = abs(3 * f.write[:, k] * f.phase**13) ** 2
    R = Fraction(shift @ m.exact @ shift, 9 * m.den)
    assert abs(e @ p - float(1 - R) / 2) < 1e-13
    native = readings(e, p, 0)
    lifted = readings(e, p, float(delta))
    recovered, pred = forecast(native, e)
    assert max(abs(recovered / p - 1)) < 1e-5
    assert np.max(abs(pred - np.array(native["zero_and_moved"]) / UNIT)) < 5e-12
    assert np.array_equal(lifted["zero_and_moved"], np.zeros(27))
    changed = readings(e, p * gain, 0)
    for key in ("second", "zero_and_moved"):
        assert abs(native[key][0] - changed[key][0]) <= 20
    assert abs(native["mean"] - changed["mean"]) <= 20
    return dict(
        contact=[i, j],
        colours=[a, b, d],
        stationary=str(charge_price(q)),
        resistance=str(R),
        displacement_power=pp(p),
        native=native,
        predicted_zero=pp(pred),
        shifted=dict(relocate=[u, v], static_delta=str(delta), **lifted),
        changed=changed,
    )


def paired(t, f, m, cases, gain):
    e = 2 * f.nu
    (i, j), (u, v) = [c["contact"] for c in cases]
    assert {s for s in t.seams if set(s) <= {i, j, u, v}} == {(i, j), (u, v)}
    reverse = repair_terms(0, 6)
    assert len(reverse) == 4 and all(4 * w.amplitude**2 == 1 for w in reverse)
    assert (
        sorted((w.flux, w.left, w.right) for w in reverse)
        == [(-3, 5, 4)] * 2 + [(0, 4, 5)] * 2
    )
    a, b = [3 * f.write[:, t.seams.index(s)] for s in [(i, j), (u, v)]]
    ref = (a.conj() * b).real
    assert min(abs(ref)) > 1e-6
    E = 3 * np.eye(80, dtype=int)
    X, Y = E[i] - E[j], E[u] - E[v]
    interaction = Fraction(X @ m.exact @ Y, 9 * m.den)
    assert 3 * TOL < float(interaction) / 2 < 6 * TOL
    assert abs(2 * e @ ref + float(interaction)) < 1.0e-12

    def orientation(sign, g):
        q = np.zeros(80, dtype=int)
        for c in cases:
            q[c["colours"]] = 1
        q[[i, u if sign > 0 else v]] = -3
        assert q.sum() == 0
        costs = []
        for delta in [X, sign * Y, X + sign * Y]:
            costs.append(Fraction(delta @ m.exact @ (2 * q + delta), 18 * m.den))
        assert costs == [-sign * interaction / 2, -sign * interaction / 2, 0]
        # Unconditional receipts, each of 00, 10, 01, 11 has probability 1/4.
        profile = g * np.array([abs(a) ** 2, abs(b) ** 2, abs(a + sign * b) ** 2])
        bills = np.array(list(map(float, costs))) + profile @ e
        second = (bills @ bills + profile.sum(axis=0) @ (e * e)) / 4
        rate = np.exp(-sum(profile[2])) / 4
        return dict(
            mean=pp(sum(bills) / 4),
            second=pp(np.r_[second, second + profile.sum(axis=0) * e**2 / 2]),
            zero_and_both=pp(rate * np.r_[1, (1 - profile[2]) ** 2]),
        )

    def compare(g):
        plus, minus = orientation(1, g), orientation(-1, g)

        def excess(data):
            s = np.array(data["second"]) / UNIT
            return (s[1:] - s[0]) / (e**2)

        cross = (excess(plus) - excess(minus)) / 2
        inferred = cross / ref
        assert max(abs(inferred - g)) < 1e-6
        return dict(
            forward=plus,
            reverse=minus,
            cross=pp(cross),
            inferred_gain=pp(inferred),
            static_from_noise=pp(-2 * e @ cross),
        )

    data = compare(1)
    assert abs(data["static_from_noise"] / UNIT - float(interaction)) < 1.0e-10

    # Hold the whole forward exposure out. Use only work noise from
    # the two isolated openings and the opposite joint orientation.
    def noise(s):
        arr = np.array(s["second"]) / UNIT
        return (arr[1:] - arr[0]) / (e * e)

    total = sum(noise(c["native"]) for c in cases)
    pred = 3 * total - 2 * noise(data["reverse"])
    rate = pp(np.exp(-sum(pred)) / 4 * np.r_[1, (1 - pred) ** 2])
    assert max(abs(np.array(rate) - data["forward"]["zero_and_both"])) <= 8
    return dict(
        static_cross=str(interaction),
        reference=pp(ref),
        native=data,
        changed=compare(gain),
        predicted_forward=rate,
    )


def run(mounted=False):
    t, c, A, _, _, archive = acquire.chart(1, mounted)
    f = Field(c.toarray(), A, t.seams, 1)
    m = Meter(nx.Graph(t.seams))
    source = spectrum.HERE / "spectrum.json"
    cert = json.loads(source.read_bytes())
    assert (
        cert["archive_sha256"] == archive and cert["manifest_sha256"] == acquire.PINS[0]
    )
    gap = spacing(2 * f.nu, cert)
    assert gap > UNIT * 10 * TOL
    n, equal, means = survey(t, m)
    assert len(equal) == 2 and not means
    gain = control(t, f, equal)
    cases = [fixture(t, f, m, s, gap / UNIT, gain) for s in equal]
    return dict(
        release=acquire.native.RELEASE,
        manifest_sha256=acquire.PINS[0],
        archive_sha256=archive,
        seed=2026120113,
        spectrum_sha256=acquire.digest(source),
        unit=UNIT,
        active=n,
        layouts=n * comb(78, 3),
        equal_mean=len(means),
        age=13,
        work=pp(2 * f.nu),
        angles=pp(-np.angle(f.phase)),
        window=pp(TOL),
        min_gap_bound=gap,
        control_gain=pp(gain),
        cases=cases,
        pair=paired(t, f, m, cases, gain),
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--mounted", action="store_true")
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    out = run(args.mounted)
    if args.write:
        FILE.write_text(json.dumps(out, separators=(",", ":")) + "\n")
    assert json.loads(FILE.read_text()) == out
    print(out["active"], out["layouts"], out["min_gap_bound"])
    for s in out["cases"]:
        print(s["contact"], s["native"]["mean"], s["shifted"]["static_delta"])
