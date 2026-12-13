"""Infer the field variation and all touched material bonds on the same opening."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from sympy import Matrix, zeros

from ......electric import repair_terms, swap_term, CHARGE_THIRDS
from ...opening import price
from ..budget import read as detector

HERE = Path(__file__).resolve().parent
BASE = 1360240000
A, B = BASE + 1572, BASE + 1575
PAIR = (BASE + 1594, BASE + 1595)
ORIGINAL = price.COLOURS[1]
MATCHED = [
    (BASE + 1569, BASE + 1573, BASE + 1580),
    ORIGINAL[1],
    (BASE + 1242, BASE + 1569, BASE + 1573),
]
SPOKES = ((A, BASE + 1592), (A, BASE + 1240), (B, BASE + 1573), (B, BASE + 1574))
LOAD = (0, 1, 1, 1, 1, 1, 2)


def comparison(colours):
    """Odd parity and load readings immediately after service minus park."""
    stocks = {i: int(i in colours) or 4 for _, i in SPOKES}
    stocks.update({A: 6, B: 0})
    assert all(
        CHARGE_THIRDS[i] == int(i == 1) for k, i in stocks.items() if k not in (A, B)
    )
    branches = {}
    for t in repair_terms(6, 0):
        assert (t.left, t.right) in ((4, 5), (5, 4))
        assert t.flux == CHARGE_THIRDS[t.left] + 3
        branches[t.left, t.right, t.flux, t.collar] = Q(t.amplitude)
    assert len(branches) == 4 and all(abs(a) == Q(1, 2) for a in branches.values())
    assert sum(a * a for (_, _, f, _), a in branches.items() if f == 3) == Q(1, 2)
    out = []
    for i, j in ((A, B), *SPOKES):

        def load(x, y):
            return 8 * (LOAD[x] - LOAD[y]) ** 2

        before = swap_term(stocks[i], stocks[j])
        assert before.left != stocks[i]
        delta = -load(stocks[i], stocks[j])
        parity = Q(0)
        for (left, right, f, c), a in branches.items():
            u = stocks | {A: left, B: right}
            delta += a * a * load(u[i], u[j])
            sw = swap_term(u[i], u[j], f if j == B else 0)
            if j == B:
                partner = branches[sw.left, sw.right, sw.flux, c]
            else:
                # Altering the spectator takes the word outside this preparation.
                partner = a if sw.right == u[j] else 0
            parity += a * partner
        out.append((delta, -parity / 2))
    assert [x for x, _ in out] == [-32, -8, -8, -8, -8]
    assert out[0][1] == Q(1, 2)
    return [p for _, p in out]


def patch():
    db = json.loads((price.HERE / "sample.json").read_bytes())[1]
    ids, lo, hi, lap = price.chart(db, 5)
    keys = {i: k for i, k, *_ in db}
    adj = {
        k: {keys.get(j) for j, t in zip(peers, mask, strict=True) if t != 3}
        for _, k, peers, _, mask, _ in db
    }
    for a, b in ((A, B), (B, A)):
        assert adj[a] == {b} | {k for j, k in SPOKES if j == a}
    patch = next(
        u for u in price.send.m.source_data()[1] if u["ids"][:2] == [77348, 77458]
    )
    src = [3 * int(t[0] == A and t[3] == B) for t in patch["taps"]]
    assert sum(src) == 3 and patch["complete"]
    step = price.send.step(patch, src)
    pulses = {(t[0], t[3]): w for t, w in zip(patch["taps"], step, strict=True) if w}
    assert len(pulses) == 11 and pulses[A, B] == Q(7, 3) and pulses[PAIR] == Q(-1, 3)

    def potentials(cols):
        q = Matrix([int(i in cols) - 3 * int(i == A) for i in ids])
        u = lo * q
        assert u == hi * q and sum(q) == 0
        zero = zeros(lap.rows - len(ids), 1)
        assert lap * u.col_join(zero) == q.col_join(zero)
        volt = dict(zip(ids, map(Q, u), strict=True))
        return {k: volt[k[0]] - volt[k[1]] for k in pulses}

    return pulses, potentials


def estimate(means, rule):
    b = detector.r
    u = [Q(s * t, 2) for t in rule for s in (-1, 1)]
    p = [Q(1, 4), Q(1, 12)] * 3
    assert max(map(abs, means)) < 1
    assert all((z * 204).denominator == 1 for z in means)
    dilution = b.ceil_sqrt(b.gram_bound(means, p, 3) * b.gram_bound(means, u, 3)) / 1023
    err = (dilution + sum(map(abs, u)) * Q(1, 8 * 612**2) + Q(1, 10**80)) * Q(55, 2)
    return Q(int(err * 10**9) + 1, 10**9)


def invert(second, third):
    d = Q(5, 204)
    return 3 * second / (2 * d), (second - third) / d**2


def moment(means, x):
    derivatives = [Q(sign * w, 2) for w in x for sign in (-1, 1)]
    assert detector.r.moment(means, derivatives, 1) == 0
    return [detector.r.moment(means, derivatives, k) for k in (2, 3)]


def timing():
    # Visibility at two counts exceeds 1-4*10/648 (source blank variance <10).
    first = Q(25, 3672)
    x, y = Q(1, 54), 2 * first
    lower = (1 - Q(40, 648)) * (x - x**3 / 6) * (y - y**3 / 6)
    upper = x * y
    assert Q(23, 100000) < lower < upper < Q(26, 100000)
    return [str(lower), str(upper)]


def run(full=False):
    source = price.run(full)
    assert price.send.m.matches(price.HERE / "readings.json", source)
    pulses, V = patch()
    report = {}
    for name, menu in [("original", ORIGINAL), ("matched", MATCHED)]:
        voltages = [V(c) for c in menu]
        v = [u[A, B] for u in voltages]
        z = [u[PAIR] for u in voltages]
        assert all(5 * k == 1 - j for j, k in zip(v, z, strict=True))
        terms = [comparison(c) for c in menu]
        prices = [((j + 3) ** 2 - j**2) / 72 for j in v]
        phases = [-2 * w / 3 for w in prices]
        if name == "matched":
            assert terms[0] == terms[1] == terms[2]
            assert phases[0] == -phases[2] == Q(25, 3672)
        means = [y + d for y in z for d in (0, Q(-1, 3))]
        slopes = {}
        for key, x in [
            ("cross", (-1, 0, 1)),
            ("field_null", (2, -3, 1) if name == "original" else (1, -2, 1)),
        ]:

            def slope(values):
                return sum(a * b for a, b in zip(x, values, strict=True))

            field = slope(prices)
            energy = {
                k: d * slope([u[k] for u in voltages]) / 36 for k, d in pulses.items()
            }
            assert sum(energy.values()) == field == 45 * energy[PAIR]
            moments = moment(means, x)
            if name == "matched":
                assert invert(*moments) == ((1, 0) if key == "cross" else (0, 1))
                if key == "field_null":
                    assert sorted(e for e in energy.values() if e) == [
                        Q(-1, 108),
                        Q(1, 108),
                    ]
            material = [slope(t) for t in zip(*terms, strict=True)]
            error = sum(abs(a) * phi**2 / 4 for a, phi in zip(x, phases, strict=True))
            if name == "matched" and key == "cross":
                error = Q(0)
                assert field == Q(25, 1224) and all(t == 0 for t in material)
                assert sum(map(abs, energy.values())) == Q(9, 5) * field
            if name == "original":
                assert sum(material) == (Q(0) if key == "cross" else Q(3, 4))
            assert error < Q(1, 5000)
            assert (field == 0) == (key == "field_null")
            bound = estimate(means, x)
            assert bound < Q(1, 10000)
            slopes[key] = dict(
                weights=list(x),
                second_third=list(map(str, moments)),
                field=str(field),
                electric_profile=[str(y) for y in energy.values()],
                odd_profile=list(map(str, material)),
                odd_total_at_service=str(sum(material)),
                one_count_odd_change_bound=str(error),
                decoder_work_error=str(bound),
            )
        report[name] = dict(
            colours=list(map(list, menu)),
            stationary_voltages=[[str(x) for x in vec.values()] for vec in voltages],
            source=list(map(str, v)),
            receiver=list(map(str, z)),
            one_count_phases=list(map(str, phases)),
            service_odd_changes=[list(map(str, w)) for w in terms],
            directions=slopes,
        )
    return dict(
        release=price.send.m.RELEASE,
        run=price.send.m.RUN,
        manifest_sha256=source["manifest_sha256"],
        sample_sha256=sha256((price.HERE / "sample.json").read_bytes()).hexdigest(),
        receiver=list(PAIR),
        matched_central_odd_at_two=timing(),
        material_bonds=list(map(list, ((A, B), *SPOKES))),
        load_change=-64,
        electric_bonds=list(map(list, pulses)),
        cases=report,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("--full", action="store_true")
    cmd.add_argument("--verify", action="store_true")
    opts = cmd.parse_args()
    result = run(opts.full)
    if opts.verify:
        assert result == json.loads((HERE / "readings.json").read_text())
        print("Verified field slopes and all five material bonds.")
    else:
        print(json.dumps(result, indent=2))
