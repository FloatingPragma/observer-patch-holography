"""Reconstruct the readings without the producer, matrix exponentiation or external arrays.

The RER sharp rules give the signs and currents. A six-cycle Fourier comparison
and a factored three-site formula give the two delivery records separately.
"""

from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import mpmath as mp
import sympy as sy

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, repair_terms, swap_term

ROOT = Path(__file__).resolve().parent
TOL = mp.mpf("1e-10")


def close(a, b):
    if abs(a-b) >= TOL:
        raise ValueError(f"unequal readings {a} and {b}")


def match(matrix, stored):
    for i in range(matrix.rows):
        for j in range(matrix.cols):
            close(matrix[i, j], stored[i][j])


def verify_contacts(track, schedule):
    rim, left, right = [schedule[k] for k in ("rim", "left", "right")]
    def path(p):
        return list(zip(p, p[1:]))

    contacts = path(rim+[rim[0]]) + path([rim[0]]+left) + path([rim[-1]]+right)
    contacts += [(right[0], schedule["sibling"]), (rim[4], schedule["parking"])]
    assert [list(e) for e in contacts] == [c["ends"] for c in track["contacts"]]
    assert track["ordered"] == rim[:3]+rim[:2:-1]
    a, d, p, q = rim[0], rim[5], left[0], right[0]
    ranked = sorted(zip(contacts, track["contacts"]), key=lambda pair: pair[1]["rank"])
    partners = {6: (a, p), 14: (q, schedule["sibling"])}
    for branch, recorded in zip(product(range(4), repeat=2), track["records"], strict=True):
        stocks = dict.fromkeys(track["ordered"]+left+right+[schedule["sibling"], schedule["parking"]], 0)
        stocks[a] = stocks[q] = 6
        stocks[d] = 4
        for arm in (left, right):
            stocks.update(zip(arm[1:], (1, 2, 3)))
        actual = []
        for (i, j), pair in ranked:
            choices = repair_terms(stocks[i], stocks[j])
            if len(choices) == 1:
                continue
            assert (i, j) in partners.values()
            k = int(i != a)
            t = choices[branch[k]]
            stocks[i], stocks[j] = t.left, t.right
            actual.append(dict(rank=pair["rank"], left=t.left, right=t.right,
                               amplitudeHalves=int(2*t.amplitude), coin=t.collar[0],
                               collar=t.collar[1], changeThirds=t.flux))
        assert actual == recorded
    return contacts


def verify_columns(track, schedule):
    edges = verify_contacts(track, schedule)
    sites = track["ordered"]
    p, q = schedule["left"][0], schedule["right"][0]

    def step(record, a, b):
        stocks = dict(zip(sites+[p, q], record["rim"]+record["probes"]))
        flux = list(record["flux"])
        direction = 1 if (a, b) in edges else -1
        n = edges.index((a, b) if direction == 1 else (b, a))
        t = swap_term(stocks[a], stocks[b], direction * flux[n])
        stocks[a], stocks[b], flux[n] = t.left, t.right, direction*t.flux
        new = [stocks[i] for i in sites]
        return dict(rim=new, probes=[stocks[p], stocks[q]], flux=flux,
                    squareSum=sum(f*f for f in flux),
                    cuts=[sum(CHARGE_THIRDS[v] for v in new[j:j+3]) for j in (0, 3)])

    def exchange(record, route):
        for pair in list(zip(route, route[1:]))+list(zip(route[-3::-1], route[-2:0:-1])):
            record = step(record, *pair)
        return record

    for instrument in track["settings"]:
        w = instrument["winding"]
        for section in ("before", "flight", "after"):
            block = instrument[section]
            for i, word in enumerate(block["words"]):
                sign = {"before": 1, "flight": 0, "after": -1}[section]
                active = i + 3*(section == "after")
                assert word["rim"] == [(4 if sign == 0 else 5) if j == active else 0 for j in range(6)]
                assert word["probes"] == [5-(sign == 1), 5-(sign == -1)]
                expected = [3*w]*6
                for j in range(i*(sign != 0)):
                    expected[j if sign > 0 else 4-j] += 3*sign
                for probe in word["probes"]:
                    expected += [-3*(probe == 4), -3, -2, -1]
                assert word["flux"] == expected + [0, 0]
                assert word["squareSum"] == 28 + 54*w*w + (9 + i*(9+18*sign*w))*(sign != 0)
                for c in block["columns"]:
                    assert exchange(word, c["path"]) == block["words"][c["targets"][i]]
        for name, station, places, source, start, target, end in (
            ("send", p, sites[:3], "before", 0, "flight", 0),
            ("receive", q, sites[3:], "flight", 3, "after", 0)
        ):
            for i, k in product(range(3), repeat=2):
                src = instrument[source]["words"][start+i]
                out = exchange(src, [station]+places[:k+1])
                if i == k:
                    assert out == instrument[target]["words"][end+i]
                probe = out["probes"][int(station == q)]
                hit = None if probe == 0 else i
                assert track[name][i][k] == dict(input=i, arm=k, probe=probe, output=hit,
                                                  cut=out["cuts"][int(station == q)])
        for k in range(3):
            out = exchange(instrument["flight"]["words"][0], [q]+sites[3:4+k])
            assert (out["probes"][1], out["cuts"][1]) == (0, -3)


def exact():
    # The measured charged matrix after a scalar shift and multiplication by four.
    a = sy.Matrix([[2, -2, 0], [-2, 5, -2], [0, -2, 4]])
    root, x, z = sy.symbols("root x z")
    char = a.charpoly(root).as_expr()
    assert char == root**3-11*root**2+30*root-16
    v = sy.Matrix([2*(4-root), (2-root)*(4-root), 2*(2-root)])
    assert ((a-root*sy.eye(3))*v).applyfunc(lambda f: sy.rem(f, char, root)) == sy.zeros(3, 1)
    modes = [sy.Matrix(row) for row in ([1, 1, 1], [1, 0, -1], [1, -2, 1])]
    # One root in each bracket. The diagonal squared overlap exceeds 17/20
    # throughout the corresponding bracket, by the Sturm sign test.
    brackets = [(sy.Rational(p, 1000), sy.Rational(p+1, 1000)) for p in (702, 3213, 7083)]
    for (lo, hi), q in zip(brackets, modes):
        assert sy.Poly(char, root).count_roots(lo, hi) == 1
        margin = sy.Poly(20*q.dot(v)**2 - 17*q.dot(q)*v.dot(v), root)
        assert margin.count_roots(lo, hi) == 0 and margin.eval(lo) > 0

    # Six-cycle transfer from the relative phases of its Fourier modes.
    def entry(delta):
        return sum(z**int(2-2*sy.cos(sy.pi*k/3))*sy.cos(sy.pi*k*delta/3)
                   for k in range(6))/6
    m = sy.Matrix(3, 3, lambda i, j: entry(5-i-j))
    cross = (m.subs(z, 1/z).T*m)[0, 2]
    assert sy.cancel(cross + ((x-1)**2*(2*x+1)*(2*x+3)/9).subs(x, (z+1/z)/2)) == 0
    assert m.subs(z, 1) == sy.zeros(3)
    mirror = sy.eye(3)[:, ::-1]
    assert (m-m[0, 2]*mirror).applyfunc(lambda f: sy.rem(f, z**2+z+1, z)) == sy.zeros(3)
    assert sy.rem(sy.cancel((m[0, 2]*m[0, 2].subs(z, 1/z)-sy.Rational(3, 4))*z**4),
                  z**2+z+1, z) == 0
    # With phase x = 0 the same-tag fraction is (w0)^2 + (w1-w2)^2.
    # This gives a direct certificate independent of the three-delay inversion.
    den = v.dot(v)
    w = [q.dot(v)**2/q.dot(q) for q in modes]
    lower = sy.Poly(25*(w[0]**2+(w[1]-w[2])**2) - 18*den**2, root)
    for lo, hi in brackets:
        assert lower.count_roots(lo, hi) == 0 and lower.eval(lo) > 0


def numeric(data):
    # No diagonalization of the reading generator. Use its three polynomial roots.
    with mp.workdps(55):
        lambdas = mp.polyroots([1, -11, 30, -16])
        vec = [mp.matrix([2*(4-v), (2-v)*(4-v), 2*(2-v)]) for v in lambdas]
        q = mp.matrix([[v[i]/mp.norm(v) for v in vec] for i in range(3)])
        columns = [mp.matrix(r) for r in ([1, 1, 1], [1, 0, -1], [1, -2, 1])]
        neutral = mp.matrix([[v[i]/mp.norm(v) for v in columns] for i in range(3)])
        overlap = q.T*neutral
        match(overlap.apply(lambda u: u**2), data["inversion"]["weights"])
        phases = [0, 1, 3, 4, 3, 1]
        for direct, equal in zip(data["direct"], data["equal"], strict=True):
            x = mp.mpf(equal["clock"])
            if equal["role"] == "repeat":
                x = mp.cos(mp.pi*equal["pi_units"]/2)
            z = mp.exp(-1j*mp.acos(x))
            def element(i, j):
                return mp.fsum(z**m*mp.cos(mp.pi*k*(5-i-j)/3) for k, m in enumerate(phases))/6
            rim = mp.matrix([[element(i, j) for j in range(3)] for i in range(3)])
            balanced = (1-z*z)/2*neutral*mp.diag([1, z, z**3])*neutral.T
            for m, sample in ((rim, direct), (balanced, equal)):
                p = q.T*m*q
                targets = (mp.diag([q[0, i]**2/81 for i in range(3)]) *
                           p.T.apply(lambda u: abs(u)**2))
                match(targets, sample["read"]["joint"])
                for k in range(3):
                    close(mp.norm(p[:, k])**2, sample["read"]["arrival"][k])
                    close(mp.norm(m[:, k])**2, sample["effect"]["sites"][k])
                    launch = q[0, k]**2
                    a = mp.norm(p[:, k])**2
                    losses = [2*launch/3, 2*launch/9, launch*(1-a)/9, 2*launch*a/27, 2*launch*a/81]
                    for key, value in zip(("source_wrong", "source_dark", "missing",
                                           "receiver_wrong", "receiver_dark"), losses):
                        close(value, sample["read"]["exits"][key][k])
                if sample is equal:
                    match(targets, sample["forecast_joint"])
                    if 1-x*x > TOL:
                        match(p.T.apply(lambda u: abs(u)**2/(1-x*x)), sample["read"]["conditional"])
                    else:
                        assert sample["read"]["conditional"] is None
        c = q.apply(lambda a: a*a)
        match(c.T*c, data["controls"]["instant"]["recorded_arm"]["conditional"])
        match((q.T*q[::-1, :]).apply(lambda u: u*u),
              data["controls"]["instant"]["right_only"]["conditional"])


def verify():
    if not __debug__:
        raise RuntimeError("Checks require Python assertions")
    prereg = (ROOT/"PREREG.json").read_bytes()
    designs = json.loads(prereg)
    columns = json.loads((ROOT/"columns.json").read_bytes())
    data = json.loads((ROOT/"readings.json").read_bytes())
    assert sha256(prereg).hexdigest() == columns["preregistration"]
    assert columns["release"] == data["release"] == designs["release"]
    assert data["runs"] == designs["tracks"]
    for run, schedule in data["runs"].items():
        verify_columns(columns["tracks"][run], schedule)
    exact()
    numeric(data)


if __name__ == "__main__":
    verify()
    print("Both sets of signs, fluxes, swapped words and controls verified.")
    print("Cubic and Fourier checks passed. Every row has a weight strictly above 17/20.")
