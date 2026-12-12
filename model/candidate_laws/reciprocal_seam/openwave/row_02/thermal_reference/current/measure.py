"""Compare two neutral regions on the Level 202 three-loop aperture."""

import argparse
from cmath import exp, phase as argument
from hashlib import sha256
import json
from math import asin, log, sqrt
from pathlib import Path
import subprocess

import sympy as sp

from .. import measure as ref
from ...light_balance.support import phase

OUT = Path(__file__).with_name("readings.json")
A = {665, 666, 667, 996, 998, 999}
SINGLE = [665, 998, 999, 996, 1016, 968]
TRIPLE = [[996, 664], [998, 999, 996, 664, 688], [666, 689]]
OUTSIDE = [(664, 688), (689, 691), (968, 1016)]


def swap_path(path, cut=None):
    edges = list(zip(path, path[1:]))
    k = len(edges) - 1 if cut is None else cut
    stage = edges[:k] + edges[k + 1 :][::-1]
    return stage + [edges[k]] + stage[::-1]


def connected(region, links):
    seen = {min(region)}
    for _ in region:
        for edge in links:
            if seen.intersection(edge) and set(edge) <= region:
                seen.update(edge)
    return seen == region


def decode(c, port):
    # The visibility of a compound displacement need not pass a single-link cut.
    z = complex(2 * port["X"] - 1, 2 * port["Y"] - 1)
    assert 0 < abs(z) <= 1
    turns = -3 * sp.Matrix(
        [
            sp.Rational(x) - sp.Rational(y)
            for x, y in zip(port["early"], port["late"], strict=True)
        ]
    )
    correction = turns.dot((c.T * c).inv() * turns) / 36
    return round(-3 * argument(z) - float(correction), 12), correction, abs(z)


def run(collider=None):
    raw = ref.support.OUT.read_bytes()
    data = json.loads(raw)
    source = data["source"]
    rows = list(ref.native.columns())
    if collider is not None:
        assert ref.support.archive(collider) == source
        wasm = subprocess.check_output(
            ["node", ref.native.HERE / "columns.mjs", collider]
        )
        assert sorted(json.loads(wasm)) == sorted(rows)
    terms = {}
    for op, a, b, *out in rows:
        terms.setdefault((op, a, b), []).append(out)
    faces = [[x - ref.BASE for x in f] for f in source["faces"]]
    sites = sorted(set(sum(faces, [])))
    links, c = phase.incidence(faces)
    assert connected(A, links) and connected(set(sites) - A, links)
    d = sp.Matrix([[int(i == x) - int(i == y) for x, y in links] for i in sites])
    lift = d.T * (d * d.T + sp.ones(len(sites))).inv()
    assert c.T * c == 7 * sp.eye(3) - sp.ones(3)
    q, n = ref.native.Q, ref.native.N

    def gradient(word):
        charge = sp.Matrix([q[word[x]] for x in sites])
        e = lift * charge
        assert d * e == charge and not any(c.T * e)
        return e

    def read(word, e):
        for x, y in links:
            a, b = word[x], word[y]
            assert terms["repair", a, b] == [[a, b, 0, None, None, 2]]
        assert d * e == sp.Matrix([q[word[x]] for x in sites])
        labels = tuple(word[x] for x in sorted(A))
        incident = tuple(v for v, edge in zip(e, links) if A.intersection(edge))
        return labels, incident

    def trial(name, home, steps):
        z = home.copy()
        e = gradient(z)
        w = sp.zeros(len(links), 1)
        trace = [read(z, e)]
        for x, y in steps:
            ((z[x], z[y], delta, _, _, amp),) = terms["exchange", z[x], z[y]]
            assert amp == 2
            w[links.index(tuple(sorted((x, y))))] += delta if x < y else -delta
            trace.append(read(z, e + w))
        assert all(n[z[x]] == n[home[x]] for x in sites)
        assert sorted(z.values()) == sorted(home.values())
        assert [sum(q[t[x]] for x in A) for t in (home, z)] == [0, -3]
        dc = sum(int(q[z[x]] == 1) - int(q[home[x]] == 1) for x in A)

        # Put the whole deterministic booking before or after one field step.
        # A sharp copy reads the magnetic change. A matched Gaussian copy
        # compares the two orders. The decoder gets only rates and loop means.
        turns = c.T * w
        slow = sum(turns) ** 2 / 12
        fast = (turns.dot(turns) - 4 * slow) / 7
        variance = 9 * (
            4 * slow / sp.sqrt(4 - sp.Rational(16, 36))
            + 7 * fast / sp.sqrt(7 - sp.Rational(49, 36))
        )
        angle = (2 * e.dot(w) + w.dot(w)) / 108
        assert abs(angle) < sp.pi
        signal = exp(-float(variance) / (2 * 54**2) - 1j * float(angle))
        port = dict(
            X=round((1 + signal.real) / 2, 14),
            Y=round((1 + signal.imag) / 2, 14),
            early=list(map(str, -turns / 3)),
            late=["0"] * 3,
        )
        decoded, correction, visibility = decode(c, port)
        f = gradient(z)
        residual = e + w - f
        first, last = e.dot(e) / 36, f.dot(f) / 36
        assert residual.dot(f) == 0 and residual.dot(residual) == slow + fast
        assert correction == (slow + fast) / 36
        assert abs(decoded - float(last - first)) < 1e-12
        measured[name] = dict(
            start=[home[x] for x in sites],
            end=[z[x] for x in sites],
            steps=[list(edge) for edge in steps],
            delta_colours=dc,
            delta_Y=str(sp.Rational(5 * dc, 6)),
            before=str(first),
            after=str(last),
            port=port,
            visibility=round(visibility, 12),
            gross=str(3 * angle),
            circulating=str(correction),
            decoded_cost=decoded,
            gap=str(last - first),
        )
        return trace, e, w, residual

    colours = [x for x in sites if source["load_and_thirds"][str(x + ref.BASE)][1] == 1]
    assert colours == [644, 666, 691, 996, 998, 1016]
    blank = {x: 4 for x in sites}
    blank.update({x: 1 + i % 3 for i, x in enumerate(colours)})
    blank.update({667: 0, 968: 5, 999: 5})
    measured = {}
    trial("lower", blank, swap_path(SINGLE))
    trial("colours", blank, sum(map(swap_path, TRIPLE), []))

    # Bring the two endpoint stocks to the cut, cross once, undo staging.
    stage = swap_path(SINGLE + [644], cut=3)
    left = blank.copy()
    left.update({644: 5, 664: blank[644], 689: blank[691], 691: 4, 968: 4})
    right = left.copy()
    for x, y in OUTSIDE:
        right[x], right[y] = right[y], right[x]
    t, e, w, r = trial("first_supply", left, stage)
    u, f, v, s = trial("second_supply", right, stage)
    assert t == u and w == v and r == s
    extra = [
        (a, b, str(y - x), str(k))
        for (a, b), x, y, k in zip(links, e, f, w)
        if (y - x) * k
    ]
    assert extra == [(968, 1016, "1", "3")]
    # Eight binary settings. With simultaneous 99% coverage every compatible
    # complex signal lies within two confidence radii of the true signal.
    count = 2**18
    radius = 2 * sqrt(log(16 / 0.01) / count)
    weakest = min(t["visibility"] for t in measured.values()) - 1e-12
    variation = 3 * asin(2 * radius / weakest)
    assert (
        2 * variation
        < measured["second_supply"]["decoded_cost"]
        - measured["first_supply"]["decoded_cost"]
    )
    return {
        **{k: data[k] for k in ("release", "run", "manifest_sha256", "lead")},
        "support_sha256": sha256(raw).hexdigest(),
        "scope": "Fresh controlled exchanges. Predicted rates. No acquired counts.",
        "base": ref.BASE,
        "faces": faces,
        "sites": sites,
        "receiver": sorted(A),
        "trials": measured,
        "matched_receiver_records": len(t),
        "trials_per_binary_setting_for_99pct": count,
        "complex_radius": round(radius, 12),
        "cost_variation_at_two_radii": round(variation, 12),
        "outside_work_difference": str((f - e).dot(w) / 18),
        "single_rest_cost": None,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    text = json.dumps(run(args.collider), indent=2) + "\n"
    if args.verify:
        assert text == OUT.read_text()
    else:
        OUT.write_text(text)
