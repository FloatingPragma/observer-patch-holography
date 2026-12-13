"""Can subtracting the supplier's own links isolate a common charge price?"""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import sympy as sp

from .. import measure as current

OUT = Path(__file__).with_name("readings.json")
A = sorted(current.A)
ENTRY = [665, 998, 999, 996, 1016]
PATH = {644: ENTRY + [968, 644], 691: ENTRY + [968, 644, 688, 691], 1016: ENTRY}
NATIVE = current.ref.native


def work(e):
    return e.dot(e) / 36


def run(collider=None):
    raw = current.OUT.read_bytes()
    data = json.loads(raw)
    if collider:
        assert data == current.run(collider)
    sites = data["sites"]
    links, c = current.phase.incidence(data["faces"])
    d = sp.Matrix([[int(i == x) - int(i == y) for x, y in links] for i in sites])
    lift = d.T * (d * d.T + sp.ones(len(sites))).inv()
    inside = [j for j, t in enumerate(links) if set(t) <= current.A]
    bd = [j for j, t in enumerate(links) if len(set(t) & current.A) == 1]
    assert [links[j] for j in bd] == [(664, 667), (664, 996), (666, 689), (996, 1016)]
    terms = {}
    for op, a, b, *out in NATIVE.columns():
        terms.setdefault((op, a, b), []).append(out)

    def trial(donor, external):
        labels = dict.fromkeys(sites, NATIVE.U)
        for group in [(666, 996, 998), external]:
            for i, x in enumerate(group):
                labels[x] = i + 1
        labels[999] = labels[donor] = NATIVE.L
        labels[667] = NATIVE.V
        start = labels.copy()

        def stationary():
            q = sp.Matrix([NATIVE.Q[labels[x]] for x in sites])
            e = lift * q
            assert d * e == q and not any(c.T * e)
            for x, y in links:
                a, b = labels[x], labels[y]
                assert terms["repair", a, b] == [[a, b, 0, None, None, 2]]
            return e

        e = stationary()
        actual = e.copy()
        steps = current.swap_path(PATH[donor], cut=3)
        for x, y in steps:
            ((labels[x], labels[y], change, _, _, amp),) = terms[
                "exchange", labels[x], labels[y]
            ]
            assert amp == 2
            actual[links.index(tuple(sorted((x, y))))] += change if x < y else -change
            assert d * actual == sp.Matrix([NATIVE.Q[labels[x]] for x in sites])
        assert labels[donor] == 4 and labels[665] == 5
        assert [i for i in sites if start[i] != labels[i]] == sorted([donor, 665])
        assert all(NATIVE.N[start[x]] == NATIVE.N[labels[x]] for x in sites)
        h = stationary()
        assert actual - c * (c.T * c).inv() * c.T * actual == h
        assert work(actual) - work(actual - h) == work(h)
        diff = [(x * x - y * y) / 36 for x, y in zip(h, e, strict=True)]
        local = sum(diff[i] for i in inside)
        row = [local] + [diff[i] for i in bd]
        limits = [local + sum(f(0, b) for b in row[1:]) for f in [min, max]]
        return row, dict(
            donor=donor,
            outside_colours=external,
            steps=steps,
            start=start,
            end=labels,
            initial=list(e),
            settled=list(h),
            circulation=work(actual - h),
            gross=work(actual) - work(e),
            gap=work(h) - work(e),
            local_and_crossings=row,
            interval=limits,
        )

    colours = list(combinations(sorted(set(sites) - current.A - {644}), 3))
    M = sp.Matrix([trial(644, x)[0] for x in colours])
    assert M[:3, :].rank() == M.rank() == 3
    assert M * sp.Matrix([1, 1, 0, 1, 0]) == sp.ones(20, 1) * sp.Rational(7, 24)
    t, u = sp.symbols("t u")
    solutions = sp.linsolve(
        (M[:, 1:].row_join(-sp.ones(20, 1)), -M[:, 0]), *sp.symbols("a u b f t")
    )
    assert solutions == sp.FiniteSet(
        (
            28 * t - sp.Rational(43, 6),
            u,
            140 * t / 3 - sp.Rational(227, 18),
            28 * t / 5 - sp.Rational(49, 30),
            t,
        )
    )
    pair = [trial(x, (644, 688, 689))[1] for x in (691, 1016)]
    assert pair[0]["end"] == pair[1]["end"] and pair[0]["settled"] == pair[1]["settled"]
    margin = pair[0]["interval"][0] - pair[1]["interval"][1]
    assert margin == sp.Rational(11, 196)

    def floor(region, charge):
        da = d[[sites.index(i) for i in region], :]
        h = da.T * (da * da.T).inv() * sp.Matrix(charge)
        assert list(da * h) == charge
        other = {
            i: z for i, z in zip(sites, d * h, strict=True) if i not in region and z
        }
        return dict(cost=work(h), required_outside=other)

    first, last = [
        floor(A, [NATIVE.Q[pair[0][k][x]] for x in A]) for k in ("start", "end")
    ]
    assert all(
        any(q not in NATIVE.Q for q in f["required_outside"].values())
        for f in (first, last)
    )
    apertures = [[665], [665, 667, 998], [665, 667, 998, 999, 996], A]
    isolated = [
        dict(region=a, **floor(a, [-3 if x == 665 else 0 for x in a]))
        for a in apertures
    ]
    result = dict(
        parent_sha256=sha256(raw).hexdigest(),
        manifest_sha256=data["manifest_sha256"],
        receiver=A,
        links=links,
        crossings=[links[i] for i in bd],
        fixed_donor=dict(colours=colours, rows=M.tolist(), common="7/24"),
        comparisons=pair,
        margin=margin,
        start_floor=first,
        end_floor=last,
        floor_change=last["cost"] - first["cost"],
        isolated=isolated,
    )
    return json.loads(json.dumps(result, default=str))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path, nargs="?")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    body = json.dumps(run(args.collider), indent=2) + "\n"
    if args.write:
        OUT.write_text(body)
    assert OUT.read_text() == body
    print("All 20 fixed-donor controls and both supplier intervals verified.")
