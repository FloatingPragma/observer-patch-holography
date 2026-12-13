"""Read the price of a stationary enclosure and compare independent receivers outside."""

import argparse
from cmath import exp, phase
from hashlib import sha256
import json
from math import asin, log, prod, sqrt
from pathlib import Path
import subprocess

import sympy as sp

from ..coherent_reference import measure as native
from ..light_balance.support import measure as support
from ..light_balance.support import phase as meter

HERE = Path(__file__).parent
OUT = HERE / "readings.json"
BASE = 1553752000
SHORT = [(667, 666), (688, 691)]
SPURS = [(665, 670), (998, 1004)]
A, H = 664, 688


def aperture(source, expanded):
    faces = source["faces"].copy()
    if expanded:
        faces += [n["face"] for n in source["neighbours"] if not n["abstentions"]]
    faces = [[x - BASE for x in f] for f in faces]
    edges, c = meter.incidence(faces)
    if expanded:
        edges += SPURS
        c = c.col_join(sp.zeros(2, len(faces)))
    sites = sorted(set(sum(edges, ())))
    d = sp.Matrix([[int(x == i) - int(y == i) for x, y in edges] for i in sites])
    inside = set(faces[0] + faces[1])
    g = d.T * sp.Matrix([int(i in inside) for i in sites])
    cut = [
        (x, y) if v == 1 else (y, x) for (x, y), v in zip(edges, g, strict=True) if v
    ]
    assert d.rank() == len(sites) - 1 and not any(d * c)
    assert not any(c.T * g) and len(set(sum(cut, ()))) == 2 * len(cut)
    assert len(cut) == (8 if expanded else 2)
    if expanded:
        assert all(d.row(sites.index(x)).norm() ** 2 == 3 for x in inside)
    return faces, edges, sites, d, c, inside, sorted(cut)


def labels(source, sites, cut, mode):
    word = dict.fromkeys(sites, native.V)
    if mode == "home":
        table = {(0, 0): 0, (1, 0): 4, (1, 1): 1, (1, -3): 5}
        for x in set(sum(source["faces"], [])):
            word[x - BASE] = table[tuple(source["load_and_thirds"][str(x)])]
    else:
        for _, y in cut:
            word[y] = 1
        word[996] = 1
        word[A] = word[645] = word[969] = native.L
        word[H] = native.U
        if mode == "double":
            word[A], word[H] = native.D, native.V
        if mode == "vacancy":
            word[A], word[689] = word[689], word[A]
    return word


def rates(faces, arms, taps):
    ports = []
    for arm, tap in zip(arms, taps, strict=True):
        if arm in SPURS:
            z = exp(-1j * float((2 * sp.Rational(tap["before"]) + 1) / 108))
            ports.append(
                dict(X=round((1 + z.real) / 2, 14), Y=round((1 + z.imag) / 2, 14))
            )
        else:
            p = meter.simulate(faces, [[arm]], [tap])[0]
            ports.append(dict(X=p["X"], Y=p["Y"]))
    recovered = -3 * phase(prod(complex(2 * p["X"] - 1, 2 * p["Y"] - 1) for p in ports))
    return ports, recovered


def run(collider=None):
    raw = support.OUT.read_bytes()
    source = json.loads(raw)["source"]
    terms = {}
    for op, a, b, *out in native.columns():
        terms.setdefault((op, a, b), []).append(out)
    trials, expected, records = [], [], {}
    for key, expanded, mode in [
        ("three", False, "home"),
        ("opened", True, "home"),
        ("lower", True, "lower"),
        ("double", True, "double"),
        ("vacancy", True, "vacancy"),
    ]:
        faces, edges, sites, d, c, inside, cut = aperture(source, expanded)
        word = labels(source, sites, cut, mode)
        arms = SHORT if mode == "home" else cut
        q = sp.Matrix([native.Q[word[x]] for x in sites])
        e = d.T * (d * d.T + sp.ones(len(sites))).inv() * q
        assert d * e == q and not any(c.T * e)
        taps = []
        for x, y in arms:
            i = edges.index(tuple(sorted((x, y))))
            v = e[i] if x < y else -e[i]
            a, b = word[x], word[y]
            assert terms["exchange", a, b] == [[b, a, 1, None, None, 2]]
            taps.append(dict(before=str(v), after=str(v + 1), early=[], late=[]))
        if mode == "double":
            assert any(
                t[:3] == [native.L, native.U, 0]
                for t in terms["repair", native.D, native.V]
            )
        ports, recovered = rates(faces, arms, taps)

        def kick(selection):
            return sp.Matrix(
                [
                    int(link in selection) - int(link[::-1] in selection)
                    for link in edges
                ]
            )

        g = kick(arms)
        full = not any(c.T * g)
        work = ((e + g).dot(e + g) - e.dot(e)) / 36
        assert abs(recovered - float(work)) < 1e-11
        inside_charge = sum(native.Q[word[i]] for i in inside)
        if full:
            assert g == d.T * sp.Matrix([int(i in inside) for i in sites])
            assert work == sp.Rational(len(arms) + 2 * inside_charge, 36)
        if mode != "double":
            for state in [word, word.copy()]:
                if state is not word:
                    for x, y in arms:
                        state[x], state[y] = state[y], state[x]
                for x, y in edges:
                    a, b = state[x], state[y]
                    assert terms["repair", a, b] == [[a, b, 0, None, None, 2]]
        offcut = [(x, y) for x, y in edges if x not in inside and y not in inside]

        def check(selection):
            b = -c.T * kick(selection) / 3
            after = e + kick(selection) + c * b / 3
            trials.append(
                dict(
                    links=[[x, y, str(v)] for (x, y), v in zip(edges, e, strict=True)],
                    faces=faces,
                    labels=word,
                    arms=selection,
                    offcut=offcut,
                )
            )
            expected.append(
                dict(
                    magnetic=list(map(str, b)),
                    outside=[str(after[edges.index(p)]) for p in offcut],
                )
            )
            return dict(
                magnetic=list(map(str, b)),
                exterior_changes=[
                    [x, y, str(v)]
                    for (x, y), v in zip(edges, after - e, strict=True)
                    if v and (x, y) in offcut
                ],
            )

        response = check(arms)
        missing = check([p for p in arms if p != (688, 691)])
        assert full == (not response["exterior_changes"])
        # Budget for all five comparisons, including the precursor control.
        visibility = min(abs(complex(2 * p["X"] - 1, 2 * p["Y"] - 1)) for p in ports)
        assert visibility > 0.98
        count = 2**24
        radius = 2 * sqrt(log(2 * 56 / 0.01) / count)
        error = 3 * len(arms) * asin(2 * radius / visibility)
        assert error < min(abs(float(work)), 1 / 12)
        records[key] = dict(
            min_visibility=round(visibility, 12),
            trials_per_setting=count,
            cost_change_at_two_radii=round(error, 12),
            inside=sorted(inside),
            labels=word,
            exchanges=arms,
            inside_charge=inside_charge,
            readouts=ports,
            recovered=round(recovered, 12),
            work=str(work),
            stationary=full,
            after_one=response,
            omit_H=missing,
        )
    if collider is not None:
        assert support.archive(collider) == source
        actual = json.loads(
            subprocess.check_output(
                ["node", HERE / "meter.mjs", collider],
                input=json.dumps(trials).encode(),
            )
        )
        assert expected == actual
    return dict(
        footprint=79044661257994,
        base=BASE,
        source_sha256=sha256(raw).hexdigest(),
        records=records,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path, nargs="?")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    text = json.dumps(run(args.collider), indent=2) + "\n"
    if args.write:
        OUT.write_text(text)
    assert OUT.read_text() == text
    print("Enclosure prices and external controls verified.")
