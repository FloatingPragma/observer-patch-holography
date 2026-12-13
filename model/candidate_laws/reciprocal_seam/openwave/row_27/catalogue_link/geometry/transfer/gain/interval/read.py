"""Read the two directions of a magnetic return from signed order records."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np
from sympy import Matrix

from .. import read as gain

HERE = Path(__file__).resolve().parent
RIMS = {27: [913, 1042, 1054, 1049, 918, 924], 58: [1048, 1051, 1049, 918, 919, 916]}
PORT = {"L": (916, 1048), "P": (924, 913), "R": (924, 918), "S": (918, 1049)}
DIRECT = {"L": 58, "P": 27, "R": 27, "S": 27}
CROSS = {"L": 27, "P": 58, "R": 58}
C = gain.CHANGED
# Relative electric coefficient, magnetic coefficient and extra factor on face 57.
CASES = {
    "registered": (1, 1, 1),
    "electric": (C, 1, 1),
    "both": (C, C, 1),
    "reciprocal": (C, 1 / C, 1),
    "face57": (1, 1, C),
}


def launch(edges, F, high):
    owners = sorted(set(sum(edges, ())))
    stock = dict.fromkeys(owners, 0)
    stock.update({916: 5, 924: 5, 664: 4, 968: 4})
    stock.update({x: 1 for x, _ in gain.MOVES})
    if high:
        stock = gain.parent.execute(stock, edges, gain.MOVES)[0]
    words = {}
    for f, v in RIMS.items():
        word = gain.parent.transposition(v[:2]) + gain.parent.transposition(
            v[1:] + v[:1]
        )
        if gain.parent.execute(stock, edges, word)[2] == -F[:, f]:
            word.reverse()
        assert len(word) == 10
        for sign in (1, -1):
            end, tags, kick = gain.parent.execute(stock, edges, word[::sign])
            assert end == stock and all(t == x for x, t in tags.items())
            assert kick == sign * F[:, f] and kick.dot(kick) == 6
        words[str(f)] = [list(pair) for pair in word]
    charge = {
        p: int(gain.parent.src.lead.m.t.swap_term(stock[x], stock[y]).flux)
        for p, (x, y) in PORT.items()
    }
    return words, charge


def wiring(edges, F, A):
    # The receiver needs both its incident faces. All other faces are immaterial.
    ports = {}
    for p, (x, y) in PORT.items():
        i = edges.index(tuple(sorted((x, y))))
        ports[p] = i, 1 if x < y else -1
        assert sum(abs(z) for z in F[i, :]) == 2
    routes = {}
    for p, f in CROSS.items():
        i, direction = ports[p]
        assert not F[i, f]
        routes[p] = [
            (g, edges[j], Q(-direction * F[i, g] * F[j, g] * F[j, f] / A[g, g]))
            for g in range(F.cols)
            if F[i, g]
            for j in range(F.rows)
            if F[j, f] * F[j, g]
        ]
    assert routes == {
        "L": [(58, PORT["S"], 1)],
        "P": [(27, PORT["S"], -1)],
        "R": [(27, PORT["S"], 1), (57, (918, 919), Q(-1, 2))],
    }
    return ports


def widths(F, A, ports, a, b):
    # 61-face c5 blank before switching the gains. Propagate the covariance.
    T = np.array(F, float) / np.sqrt(np.array(A.diagonal(), float).ravel())
    k, V = np.linalg.eigh(T.T @ T)
    assert 0 < k.min() < k.max() < 12
    U = T @ V / np.sqrt(k)
    ve, vm = 9 * np.sqrt(k / (1 - k / 36)), 9 * np.sqrt(k * (1 - k / 36))
    result = {}
    for p, (j, _) in ports.items():
        row = T[j] * np.asarray(b, float)
        electric = U[j] + (1 / 6 - float(a)) * (row @ T.T @ U)
        result[p] = (
            float(U[j] ** 2 @ ve),
            float(electric**2 @ ve + (row @ V) ** 2 @ vm),
        )
    return result


def read(banks, charges, orientation):
    # All inputs are terminal X,Y probabilities, the contact charges and rim signs.
    mark = {p: gain.decode(charges[p], *banks[p][0]) / orientation[p] for p in PORT}
    y = {p: gain.decode(charges[p], *banks[p][1]) / mark[p] for p in CROSS}
    a = 36 * mark["S"]
    return dict(
        a_S=a,
        b_58=y["L"] / a,
        b_27=-y["P"] / a,
        cross=y,
        side_over_main=-y["R"] / y["P"],
        path57=2 * (-y["P"] - y["R"]),
    )


def run(collider=None):
    prior, edges, D, F, A = gain.chart(collider)
    layouts = gain.stars(edges, D, F)
    ports = wiring(edges, F, A)
    orientation = {p: int(s * F[i, DIRECT[p]]) for p, (i, s) in ports.items()}
    assert all(abs(z) == 1 for z in orientation.values())
    owners = sorted(set(sum(edges, ())))
    results = []
    for high, layout in enumerate(layouts):
        words, charge = launch(edges, F, high)
        origin = -D.T * Matrix(
            [
                int(x in (916, 924)) * (1 + high) + high * int(x in dict(gain.MOVES))
                for x in owners
            ]
        )
        assert not any(F.T * origin)
        cases = {}
        for name, (e, m, side) in CASES.items():
            if not high and name != "registered":
                continue
            a = Q(e, 3)
            b = [Q(m, 3) * (side if f == 57 else 1) for f in range(F.cols)]
            variance = widths(F, A, ports, a, b)
            # Unit turn, then one full free propagation. Magnetic mean starts at zero.
            out = {}
            for f in RIMS:
                w = F[:, f]
                flux = -a * (F.T * w)
                out[f] = w + F * Matrix(
                    [b[g] * z / A[g, g] for g, z in enumerate(flux)]
                )
            banks = {}
            for p, (i, d) in ports.items():
                marks = [orientation[p]]
                if p in CROSS:
                    marks.append(d * out[CROSS[p]][i])
                banks[p] = [
                    [
                        gain.bank(
                            gain.phasor(
                                d * origin[i],
                                charge[p],
                                sign * z,
                                a / 36,
                                variance[p][n],
                            )
                        )
                        for sign in (1, -1)
                    ]
                    for n, z in enumerate(marks)
                ]
            report = read(banks, charge, orientation)
            for key, exact in (
                ("a_S", a),
                ("b_58", b[58]),
                ("b_27", b[27]),
                ("path57", a * b[57]),
                ("side_over_main", 1 - Q(side, 2)),
            ):
                assert abs(report[key] - float(exact)) < 1e-6
            cases[name] = dict(banks=banks, recovered=report)
        results.append(
            dict(
                price=layout["field_price"], positive_words=words, q=charge, cases=cases
            )
        )
    return dict(
        manifest_sha256=prior["manifest_sha256"],
        geometry=prior["rings_sha256"],
        denominator=gain.SCALE,
        order="direct then crossed if applicable, + then -, X then Y",
        orientation=orientation,
        results=results,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--collider", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("enable assertions")
    rows = run(args.collider)
    if args.verify:
        assert rows == json.loads((HERE / "readings.json").read_text())
        print("Verified both crossed turns, the side path and four changes.")
    else:
        print(json.dumps(rows, indent=2))
