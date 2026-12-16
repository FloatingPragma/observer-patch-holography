"""Can the joint return distinguish changed transmission from a changed bearing?"""

import json
from pathlib import Path

import numpy as np

from ..row_27.colour_registration import report
from ...charts import booked_generators
from .regional_null import directions
from .crossing_bit import WORDS, launch_directions, matched
from .probe_guide import registration, advance, effect, open_guide, gates
from .visitor_echo import C

OUT = Path(__file__).with_suffix(".json")


def records(sheet, sites, labels, n):
    """Follow all paths. Resolve colours only in the calculation."""
    s, cal, x, pos = open_guide(sheet, sites, labels)
    cycle = gates(s)
    for _ in range(n):
        for leg in cycle:
            x = advance(leg, x)
        yield len(cal), x, pos


def returns(sheet, sites):
    """At home, one amplitude for each ordering of the two colours."""
    distinct = records(sheet, sites, (1, 2), 4)
    identical = records(sheet, sites, (1, 1), 4)
    for (length, x, pos), (h, y, equal) in zip(distinct, identical, strict=True):
        assert length == h
        names = {tuple(w): i for i, w in enumerate(pos)}
        a, b = [x[[names[(*w, *order)] for w in WORDS]] for order in ((1, 2), (2, 1))]
        parallel = effect(y, (equal[:, -2:] == 1).all(axis=1))
        orthogonal = effect(x, np.isin(pos[:, -2:], [1, 2]).all(axis=1))
        direct = a.conj().T @ a + b.conj().T @ b
        cross = a.conj().T @ b + b.conj().T @ a
        assert np.max(abs(orthogonal - direct)) < 1e-13
        assert np.max(abs(parallel - direct - cross)) < 1e-13
        yield length, orthogonal, parallel, cross


def oriented(sheet, sites, ports):
    """Propagate both launched rays. Sum over terminal colours before comparison."""
    p = booked_generators()[:, :3, :3]
    u, v = [np.linalg.eigh(p[i])[1][:, -1] for i in ports]
    joint = np.outer(u, v)
    result = np.zeros((20, 20), complex)
    # Colour names do not affect any electric term. Use one fixed-order
    # sector for each inventory type, by a simultaneous permutation of names.
    for labels in ((1, 1), (1, 2)):
        s, _, x, pos = open_guide(sheet, sites, labels)
        mask = np.isin(pos[:, -2:], labels).all(axis=1)
        if labels[0] == labels[1]:
            for leg in gates(s) * 4:
                x = advance(leg, x)
            result += np.linalg.norm(joint.diagonal()) ** 2 * effect(x, mask)
        else:
            lookup = {tuple(w): i for i, w in enumerate(pos)}
            swapped = np.zeros_like(x)
            swapped[[lookup[(*w, 2, 1)] for w in WORDS]] = np.eye(20)
            y = np.hstack((x, swapped))
            for leg in gates(s) * 4:
                y = advance(leg, y)
            a, b = np.hsplit(y, 2)
            for i in range(3):
                for j in range(i + 1, 3):
                    result += effect(joint[i, j] * a + joint[j, i] * b, mask)
    return result


def source_meter(sheet):
    """Four earlier single-charge measurements, separately prepared at holder 2."""
    ops = [effect(x, pos[:, -1] == 1) for _, x, pos in records(sheet, [2], [1], 5)][1:]
    z = np.asarray(matched().transpose().tolist(), float).reshape(4, 2, 20, 20)
    space = z[:, 0] + 1j * z[:, 1]
    a = np.einsum("aij,bji->ab", ops, space).real
    return ops, space, a


def case(sheet, angle, meter, dirs):
    pair = tuple(angle["pair"])
    tape = list(returns(sheet, pair))
    writes, orth, same, d = tape[-1]
    # Separate first-meeting sign test. No timing or field strength is fitted.
    xi = 1 - 2 * angle["meet_and_odd"] / angle["meet"]
    tested = oriented(sheet, pair, angle["ports"])
    assert np.max(abs(tested - orth - xi * d)) < 1e-13
    m, space, a = meter
    # Derive the held signal coefficient without using the names F, R, N.
    w = np.linalg.solve(a.T, np.einsum("aij,ji->a", space, d).real)
    prediction = np.einsum("i,ijk->jk", w, m)
    result = {}
    for name, u in dirs.items():

        def change(op):
            return float(np.vdot(u, op).real)

        gain = change(d)
        assert abs(change(prediction) - gain) < 1e-12
        panels = []
        for sign in (-1, 1):

            def mean(op):
                return float(op.trace().real / 20 + sign * C * change(op) / 2)

            r0, r1, r2 = map(mean, [orth, same, tested])
            assert abs(r1 - r0) > 0.0006
            assert abs((r2 - r0) / (r1 - r0) - xi) < 1e-12
            panels.append([r0, r1, r2])
        result[name] = dict(
            low_high=panels,
            spread_in_C=gain,
            same_minus_test_in_C=change(same - tested),
            predicted_in_C=change(prediction),
        )
    return dict(
        sites=list(pair),
        ports=angle["ports"],
        period=writes,
        xi=xi,
        active_by_period=[bool(np.max(abs(v)) > 1e-10) for *_, v in tape],
        single_to_pair=w.tolist(),
        amplification=float(np.abs(w).sum()),
        arms=result,
    )


def receipt():
    d = launch_directions()
    dirs = {k: d[k] for k in ("F", "R", "N", "Z+N")}
    # Separate both directions with vanishing local energy changes.
    comp, flip = directions()
    assert np.max(abs(d["N"] + flip / np.sqrt(20))) < 1e-13
    dirs["V"] = comp / np.linalg.norm(comp)
    angles = report()
    guides = {}
    for k, sheet in registration().items():
        m = source_meter(sheet)
        guides[k] = [
            case(sheet, x, m, dirs) for x in angles["cases"] if x["entry"] == k
        ]
    return dict(
        manifest=angles["manifest"],
        scale_C=C,
        probabilities="Orthogonal, identical, held pair at period 4",
        guides=guides,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
