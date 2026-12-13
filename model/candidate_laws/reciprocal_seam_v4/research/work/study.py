"""Can the same local register pay for opening and later transport?"""

import argparse
import json
from pathlib import Path

import numpy as np

from ...runner import check
from ...source import check_chart
from .budget import report as budgets
from .receiver import report
from .rule import Orbit, exchange, repair

RECEIPT = Path(__file__).with_name("result.json")


def prob(x):
    return round(float(np.linalg.norm(x) ** 2), 12)


def launch():
    # Order in each word is 0,12,16. Both original collar records survive.
    arms = repair(0, 6, 3, 0)
    first = arms[0]
    path = Orbit(
        (0, first.term.right, first.term.left), (first.term.flux, 3), first.reserve
    )
    v = np.zeros((len(path.words), 2), complex)
    for arm in arms:
        t = arm.term
        i = path.words.index((0, t.right, t.left))
        if (path.fields[i], path.reserve[i]) != ((t.flux, 3), arm.reserve):
            raise ArithmeticError("Strict launch and release disagree")
        v[i, t.collar[0]] = float(t.amplitude)
    return path, v


def release():
    p, v = launch()
    odd = (np.eye(len(v)) - p.occupied_swap()) / 2
    gates = [p.gate(k) for k in (0, 1)]
    flipped = abs(v).astype(complex)
    copied = np.hstack(
        [v * (p.reserve[:, None] == right) for right in sorted(set(p.reserve))]
    )
    # Read the location of the lower and the adjacent loads separately
    # from the joint, work-returning sign measurement.
    home = [w[0] == 5 for w in p.words]
    near = [w[2] != 0 for w in p.words]
    rows = {}
    for n in range(315):
        signs = [prob(odd @ a) for a in (v, flipped, copied)]
        if not np.allclose(signs, (1, 0, 0.5), atol=2e-12, rtol=0):
            raise ArithmeticError("Joint sign control failed")
        if n in (*range(7), 13, 22, 37, 131, 314):
            payments = [prob(v[p.reserve == right]) for right in (0, 9, 18)]
            rows[str(n)] = dict(
                home_lower=prob(v[home]),
                adjacent=prob(v[near]),
                reserve_0_9_18=payments,
                odd=signs[0],
                flipped=signs[1],
                copied=signs[2],
            )
        v, flipped, copied = (gates[n % 2] @ a for a in (v, flipped, copied))
    return dict(
        total_in_eighteenths=p.total,
        support=[p.record(i) for i in range(len(v))],
        terminal=rows,
    )


def relay(export=False):
    # Fresh launch on the same path. A cannot draw nine from empty.
    # B can supply eight. A can now draw one on the changed preparation.
    p = Orbit((1, 4, 5), (0, 3), 0)
    first = p.gate(1) @ p.gate(0)[:, 0]
    rows = []
    # At count two each nonzero term has a distinct B edge reading and
    # A leaves that edge untouched. The alternatives cannot interfere.
    for k in np.flatnonzero(abs(first) > 1e-12):
        exported = int(p.reserve[k]) if export else 0
        t = Orbit(p.words[k], p.fields[k], int(p.reserve[k]) - exported)
        after = t.gate(0)[:, 0] * first[k]
        for j in np.flatnonzero(abs(after) > 1e-12):
            if t.total + exported != p.total:
                raise ArithmeticError("Missing work at extraction")
            rows.append(
                dict(**t.record(j), exported=exported, probability=prob(after[j]))
            )
    return dict(
        start=p.record(0),
        total_in_eighteenths=p.total,
        terminal=rows,
        colour_at_12=round(
            sum(
                right["probability"] for right in rows if right["stock_0_12_16"][1] == 1
            ),
            12,
        ),
    )


def thresholds():
    # Same charged preparations as in the v4 specification, plus the
    # reversed strict source. A full swap takes two isolated visits.
    cases = [
        ("strict_16_to_12", repair, 6, 0, 0),
        ("strict_12_to_16", repair, 0, 6, 3),
        ("neutral_colour", exchange, 4, 1, 0),
        ("equal_price", exchange, 5, 1, -2),
        ("charged_colour", exchange, 5, 1, -1),
    ]
    results = {}
    for name, op, left, right, f in cases:

        def trial(b, op=op, left=left, right=right, f=f):
            y = op(left, right, f, b)
            return y if isinstance(y, tuple) else (y,)

        b = next(k for k in range(10) if trial(k)[0].admitted)
        results[name] = dict(
            left=left,
            right=right,
            initial_field=f,
            first_reserve=b,
            outgoing=sorted(
                [
                    dict(
                        f=t.term.flux,
                        collar=list(t.term.collar) if t.term.collar else None,
                        left=t.term.left,
                        right=t.term.right,
                        b=t.reserve,
                        probability=prob([float(t.term.amplitude)]),
                    )
                    for t in trial(b)
                ],
                key=lambda t: t["f"],
            ),
        )
    return results


def run(mounted=False):
    source = check_chart(mounted)
    if tuple(tuple(c["edge"]) for c in source["contacts"]) != Orbit.edges:
        raise ValueError("Contact order mismatch")
    return dict(
        source=source,
        strict_release=release(),
        relay=relay(),
        extracted=relay(True),
        thresholds=thresholds(),
        receivers=report(),
        funding=budgets(mounted),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    record = run(args.mounted)
    if args.write:
        RECEIPT.write_text(json.dumps(record, indent=2) + "\n")
    else:
        check(record, json.loads(RECEIPT.read_text()))
        print("Work comparison matches receipt.")
