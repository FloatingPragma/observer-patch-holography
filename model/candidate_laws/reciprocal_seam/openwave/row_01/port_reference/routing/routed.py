"""Exact occupied-address comparison with one shared vacancy."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import product
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROW = HERE.parents[1]
LAW = ROW.parents[1]
INPUTS = ("U", "L", "D")
# A stock at A is 0, the same stock at C is 1. z = exp(−iπ/6).
SPLIT, UNDO = ("split", 1), ("split", -1)
# Which weak stock moves when C receives the signed chart turn.
ROUTE = {s: (SPLIT, ("chart", s), UNDO) for s in ("U", "L")}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def gate(first, inside):
    """At home then around H at home, then around H at the far station."""
    return (
        (("home", first),)
        + ROUTE["U"]
        + (("home", inside),)
        + ROUTE["U"]
        + ROUTE["L"]
        + (("far", inside),)
        + ROUTE["L"]
    )


ABSOLUTE, RELATIVE = gate(0, 2), gate(2, 1)


def inputs():
    manifest = sha256((LAW / "runs/manifest.json").read_bytes()).hexdigest()
    chart = json.loads((HERE.parent / "chart.json").read_bytes())
    order = json.loads((ROW / "order_stabilizer/readings.json").read_bytes())
    primitive = json.loads((ROW / "primitive_character/returns.json").read_bytes())
    check(
        manifest
        == order["manifest_sha256"]
        == primitive["manifest_sha256"]
        == chart["manifest_sha256"]
        == "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a",
        "manifest",
    )
    # The two router actions are determined by separate, all-or-nothing
    # returns at 17 and 14, before any electric displacements are used.
    cal = chart["occupied_at_17_U_L_D"]
    check(
        cal["selected"] == [1, 0, 0] and cal["opposite_lift"] == [0, 1, 0],
        "router matrix",
    )
    source = order["source"]
    parent = primitive["parent"]
    check(parent["edge"] == source["gates"][1]["edge"], "different parent gate")
    d = parent["away"]["changeThirds"]
    check(d != 0 and d == -parent["back"]["changeThirds"], "unresolved parent")
    terms, advances, weights = [], {}, Counter()
    for path in source["trials"]:
        b = path["birth"]
        i = INPUTS[b["left"] - 4]
        check(b["left"] in (4, 5) and b["left"] + b["right"] == 9, "herald")
        fw, bw = path["away"], path["back"]
        check(
            (fw["left"], fw["right"], bw["left"], bw["right"])
            == (0, b["left"], b["left"], 0),
            "order after full exchange",
        )
        change = fw["changeThirds"]
        check(
            change == -bw["changeThirds"] and advances.setdefault(i, change) == change,
            "inverse",
        )
        weights[i, b["coin"]] += F(b["amplitudeHalves"], 2) ** 2
        terms.append([i, b["right"], b["coin"], change])
    check(
        weights == {(i, k): F(1, 4) for i, k in product(INPUTS[:2], range(2))},
        "branch weights",
    )
    return (
        dict(manifest_sha256=manifest, ports=source["gates"], terms=terms, parent=d),
        (advances["U"], advances["L"], d),
    )


# Twice the real part of z^k is a + b sqrt(3). All path counts are integers.
TWICE_COS = (
    (2, 0),
    (0, 1),
    (1, 0),
    (0, 0),
    (-1, 0),
    (0, -1),
    (-2, 0),
    (0, -1),
    (-1, 0),
    (0, 0),
    (1, 0),
    (0, 1),
)


# The extra compensated half turn uses eighth roots on the quarter control.
# The second coefficient here multiplies sqrt(2).
OCTAVE = ((2, 0), (0, 1), (0, 0), (0, -1), (-2, 0), (0, -1), (0, 0), (0, 1))
PARITY = (("home_chart", "L"),)


def evaluate(stock, shift, program, start=0, order=12):
    """Add amplitudes only where address, signed link and path record agree.
    Return unnormalized integer phase counts, and the power of two in the norm.
    """
    paths = Counter({(start, F(start * shift), None, 0): 1})
    splits = 0
    for op, arg in program:
        out = Counter()
        for (site, flux, record, phase), weight in paths.items():
            advance = 0
            if op == "split":
                out[
                    1 - site,
                    flux + (1 - 2 * site) * shift,
                    record,
                    (phase - (order // 4) * arg) % order,
                ] += weight
            elif op in ("chart", "home_chart"):
                if site == int(op == "chart") and stock in (arg, "D"):
                    advance = order // 2
            elif op in ("home", "far"):
                check(order == 12, "wrong root order for H")
                if site == int(op == "far"):
                    advance = arg * (2 if stock == "D" else 1)
            elif op == "link":
                advance = 4 * flux / arg
                check(advance.denominator == 1, "control outside the exact root grid")
                advance = int(advance)
            elif op == "marker":
                record = site
            else:
                raise ValueError(op)
            out[site, flux, record, (phase + advance) % order] += weight
        paths = out
        splits += int(op == "split")
    check(all(f == site * shift for site, f, _, _ in paths), "unreturned field")
    return paths, 1 << splits


def squared(paths, denominator, table=TWICE_COS):
    """Sum squared moduli in orthogonal sectors."""
    a = b = 0
    for (s, k, f, r), n in paths.items():
        for (t, h, g, u), m in paths.items():
            if (s, k, f) == (t, h, g):
                x, y = table[(r - u) % len(table)]
                a += n * m * x
                b += n * m * y
    return F(a, 2 * denominator), F(b, 2 * denominator)


def phases(stock, shift, program):
    """Certify a diagonal return by subtracting each candidate root exactly."""
    exponents = []
    for site in (0, 1):
        terms, den = evaluate(stock, shift, program, site)
        check(squared(terms, den) == (1, 0), "norm")
        for r in range(12):
            diff = terms.copy()
            diff[site, site * shift, None, r] -= 1 << ((den.bit_length() - 1) // 2)
            if squared(diff, den) == (0, 0):
                exponents.append(r)
                break
        else:
            raise ValueError("non-diagonal or residual field")
    return exponents


def home(stock, shift, program, calibration=None, mark=False, table=TWICE_COS):
    extras = (("marker", 0),) if mark else ()
    if calibration is not None:
        extras += (("link", F(calibration)),)
    paths, den = evaluate(
        stock, F(shift), (SPLIT,) + extras + program + (UNDO,), order=len(table)
    )
    check(squared(paths, den, table) == (1, 0), "splitter norm")
    return squared({key: v for key, v in paths.items() if key[0] == 0}, den, table)


def choices():
    """Each H pair can be surrounded by zero, one or both routers.
    Include either addressed station. Inverting H also reverses each gap.
    """
    actions = set()
    for a, b, site in product(range(2), repeat=3):
        p = ROUTE["U"] * a + ROUTE["L"] * b
        word = p + ((("home", "far")[site], 1),) + ROUTE["L"] * b + ROUTE["U"] * a
        pairs = [phases(stock, 1, word) for stock in INPUTS]
        actions.add(tuple(u - v for u, v in pairs))
    check(
        len(actions) == 8 and all(tuple(-x for x in a) in actions for a in actions),
        "action coverage",
    )
    census = []
    for length in range(5):
        allowed = Counter()
        for indices in product(sorted(actions), repeat=length):
            u, lower, d = (sum(w[k] for w in indices) % 12 for k in range(3))
            if d == 4 and (u + lower) % 12 == d:
                allowed[u, lower] += 1
        census.append(
            dict(
                length=length,
                ordered_settings=8**length,
                pairs=[[u, lower, n] for (u, lower), n in sorted(allowed.items())],
            )
        )
    return dict(actions=sorted(actions), census=census)


def run():
    source, observed = inputs()
    cases = dict(
        released=observed,
        exchange_labels=observed[1::-1] + observed[2:],
        twice=(0, 6, 6),
        halves=(3, 3, 6),
        quarters=(3, 9, 12),
        overcompensated=(-3, 6, 3),
        opposite_parent=(0, 3, -3),
        alias=(-9, 12, 3),
        both_alias=(-18, 21, 3),
    )
    # The pulse programs and choices are the same for every case.
    reports = {}
    for name, shifts in cases.items():
        rows = []
        for j, shift in zip(INPUTS, shifts, strict=True):
            a, b = phases(j, F(shift), ABSOLUTE)
            r, s = phases(j, F(shift), RELATIVE)
            rows.append(
                dict(
                    stock=j,
                    initial_only=[a, b],
                    relative=[r, s],
                    initial_only_home=home(j, shift, ABSOLUTE),
                    material_home=home(j, shift, RELATIVE),
                    link_home=home(j, shift, (), shifts[2]),
                    matched_home=home(j, shift, RELATIVE, shifts[2]),
                    parity_home=home(j, shift, PARITY, shifts[2], table=OCTAVE),
                    marked_home=home(j, shift, RELATIVE, shifts[2], True),
                )
            )
        check([t["initial_only"] for t in rows] == [[0, 4], [4, 0], [4, 4]], "absolute")
        check([t["relative"] for t in rows] == [[2, 2], [4, 0], [6, 2]], "relative")
        check(
            [t["material_home"] for t in rows] == [(1, 0), (F(1, 4), 0), (F(1, 4), 0)],
            "reference",
        )
        check(all(t["marked_home"] == (F(1, 2), 0) for t in rows), "marker")
        check(
            all(t["matched_home"] == (1, 0) for t in rows)
            == (name in {"released", "twice", "alias", "both_alias"}),
            name,
        )
        check(
            all(t["parity_home"] == (1, 0) for t in rows)
            == (name in {"released", "twice", "opposite_parent", "both_alias"}),
            name,
        )
        reports[name] = dict(shifts=shifts, rows=rows)
    return dict(
        source=source,
        routing=choices(),
        probabilities="a + b sqrt(3), except parity_home uses a + b sqrt(2)",
        reports=reports,
    )


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("--write", action="store_true", help="regenerate the receipt")
    args = p.parse_args()
    record = run()
    path = HERE / "routing.json"
    text = json.dumps(record, default=str, indent=2) + "\n"
    if args.write:
        path.write_text(text)
    else:
        check(path.read_text() == text, "changed routing receipt")
    print(record["routing"])
    print(
        {
            name: [x["matched_home"] for x in data["rows"]]
            for name, data in record["reports"].items()
        }
    )
