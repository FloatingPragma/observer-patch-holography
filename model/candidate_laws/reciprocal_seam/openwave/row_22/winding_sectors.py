"""Compute the exact fixed-endpoint work infimum over all booked walks in the inner chamber."""

import argparse
from fractions import Fraction
import json

import sympy as sp

from ..receipts import matches
from .field_control import WorkReader, control_certificate, incidence, opening, oriented, shortest
from .source_chart import CAMERA_SHA256, HERE, load_chart, require


def current(chart, path):
    word = sp.zeros(len(chart.edges), 1)
    positions = {e:i for i, e in enumerate(chart.edges)}
    for a, b in zip(path, path[1:]):
        edge, sign = oriented(a, b)
        word[positions[edge]] -= sign
    return word


def report():
    chart = load_chart(4)
    certificate = control_certificate(chart)
    require(certificate["unfilled_cycle_dimension"] == 1, "The single-period calculation needs one unfilled cycle")
    _, raw = incidence(chart)
    c = sp.Matrix(raw.tolist())
    stationary = sp.eye(len(chart.edges)) - c*(c.T*c).inv()*c.T
    # Each non-tree edge closes one integral cycle. These are a basis over Z
    # since every chord can be eliminated by subtracting its own cycle.
    routes = {p: shortest(chart, chart.donor, p) for p in chart.journal_distance}
    tree = {oriented(path[-2], path[-1])[0] for path in routes.values() if len(path)>1}
    periods = []
    for a, b in chart.edges:
        if a in routes and (a, b) not in tree:
            closed = routes[a] + routes[b][::-1]
            periods.append((closed, stationary*current(chart, closed)))
    nonzero = [(path, mode) for path, mode in periods if any(mode)]
    require(len(nonzero) == 1 and len(periods) == c.cols+1, "Changed integer cycle basis")
    loop, v = nonzero[0]
    norm = v.dot(v)

    def minimum(path):
        fixed = stationary*current(chart, path)
        real = -fixed.dot(v)/norm
        n = int(sp.floor(real + sp.Rational(1,2)))
        best = fixed + n*v
        continuous = fixed + real*v
        return {"owner": path[-1], "journal_distance": chart.journal_distance[path[-1]],
                "reference_walk": path, "continuous_optimum_in_periods": str(real), "integer_optimum": n,
                "attainable_infimum": str(best.dot(best)/2), "charge_only_minimum": str(continuous.dot(continuous)/2)}

    # Every reference walk begins with the archived one-third opening. A
    # backtrack is allowed, including for the donor's closed comparison.
    terminals = [minimum([chart.donor]+shortest(chart, chart.home, p)) for p in sorted(routes)]
    path = list(opening(chart, 2))
    control = []
    for winding in (-1, 0, 1):
        reader = WorkReader(chart, 1, None)
        reader.move(path)
        if winding:
            stem = shortest(chart, reader.owner, chart.donor)
            reader.move(stem)
            reader.move(loop if winding == 1 else loop[::-1])
            reader.move(stem[::-1])
        expected = stationary*current(chart, path) + winding*v
        for _ in range(7):
            reader.field.step()
        observed = sp.Matrix([reader.field.read(a,b) for a,b in chart.edges])
        require(stationary*observed == expected and reader.budget() == reader.work,
                "Same-endpoint circuit failed its stationary or work prediction")
        require(all(reader.stocks[p] == (1 if p==path[-1] else 4) for p in chart.owners),
                "Winding circuit changed a material label")
        control.append({"periods": winding, "stationary_budget": str(expected.dot(expected)/2),
                        "period_pointer": str(v.dot(observed)), "terminal_budget": str(reader.work)})
    gaps = [Fraction(x["attainable_infimum"])-Fraction(x["charge_only_minimum"]) for x in terminals]
    require(min(gaps) == 0 and max(gaps) > 0, "Quantized and continuous controls lost their contrast")
    return {"camera_sha256": CAMERA_SHA256, "radius": chart.radius, "fundamental_cycles": len(periods),
            "generator_walk": loop, "squared_period": str(norm), "control_route": path,
            "winding_controls": control, "strictly_positive_gap": sum(g>0 for g in gaps),
            "largest_gap": str(max(gaps)), "terminals": terminals}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = report()
    if args.verify:
        require(matches(HERE / "winding-sectors.json", result), "Different integer winding infimum")
        print(f"Verified the reachable sector infima for {len(result['terminals'])} terminals.")
    else:
        print(json.dumps(result, indent=2))
