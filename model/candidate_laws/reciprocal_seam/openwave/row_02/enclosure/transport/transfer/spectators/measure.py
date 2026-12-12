"""Recover stationary field work without making a booking at either lower."""

import argparse
import cmath
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import subprocess

from ..reciprocal import lead as L

OUT = Path(__file__).with_name("readings.json")
RIM = (996, 1016, 968, 644, 688, 691, 689, 666, 667, 665, 998)
PLANS = (
    ((666, 667), (691, 689), (644, 688), (1016, 968)),
    ((996, 689),),
    ((998, 689),),
    ((996, 968),),
    ((998, 968),),
)
COUNTS = (1, 3, 5, 7, 9)
WEIGHTS = (6561, 567, 11728, 567, 6561)
PILOT = (2, -1, 3)


def average(values):
    return sum(a*b for a, b in zip(WEIGHTS, values, strict=True)) / sum(WEIGHTS)


def ops(plan):
    moves = []
    for i, j in plan:
        a, b = RIM.index(i), RIM.index(j)
        path = RIM[a:b+1] if a < b else RIM[b:a+1][::-1]
        moves.extend(L.endpoint(path))
    return moves


def acquire(station, setup, plan, pilot, held=False):
    """Raw local electric changes, or an alternative coherent booking."""
    moves = ops(plan)
    assert not {664, 999}.intersection(x for move in moves for x in move)
    assert L.swap(station, moves) == L.swap(station, plan)
    _, w = setup.trial(station, moves)
    w = tuple(w)
    comparison = setup.checks.pop()
    g = tuple(map(F, comparison["initial"]))
    chart = setup.chart
    inc = tuple(x + sum(u*chart.column(j)[i] for j, u in enumerate(pilot))
                for i, x in enumerate(g))
    phase = L.m.t.phase
    rows = []
    for n in COUNTS:
        e, _ = chart.trajectory(inc, n)[n]
        setup.checks.append(dict(comparison, initial=list(map(str, e))))
        if held:
            late, early = [(w, n + 1)], [(w, n)]
            k = phase.phase_kappa(chart, inc, late, early)
            assert k == phase.phase_kappa_from_records(chart, inc, late, early)
            visibility = setup.vac.visibility(chart, late, early, 18)
            assert abs(k / 18) < 1 and visibility > 0.97
            rows.append([round(float(x), 13) for x in phase.reading(visibility, float(k/18))])
        else:
            # Compare the changed electric squares on the booked seams.
            # Before averaging this need not be the full quadratic work.
            rows.append(str(sum((2*x + d)*d for x, d in zip(e, w, strict=True))/36))
    return dict(write=list(w), **({"xy": rows} if held else {"electric": rows}))


def decode(bank, cuts, held_squared):
    """Only four electric comparisons, known writes and two local cuts."""
    bills = [average(map(F, row["electric"])) for row in bank]
    products = [(36*b - sum(d*d for d in row["write"]))/2
                for b, row in zip(bills, bank, strict=True)]
    a, b, c, d = products
    visible = (-a + (b+c)/2 + d)/36
    radial = [F(charge**2, degree*36) for charge, degree in cuts]
    held = (2*(c-b+d) + held_squared)/36
    return dict(bills=list(map(str, bills)), products=list(map(str, products)),
                visible=str(visible), radial=list(map(str, radial)),
                stationary=str(visible + sum(radial)), held_phase=str(-held/3))


def run(collider=None):
    source = L.OUT.read_bytes()
    lead = json.loads(source)
    data = json.loads(L.src.reference.OUT.read_bytes())
    native = json.loads(L.src.OUT.read_bytes())["native"]
    if collider:
        assert L.src.acquire(collider, data) == native
    assert (data["manifest_sha256"], data["lead"]) == (lead["manifest_sha256"], lead["lead"])
    setup = L.Lead(data)
    sites = (lead["source"], lead["other_lower"])
    assert set(setup.sites) - set(sites) == {L.BASE + x for x in RIM}
    links = [(i - L.BASE, j - L.BASE) for i, j in setup.links]
    assert set(e for e in links if not set(e) & {664, 999}) == {
        tuple(sorted(e)) for e in zip(RIM, RIM[1:])
    }
    station = {int(x)-L.BASE: lab for x, lab in native["initial"].items()}
    assert (station[664], station[688], station[999]) == (6, 0, 5)
    station.update({664: 5, 688: 4})
    loads = data["source"]["load_and_thirds"]
    for x in setup.sites:
        label = station[x-L.BASE]
        assert loads[str(x)] == [int(label != 0), L.m.t.Q[label]]
    cuts = [[loads[str(x)][1], sum(x in link for link in setup.links)] for x in sites]
    trials = []
    for pilot in ((0, 0, 0), PILOT):
        bank = [acquire(station, setup, plan, pilot) for plan in PLANS[:-1]]
        # Independently count the unit shifts of the withheld 998→968 transfer.
        size = RIM.index(998) - RIM.index(968)
        estimate = decode(bank, cuts, size)
        held = acquire(station, setup, PLANS[-1], pilot, held=True)
        assert sum(x*x for x in held["write"]) == size
        phases = [cmath.phase(L.m.xy(row)) for row in held["xy"]]
        assert abs(average(phases) - F(estimate["held_phase"])) < 1e-11
        trials.append(dict(pilot=list(pilot), bank=bank, estimate=estimate, held=held,
                           mean_phase=round(average(phases), 12)))
    assert trials[0]["estimate"] == trials[1]["estimate"]
    # Use the earlier reversed-transfer answer only after both decodes.
    assert abs(F(estimate["stationary"]) - lead["estimated"][0]) < 1e-10
    if collider:
        payload = dict(links=setup.links, faces=setup.faces, tests=setup.checks)
        subprocess.run(["node", L.OUT.with_suffix(".mjs"), collider], check=True,
                       input=json.dumps(payload).encode())
    return dict(lead=lead["lead"], manifest_sha256=lead["manifest_sha256"],
                reciprocal_sha256=sha256(source).hexdigest(), base=L.BASE,
                sites=list(sites), cuts=cuts, links=links, transfers=PLANS,
                counts=COUNTS, weights=WEIGHTS, trials=trials, single_rest_energy=None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions")
    result = json.loads(json.dumps(run(args.collider)))
    if args.write:
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    L.m.check_readings(result, json.loads(OUT.read_bytes()))
    print("Checked four spectator bills and the held phase on both incident fields.")
