"""Clock and endpoint comparisons on the three reversible reservoir preparations."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import factorial
import json
from pathlib import Path

import sympy as sp

from .....electric import CHARGE_THIRDS, swap_term
from ...guard_reconstruction import reservoir as res
from ...guard_reconstruction import sphere_transfer as st
from ...radial_clock_ruler import replay as clock


HERE = Path(__file__).resolve().parent


def hand(reserve_stock, parked=False):
    """Exact initial quadrature slopes of the enrolled two-link material hand."""
    words = list(product((0, 4), repeat=3))
    H = sp.zeros(8)
    for k, word in enumerate(words):
        for a, b in ([(1, 2)] if parked else [(0, 1), (1, 2)]):
            i, j = word[a], word[b]
            turn = swap_term(i, j, 0)
            assert CHARGE_THIRDS[i] == CHARGE_THIRDS[j] == turn.flux == 0
            out = list(word)
            out[a], out[b] = turn.left, turn.right
            H[k, k] += res.KAPPA * (int(i == 4) - int(j == 4))**2 + sp.Rational(1, 2)
            H[words.index(tuple(out)), k] -= sp.Rational(1, 2) * turn.amplitude
    assert H == H.H
    Y = sp.zeros(8)
    for u in (0, 4):
        a, b = (words.index((u, i, j)) for i, j in [(0, 4), (4, 0)])
        Y[a, b], Y[b, a] = -sp.I, sp.I
    left = sp.eye(8)[:, words.index((reserve_stock, 0, 4))]
    right = sp.eye(8)[:, words.index((reserve_stock, 4, 0))]
    slope = sp.I * (H*Y - Y*H)
    def mean(op, prep):
        return Q((prep.H*op*prep)[0] / prep.dot(prep))

    preps = [left, left+right]
    readings = [mean(slope, prep) for prep in preps]
    # A finite comparison including the outcomes where neither orientation is seen.
    # Every derivative of the Heisenberg hand has norm at most (2||H||)^n.
    t, order = Q(1, 64), 12
    norm = max(sum(abs(Q(x)) for x in H.row(i)) for i in range(H.rows))
    error = (2*norm*t)**(order+1) / factorial(order+1)
    predicted = [mean(Y, prep) for prep in preps]
    derivative = Y
    for n in range(1, order+1):
        derivative = sp.I * (H*derivative - derivative*H)
        for j, prep in enumerate(preps):
            predicted[j] += mean(derivative, prep) * t**n / factorial(n)
    error += Q(1, 10**12)  # printed decimal rounding
    assert error < Q(1, 10**9)
    return readings, [round(float(x), 12) for x in predicted]


def native(archive, cut, source, book):
    row = st.small_rows(archive, cut)[1] if cut == "level2" else st.mounted_rows(archive, cut)
    at = st.services(row)
    guard = source["roles"][2]
    donors = source["charge_matched_reference"]["positive_charge_owners"]
    schedule = st.booking(source["roles"])
    reservoirs = [arm["reservoir"] for arm in book]
    unavailable = set(source["roles"] + donors + reservoirs)
    probes = []
    for u in reservoirs:
        candidates = sorted((v, w) for v in at(u) if v not in unavailable
                            for w in at(v) if w not in unavailable and w not in at(u))
        v, w = candidates[0]
        probes.append((u, v, w))
    active, finite = map(list, zip(hand(0), hand(4), strict=True))
    parked = [hand(u, True)[0] for u in (0, 4)]
    assert active == [[1, Q(-17, 2)], [1, Q(17, 2)]]
    assert parked == [[1, 0], [1, 0]]
    assert finite[0][1] < -0.1 and finite[1][1] > 0.1
    totals = []
    count = 0
    for signs in product(range(2), repeat=2):
        common = None
        work = []
        for arm in book:
            u = arm["reservoir"]
            route = arm["route"]
            assert route[0] == guard and route[-1] == u and len(at(u)) == arm["reservoir_degree"]
            hops = list(zip(route, route[1:]))
            assert all(v in at(k) for k, v in hops)
            opening = res.opening(schedule, donors, at, signs, u)
            after = opening
            for e in [*hops, *reversed(hops[:-1])]:
                after = res.stroke(after, e, res.exchange)
            assert len(after) == 16
            assert common is None or after == common
            common = after
            for wave, actual_reserve in ((opening, u), (after, None)):
                for stocks, _, _ in wave:
                    stocks = dict(stocks)
                    for r, v, w in probes:
                        assert stocks.get(v, 4) == stocks.get(w, 4) == 4
                        assert stocks.get(r, 4) == (0 if r == actual_reserve else 4)
            def electric_marks(wave):
                weights = Counter()
                for (stocks, field, marks), amp in wave.items():
                    charge = tuple((i, CHARGE_THIRDS[s]) for i, s in stocks if CHARGE_THIRDS[s])
                    weights[charge, field, marks] += amp**2
                return weights

            assert electric_marks(opening) == electric_marks(after)
            hb = res.energy(opening, at)
            hf = res.energy(after, at)
            assert hf["electric"] == hb["electric"]
            near = lambda i: [j for j in at(i) if guard in (i,j)]
            guard_gain = sum(res.energy(after, near).values()) - sum(res.energy(opening, near).values())
            frequency_gap = active[1][1] - active[0][1]
            predicted = guard_gain - len(at(u))*frequency_gap/2
            material_work = sum(hf.values()) - sum(hb.values())
            assert guard_gain == 25 and predicted == material_work
            work.append(material_work)
            count += len(after)
        assert work == [Q(33, 2), Q(8), Q(-1, 2)]
        totals.append(work)
    # Each column is a before/after pair, not a difference of two final records.
    changes = [[active[1][1] - active[int(p != r)][1] for r in reservoirs]
               for p in reservoirs]
    return dict(guard=guard, branch_comparisons=count, distinct_final_material_field_and_collar_arms_per_orientation=1,
                closed_material_differences=list(map(str, totals[0])), probes=probes,
                three_arm_electric_marks_identical_before_after=True,
                measured_guard_gain=str(guard_gain), reservoir_cost_per_contact_from_hand=str(frequency_gap/2),
                localized_hand_slope=[str(active[0][0]), str(active[1][0])],
                symmetric_hand_slope=[str(active[0][1]), str(active[1][1])],
                finite_exposure="1/64", finite_quadratures_by_vacancy_then_single=finite,
                absolute_quadrature_error_bound="1/1000000000",
                symmetric_hand_changes=[list(map(str, r)) for r in changes],
                parked_hand_slopes=[list(map(str, r)) for r in parked])


def squared_period(record):
    gap = record["received"][1] - record["received"][0]
    return (clock.measured(gap) / clock.measured(record["emitted"]))**2


def geometry_control():
    work = [Q(0), Q(33, 2), Q(8), Q(-1, 2)]
    f, a, b, c = work
    ratio = (f-b)*(a-c)/((f-c)*(a-b))
    assert ratio == -32
    # Different preparation from the material experiment. The exterior branch,
    # coupling, masses and radii are supplied to this synthetic timing apparatus.
    final, gain = Q(1, 6), Q(1, 132)
    records = [clock.acquire(final - gain*w, 2, 4) for w in work]
    F, A, B, C = map(squared_period, records)
    assert A.b < B.a and B.b < F.a and F.b < C.a
    cross = (F-B)*(A-C)/((F-C)*(A-B))
    assert clock.value(ratio) in cross
    d, e = A-F, B-F
    forecast = F + d*e/(e+int(ratio)*(d-e))
    assert forecast.a <= C.b and C.a <= forecast.b
    wrong = clock.acquire(final + gain*work[-1], 2, 4)
    reverse = squared_period(wrong)
    assert reverse.b < forecast.a
    return dict(expected_cross_ratio=str(ratio), source_masses=[str(final-gain*w) for w in work],
                control_mass_per_energy=str(gain), clock_bins=records, cross_ratio_enclosure=clock.display(cross),
                fourth_forecast=clock.display(forecast), fourth_observed=clock.display(C),
                wrong_last_source_bins=wrong, sign_reversal=clock.display(reverse))


def run(archive):
    inputs = {p.name: sha256(p.read_bytes()).hexdigest() for p in
              (st.HERE / "joint-exterior.json", st.HERE / "sphere-transfer.json")}
    joint = json.loads((st.HERE / "joint-exterior.json").read_bytes())
    transfer = json.loads((st.HERE / "sphere-transfer.json").read_bytes())
    out = {}
    for cut in ("level2", 3000, 7904):
        level = "level2" if cut == "level2" else "level202"
        source = (next(s for s in transfer["small_spheres"]["level2"]["sources"] if s["roles"][2] == 304)
                  if level == "level2" else transfer[level])
        out[str(cut)] = native(archive, cut, source, joint[level]["material"]["reservoirs"])
    assert out["3000"] == out["7904"]
    return dict(release=joint["release"], run_manifest_sha256=joint["manifests"], receipt_sha256=inputs,
                native=out, synthetic_static_clock_control=geometry_control())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=st.DEFAULT)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions for the exact comparison.")
    result = run(args.archive)
    output = HERE / "result.json"
    data = json.dumps(result, indent=2) + "\n"
    if args.write:
        output.write_text(data)
    elif data != output.read_text():
        raise SystemExit("Clock records differ")
    print("Verified the common final preparation, material-hand contrasts and four-source clock relation.")
