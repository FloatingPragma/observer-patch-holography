"""Read the retained banks with independent spin-one and two-level formulas."""
import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np


RECEIPT = Path(__file__).with_name("records.json.gz")
PAYLOAD_SHA256 = "25c696540e50dbb65117fa35a77a5063deddc98d890261096fcb0ebb22a611ff"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def authenticate(payload):
    require(hashlib.sha256(payload).hexdigest() == PAYLOAD_SHA256,
            "Published station receipt differs from the archived acquisition")


def read_receipt(path=RECEIPT):
    raw = gzip.decompress(path.read_bytes())
    authenticate(raw)
    return json.loads(raw)


def close(got, expected):
    np.testing.assert_allclose(got, expected, rtol=0, atol=3e-10)


def radius(n):
    return math.sqrt(2 * math.log(2 * 65536 / .01) / n) + 1e-12


def counts(values, shape, n):
    a = np.asarray(values)
    require(isinstance(n, (int, np.integer)) and not isinstance(n, bool) and n >= 0,
            "Invalid bank denominator")
    require(a.shape == shape and a.dtype.kind in "iu" and a.min() >= 0, "Malformed detector bank")
    require(sum(map(int, a.flat)) == n, "Incorrect original-start denominator")
    return a


def outcomes(bank, p, n):
    p = np.asarray(p)
    c = counts(bank["draws"], p.shape, n)
    close(bank["probability"], p)
    require(not np.any(c[p < 1e-14]), "Click on a forbidden outcome")
    require(n > 0 and np.max(abs(c/n - p)) <= radius(n)/2, "Detector counts reject the law")
    return c


def gap(x):
    return math.pi * (1 + math.sqrt(5)) * math.sqrt(x*(4+x)) / 40


def source_panels(panels, seed):
    require([p["negatives"] for p in panels] == list(range(9)), "Incomplete booking census")
    n = 2**20
    bookings = counts([p["original_starts"] for p in panels], (9,), n)
    weights = np.array([math.comb(8, k)/256 for k in range(9)])
    require(np.array_equal(bookings, np.random.default_rng(seed).multinomial(n, weights)),
            "Booking counts do not belong to the declared station seed")
    require(np.max(abs(bookings/n - weights)) <= radius(n)/2, "Unexpected witness counts")
    require(panels[0] == {"negatives": 0, "original_starts": int(bookings[0]),
                          "degenerate_refusals": int(bookings[0])}, "Zero gap counted as a decay")
    for k, panel in enumerate(panels[1:], start=1):
        x = min(2, k/2)
        # Dot product of the two rotation axes. The sum and cross product
        # of the endpoint vectors are perpendicular and of equal squared length.
        c = (4+math.sqrt(2*x))/math.sqrt(6*(4+x))
        donor = [((1-c)/2)**2, (1-c*c)/2, ((1+c)/2)**2]
        host = [(1-c*c)/2, c*c, (1-c*c)/2]
        prep = outcomes(panel["preparation"], np.outer(donor, host), bookings[k])
        emission = np.zeros((2, 4, 4))
        emission[:, 1, 2] = emission[:, 2, 1] = .25
        outcomes(panel["retained_source"], emission, prep[2, 1])
        close([panel["ordinary_transfer"], panel["receiver_charge_excess"]], [0, 0])


def account(bank, admitted, original):
    require(bank["original_starts"] == original, "Substituted source or pilot population")
    losses = bank["terminal_stops"]
    require(all(type(s["count"]) is int and s["count"] >= 0 for s in losses), "Invalid refusal")
    require(sum(s["count"] for s in losses) + admitted == original, "Missing terminal outcomes")


def audit_stages(stops, initial, stages):
    present = initial
    for stop, (label, gain) in zip(stops, stages, strict=True):
        require({k: v for k, v in stop.items() if k not in {"count", "launch_rail"}} == label,
                "Wrong refusal stage, address or period")
        lost = stop["count"]
        require(type(lost) is int and 0 <= lost <= present, "Invalid stage total")
        if gain == 1 or gain == 0:
            require(lost == (0 if gain == 1 else present), "Forbidden stage outcome")
        if present:
            require(abs(lost/present - (1-gain)) <= radius(present)/2, "Unexpected stage losses")
        present -= lost
    return present


def prep_stages():
    from ..weak_inertia.__main__ import preparation

    return [({"kind": "no_emission"}, .5)] + [
        ({k:v for k,v in s.items() if k != "success_probability"}, s["success_probability"])
        for s in preparation(2)["stages"]]


def period_stages(lag):
    from ...row_30.native_record.routing import route

    wire = (1-2**-20)**route(2)["primitives"]
    return [({"kind": k, "period": t}, p) for t in range(lag)
            for k, p in (("divider_refusal", .25), ("wire_timeout", wire), ("gather_refusal", .25))]


def phase_bounds(values, err):
    mag = abs(complex(*values))
    require(mag > err, "Unresolved phase")
    angle = math.atan2(values[1], values[0])
    half = math.asin(err/mag)
    return [angle-half, angle+half]


def read_hand(bank, g, label):
    z = []
    n = 2**30
    for axis, signal in (("X", math.cos(g)), ("Y", -math.sin(g))):
        draws = outcomes(bank["banks"][axis], [(1+signal)/2, (1-signal)/2, 0], n)
        z.append((int(draws[0])-int(draws[1]))/n)
    a, b = phase_bounds(z, math.sqrt(2)*radius(n))
    close(bank[label], [-b, -a])
    require(-b <= g <= -a, "Native phase outside standing measurement")
    return -b, -a


def spatial(bank, q):
    from ...row_30.native_record.routing import route, transposition

    guide = route(2)
    a, b = guide["A"], guide["B"]
    move = transposition(guide["board"], set(a+b), a[1], b[0])
    require(bank["outbound_native_transposition"] == json.loads(json.dumps(move)), "Wrong fringe wire")
    require(bank["physical_comparison_edge"] == [a[0], b[0]], "Wrong fringe port")
    wire = (1-2**-20)**len(move["primitive_swaps"])
    z, errors = [], []
    for key, delta in (("X", 0), ("Y", -math.pi/2)):
        arm = bank["banks"][key]
        n = sum(arm["draws"])
        c = counts(arm["draws"], (2,), n)
        account(arm, n, 2**40)
        stages = prep_stages() + [({"kind": "pilot_outbound_timeout"}, wire)]
        require(n == audit_stages(arm["terminal_stops"], 2**40, stages), "Wrong pilot population")
        close(arm["native_plate_phase"], delta)
        require(n > 0, "No spatial admissions")
        # A coincident phase can survive a loss of visibility. Check each
        # quadrature's native SWAP-minus frequency on the enrolled stock.
        expected_minus = (1 - math.cos(q + delta)) / len(a)
        require(abs(c[1]/n - expected_minus) <= radius(n)/2,
                "Fringe counts reject the enrolled spatial coherence")
        z.append(1-32*c[1]/n)
        errors.append(16*radius(n))
    bounds = phase_bounds(z, math.hypot(*errors))
    close(bank["q_interval_99"], bounds)
    require(bounds[0] <= q <= bounds[1], "Fringe excludes the enrolled winding")
    return sorted(map(abs, bounds))


def current(bank, g, q, lag):
    n = bank["accepted"]
    draws = counts(bank["launch_terminal_rail_counts"], (2, 2), n)
    require(n > 0, "Empty current bank")
    account(bank, n, 2**63)
    require(all(type(s["launch_rail"]) is int and s["launch_rail"] in (0, 1)
                for s in bank["terminal_stops"]), "Unknown refusal cohort")
    for arm in range(2):
        stops = [s for s in bank["terminal_stops"] if s["launch_rail"] == arm]
        stages = prep_stages() + [({"kind": "launch_polarizer_refusal", "A_index": j},
                                   (63-j)/(64-j)) for j in range(32)] + period_stages(lag)
        require(audit_stages(stops, 2**62, stages) == sum(map(int, draws[arm])), "Lost a direction cohort")
    flip = math.sin(g)**2
    if lag == 2:
        flip *= 4*(math.cos(q)*math.cos(g))**2
    for arm in range(2):
        total = sum(map(int, draws[arm]))
        require(flip != 0 or draws[arm, 1-arm] == 0, "Forbidden direction change")
        require(total > 0 and abs(draws[arm, 1-arm]/total-flip) <= radius(total)/2, "Wrong rail transition")
    expected = 1-2*flip
    c = 1-2*(int(draws[0, 1])+int(draws[1, 0]))/n
    ci = (max(-1, c-radius(n)), min(1, c+radius(n)))
    close(bank["computed_correlation"], expected)
    close(bank["correlation_interval_99"], ci)
    require(ci[0] <= expected <= ci[1], "Terminal currents reject the native coin")
    return ci


def flight(panel, g):
    require(0 <= panel["max_native_reduction_error"] < 2e-11, "Native column check failed")
    require(set(panel["windings"]) == {"-1", "1"}, "Missing winding")
    read_hand(panel["standing"], g, "standing_gap_interval_99")
    clock = read_hand(panel["hand"], gap(2)*(3-math.sqrt(5))/2, "elapsed_hand_angle_interval_99")
    curves = {}
    for key, bank in panel["windings"].items():
        q = int(key)*math.tau/32
        qlo, qhi = spatial(bank["spatial"], q)
        first, second = bank["lags"]
        i, j = current(first, g, q, 1)
        k, l = current(second, g, q, 2)
        # Same independent inverse, recomputed from the four counted end points.
        u, v = 1-j, 1-i
        require(4*u-1+k > 0 and 0 < qlo <= qhi < math.pi/2,
                "Unresolved precession denominator or fringe branch")
        low = 1-2*v*v/(4*u-1+k)
        high = 1-2*u*u/(4*v-1+l)
        require(0 < low < high < 1, "Unresolved two-lag measurement")
        m = (math.sin(qlo)*math.sqrt(1/high-1), math.sin(qhi)*math.sqrt(1/low-1))
        close(bank["curvature"], m)
        curves[key] = m
    return curves, clock


def verify(data):
    from .census import archive_census, menu, sensitivity
    from ...row_30.native_record.routing import route

    require(data["schema"] == 1 and set(data["labs"]) == {"390091", "390097"}, "Wrong experiment")
    # Rebind the stored histogram to the actual dated bytes. JSON changes
    # the seam tuples into lists during writing.
    require(data["archive"] == json.loads(json.dumps(archive_census())), "Wrong archive")
    rows = menu()
    require(len(data["menu"]) == len(rows), "Wrong setting menu")
    for got, expected in zip(data["menu"], rows, strict=True):
        for field, value in expected.items():
            if isinstance(value, float):
                close(got[field], value)
            else:
                require(got[field] == value, "Wrong booking weights")
    limit = sensitivity()
    for field, value in limit.items():
        if isinstance(value, list):
            close(data["resolution"][field], value)
        else:
            require(data["resolution"][field] == value, "Wrong bank-size boundary")
    for seed, lab in data["labs"].items():
        source_panels(lab["source"], int(seed))
        ref, timer = flight(lab["fixed_reference"], gap(2))
        require(set(lab["flights_by_capped_k"]) == {"1","2","3","4"}, "Missing heavy or light flight")
        for key, panel in lab["flights_by_capped_k"].items():
            curves, clock = flight(panel, gap(int(key)/2))
            require(set(panel["ratio_intervals"]) == set(ref), "Missing ratio")
            for w, (a, b) in curves.items():
                lo, hi = ref[w]
                close(panel["ratio_intervals"][w], [a*clock[0]/(hi*timer[1]), b*clock[1]/(lo*timer[0])])
        for lag, bank in zip((1, 2), lab["zero_turn"], strict=True):
            current(bank, 0, math.tau/32, lag)
        require(set(lab["rod"]) == {"0", "1"}, "Missing pulse")
        for key, pulse in lab["rod"].items():
            bank = pulse["actual_terminal_A_port_counts"]
            n = sum(bank)
            counts(bank, (32,), n)
            account(pulse, n, 2**40)
            stages = [({"kind": "no_emission"}, .5), ({"kind": "other_launch_rail"}, .5)] + period_stages(1)
            require(audit_stages(pulse["terminal_stops"], 2**40, stages) == n, "Wrong pulse population")
            ids = pulse["terminal_port_ids"]
            require(ids == route(2)["A"] and ids[0] == pulse["launch_port"], "Wrong pulse chart")
            require(n > 0 and bank[1 if key == "0" else -1] == n, "Pulse missed the adjacent port")


def compare_portable(saved, fresh):
    """Compare the deterministic inputs and decoded ratios of verified banks."""
    for key in ("menu", "archive", "resolution"):
        require(saved[key] == fresh[key], f"Changed law, archive or resource limit: {key}")
    for seed, lab in saved["labs"].items():
        repeats = fresh["labs"][seed]["flights_by_capped_k"]
        for k, panel in lab["flights_by_capped_k"].items():
            for winding, interval in panel["ratio_intervals"].items():
                close(repeats[k]["ratio_intervals"][winding], interval)


if __name__ == "__main__":
    verify(read_receipt())
    print("Verified the booking census, both stations and the measured inertia intervals")
