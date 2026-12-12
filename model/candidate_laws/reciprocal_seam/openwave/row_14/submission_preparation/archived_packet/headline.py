"""OpenWave row 14 headline check: the signed charge profile of the neutral three-tag candidate.

Run from the repository root:

    python3 -I -B openwave/14/headline.py

Standard library only. Reads the four receipts in openwave/14/data/ and imports nothing from the research
code. It recomputes the profile readings from the rawest entries the receipts hold: the 92 chamber seams, the
supplied tag layout, the declared charge dictionary and the 58 booked exchanges. It compares every value with
the values the package states and exits nonzero on any mismatch. Two negative controls feed changed inputs
that must be rejected.

One value is read back from a stored summary and is not recomputed: the contact-energy centre (port 6). Its
derivation needs the 48 signed colour words of the singlet and the native swap amplitudes, which the research
check computes (experiments/tagged_profiles/check.py, function charge_profiles). The shells about that centre
are recomputed here.
"""

import json
import sys
from collections import deque
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"

# Declared charge dictionary of the law, in thirds of e, indexed by stock label
# (model/candidate_laws/reciprocal_seam/electric.py, CHARGE_THIRDS). Label 1 is a colour stock,
# label 5 a lower weak stock. This dictionary is a supplied calibration.
CHARGE = (0, 1, 1, 1, 0, -3, -3)
COLOUR, WEAK = 1, 5

# Values the package states (README.md, CELL.md, PR.md, METHOD_NOTE.md).
STATED = {
    "total_charge_thirds": 0,
    "tag_charge_thirds": [2, -1, -1],
    "occupied_ports": [0, 1, 4, 5, 7, 9, 10, 11],
    "load_centres": [0, 5],
    "contact_centre_read_back": [6],
    "load_mean_shells_thirds": ["1", "-1", "0", "0"],
    "contact_mean_shells_thirds": ["0", "2", "-3", "1"],
    "second_moment_e_range_sq": "-1/3",
    "bookings": [11, 36, 11],
    "one_step_enclosed_e_at_centres_0_and_5": ["2/3", "-2/3"],
    "control_28_placements": {"negative": 14, "positive": 14},
    # Derived in this package from the per-centre and mean shells of the receipt (outside the claim).
    "moment_about_centre_0_and_5_alone": ["-7/3", "5/3"],
    "sharp_cut_enclosed_e_load": ["1/3", "0", "0", "0"],
    "sharp_cut_enclosed_e_contact": ["0", "2/3", "-1/3", "0"],
    "receiver_equals_source": True,
}

failures = []


def check(label, got, want):
    ok = got == want
    print(f"{'ok  ' if ok else 'FAIL'} {label}: {got}" + ("" if ok else f" (expected {want})"))
    if not ok:
        failures.append(label)


def load(name):
    raw = (DATA / name).read_bytes()
    return raw, json.loads(raw)


def distances(seams, n=12):
    adj = {i: set() for i in range(n)}
    for a, b in seams:
        adj[a].add(b)
        adj[b].add(a)
    table = {}
    for s in range(n):
        d = {s: 0}
        queue = deque([s])
        while queue:
            u = queue.popleft()
            for v in adj[u]:
                if v not in d:
                    d[v] = d[u] + 1
                    queue.append(v)
        table[s] = d
    return table


def shells(dist, centre, charge):
    """Signed charge in thirds of e on each range shell about one centre."""
    out = [0, 0, 0, 0]
    for p, q in charge.items():
        out[dist[centre][p]] += q
    return out


def mean_shells(dist, centres, charge):
    per = [shells(dist, c, charge) for c in centres]
    return per, [F(sum(v), len(centres)) for v in zip(*per)]


def moment(mean):
    """Signed second moment in e times squared range: sum of r^2 times shell charge, thirds to e."""
    return sum(v * r * r for r, v in enumerate(mean)) / 3


def inner(mean, x):
    """Expected inner charge, in thirds of e, for an aperture that reaches range r with weight x^r."""
    return sum(v * x**r for r, v in enumerate(mean))


def load_centres(dist, ports):
    cost = {i: sum(dist[i][p] ** 2 for p in ports) for i in range(12)}
    least = min(cost.values())
    return sorted(i for i in cost if cost[i] == least)


def replay(route, start, edges):
    """Book full exchanges with the native current write; return stocks, per-port cut readings, currents, b."""
    stocks = list(start)
    cut = [CHARGE[s] for s in stocks]  # balanced opening: each closed one-port cut reads its tag charge
    field = {}
    seams = {tuple(sorted(e)) for e in edges}
    boundary = [sum((stocks[a] != 0) != (stocks[b] != 0) for a, b in edges)]
    for a, b in route:
        if tuple(sorted((a, b))) not in seams:
            raise ValueError(f"booking {a}-{b} is not a chamber seam")
        j = CHARGE[stocks[b]] - CHARGE[stocks[a]]  # charge current written on the booked seam
        cut[a] += j
        cut[b] -= j
        key = (min(a, b), max(a, b))
        field[key] = field.get(key, 0) + (j if a < b else -j)
        stocks[a], stocks[b] = stocks[b], stocks[a]
        if any(cut[i] != CHARGE[stocks[i]] for i in range(len(stocks))):
            raise ValueError("a closed one-port cut differs from its enclosed charge")
        boundary.append(sum((stocks[a2] != 0) != (stocks[b2] != 0) for a2, b2 in edges))
    return stocks, cut, field, boundary


def main():
    sep_raw, sep = load("separation-work.json")
    _, comp = load("tagged-composites.json")
    _, transfer = load("transfer-barrier.json")
    _, result = load("tagged-profiles-result.json")
    profile = result["profile"]

    # Custody: the two row 13 receipts name the chamber receipt by its SHA-256.
    chamber = sha256(sep_raw).hexdigest()
    check("chamber receipt named by tagged-composites", comp["source_sha256"] == chamber, True)
    check("chamber receipt named by transfer-barrier", transfer["chamber_sha256"] == chamber, True)

    # Geometry: three twelve-port cells with one seam pattern and two gateways.
    edges = [tuple(e) for e in sep["edges"]]
    cell = [e for e in edges if max(e) < 12]
    same = all(
        sorted((a + 12 * k, b + 12 * k) for a, b in cell)
        == sorted(e for e in edges if min(e) >= 12 * k and max(e) < 12 * (k + 1))
        for k in range(3)
    )
    check("chamber seams, cell seams, gateways", (len(edges), len(cell), len(edges) - 3 * len(cell), same), (92, 30, 2, True))
    dist = distances(cell)
    check("largest port range on the cell", max(max(d.values()) for d in dist.values()), 3)

    # Supplied preparation (row 13): three colour pairs and two lower weak stocks.
    udd = comp["udd"]
    colours = sorted(p for pair in comp["home_pairs_local"] for p in pair)
    weak = sorted(udd["weak_local_ports"])
    charge = {p: CHARGE[COLOUR] for p in colours}
    charge.update({p: CHARGE[WEAK] for p in weak})
    check("occupied ports", sorted(charge), STATED["occupied_ports"])
    check("occupied ports in the transfer receipt", sorted(transfer["complete_native_transfers"]["udd"]["ports"]), STATED["occupied_ports"])
    check("total charge, thirds", sum(charge.values()), STATED["total_charge_thirds"])
    check("tag charges, thirds", [sum(charge[p] for p in tag) for tag in udd["tag_local_ports"]], STATED["tag_charge_thirds"])

    # Source station 48006002: centres and shells.
    lc = load_centres(dist, charge)
    check("load centres (recomputed)", lc, STATED["load_centres"])
    cc = profile["source"]["contact"]["centres"]
    check("contact centre (read back from the stored summary)", cc, STATED["contact_centre_read_back"])
    lper, lmean = mean_shells(dist, lc, charge)
    cper, cmean = mean_shells(dist, cc, charge)
    check("load shells per centre equal the receipt", lper, profile["source"]["load"]["shell_thirds_by_centre"])
    check("contact shells equal the receipt", cper, profile["source"]["contact"]["shell_thirds_by_centre"])
    check("load mean shells, thirds", list(map(str, lmean)), STATED["load_mean_shells_thirds"])
    check("contact mean shells, thirds", list(map(str, cmean)), STATED["contact_mean_shells_thirds"])
    check("load second moment, e x range^2", str(moment(lmean)), STATED["second_moment_e_range_sq"])
    check("contact second moment, e x range^2", str(moment(cmean)), STATED["second_moment_e_range_sq"])

    # Apertures: inner charge for weight x^r. Load 1 - x; contact x(1 - x)(2 - x).
    grid = [F(k, 256) for k in range(1, 256)]
    check("load inner charge equals 1 - x on the grid", all(inner(lmean, x) == 1 - x for x in grid), True)
    check("contact inner charge equals x(1-x)(2-x) on the grid", all(inner(cmean, x) == x * (1 - x) * (2 - x) for x in grid), True)
    check("both inner charges positive on 255 grid points of (0,1)", all(inner(m, x) > 0 for m in (lmean, cmean) for x in grid), True)
    check("complement apertures read the negative (neutral total)", [str(sum(lmean)), str(sum(cmean))], ["0", "0"])

    # Tied load centres read separately (diagnostic of the tie rule).
    one_step = [str(F(s[0] + s[1], 3)) for s in lper]
    check("enclosed charge to range 1 at centres 0 and 5, e", one_step, STATED["one_step_enclosed_e_at_centres_0_and_5"])
    per_moment = [str(moment([F(v) for v in s])) for s in lper]
    check("second moment about centre 0 alone and centre 5 alone (outside the claim)", per_moment,
          STATED["moment_about_centre_0_and_5_alone"])
    centre5_mid = inner([F(v) for v in lper[1]], F(3, 4))
    print(f"info inner charge about centre 5 alone at x = 3/4, thirds: {centre5_mid}")

    # Sharp nested cuts: enclosed charge to range R, in e (outside the claim, which uses weights x^r).
    def enclosed(mean):
        return [str(sum(mean[: r + 1]) / 3) for r in range(4)]

    check("sharp cut enclosed charge about the load centres, e", enclosed(lmean), STATED["sharp_cut_enclosed_e_load"])
    check("sharp cut enclosed charge about the contact centre, e", enclosed(cmean), STATED["sharp_cut_enclosed_e_contact"])

    # Control: all 28 placements of the two lower weak stocks among the eight occupied ports, load centres fixed.
    signs = {}
    occupied = sorted(charge)
    for w in combinations(occupied, 2):
        q = {p: (CHARGE[WEAK] if p in w else CHARGE[COLOUR]) for p in occupied}
        s = sum(sum(q[p] * dist[c][p] ** 2 for p in occupied) for c in lc)
        sign = "positive" if s > 0 else "negative" if s < 0 else "zero"
        signs[sign] = signs.get(sign, 0) + 1
    check("28 placements: signs of the load-centred moment", signs, STATED["control_28_placements"])
    check("28 placements equal the receipt", signs, profile["all_28_charge_assignments_at_fixed_load"])

    # Transfer: 58 booked full exchanges from home 48006002 (ports 12-23) to receiver 48006004 (ports 24-35).
    t = transfer["complete_native_transfers"]["udd"]
    parts = [len(t["tag_setup"]), len(t["delivery"]), len(t["tag_sort"])]
    check("bookings: tag setup, delivery, tag sort", parts, STATED["bookings"])
    check("bookings in the profile receipt", sum(parts), profile["bookings"])
    route = [tuple(x) for x in t["tag_setup"] + t["delivery"] + t["tag_sort"]]
    start = [0] * 36
    for p in colours:
        start[12 + p] = COLOUR
    for p in weak:
        start[12 + p] = WEAK
    stocks, cut, field, boundary = replay(route, start, edges)
    check("occupied-vacant seams after each booking equal the receipt", boundary, t["cuts_by_booking"])
    net = sorted([a, b, j] for (a, b), j in field.items() if j)
    check("net seam currents equal the receipt", net, sorted(t["nonzero_final_electric_changes"]))
    receiver = {p: cut[24 + p] for p in range(12) if cut[24 + p]}
    check("receiver cut readings equal the source tag charges", receiver == charge, STATED["receiver_equals_source"])
    check("home and spectator vacant after delivery", all(stocks[i] == 0 for i in range(24)), True)
    rlc = load_centres(dist, receiver)
    rl, rlmean = mean_shells(dist, rlc, receiver)
    rc, rcmean = mean_shells(dist, profile["receiver"]["contact"]["centres"], receiver)
    check("receiver load shells equal the receipt", rl, profile["receiver"]["load"]["shell_thirds_by_centre"])
    check("receiver contact shells equal the receipt", rc, profile["receiver"]["contact"]["shell_thirds_by_centre"])
    check("receiver second moments, e x range^2", [str(moment(rlmean)), str(moment(rcmean))], [STATED["second_moment_e_range_sq"]] * 2)

    # Negative control 1: a changed charge placement on the same eight ports must be rejected.
    moved = {p: CHARGE[COLOUR] for p in occupied}
    moved[0] = moved[1] = CHARGE[WEAK]
    _, mmean = mean_shells(dist, lc, moved)
    rejected1 = str(moment(mmean)) != STATED["second_moment_e_range_sq"]
    print(f"{'ok  ' if rejected1 else 'FAIL'} negative control 1 (lower weak stocks moved to ports 0 and 1): "
          f"moment {moment(mmean)} differs from the stated -1/3, input rejected" if rejected1 else
          "FAIL negative control 1 was not rejected")
    if not rejected1:
        failures.append("negative control 1")

    # Negative control 2: a route with its last booking dropped must be rejected.
    try:
        _, cut2, _, _ = replay(route[:-1], start, edges)
        rejected2 = {p: cut2[24 + p] for p in range(12) if cut2[24 + p]} != charge
        reason = "receiver cut readings differ from the source tag charges"
    except ValueError as err:
        rejected2, reason = True, str(err)
    print(f"{'ok  ' if rejected2 else 'FAIL'} negative control 2 (last of 58 bookings dropped): {reason}, input rejected"
          if rejected2 else "FAIL negative control 2 was not rejected")
    if not rejected2:
        failures.append("negative control 2")

    if failures:
        print(f"Mismatch: {', '.join(failures)}")
        return 1
    print("Row 14 headline reproduced: positive inner and negative outer charge on both centre rules at both stations.")
    return 0


if __name__ == "__main__":
    try:
        status = main()
    except (KeyError, IndexError, TypeError, ValueError) as err:
        print(f"FAIL the receipts do not support the stated readings: {type(err).__name__}: {err}")
        status = 1
    sys.exit(status)
