"""Offline headline check of the OpenWave row 22 package on the Reciprocal Seam law.

Run from the repository root:

    python3 -I -B openwave/22/headline.py

Python 3.10 or later, standard library only. The script reads the byte copies in
openwave/22/data/, imports nothing from the research code, makes no network call
and writes no file. It recomputes the row's headline numbers in exact rational
arithmetic where the copied receipts hold the raw inputs, reads back stored
summaries where they do not (and says so), compares every value with the value
the package states, and exits nonzero on any mismatch. Two negative controls
change one input in memory and must be rejected.
"""

from collections import Counter, deque
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
H = F(1, 3)
MISSING = -128

# Values the package states (README.md, PR.md, CELL.md, METHOD_NOTE.md).
STATED = {
    "chart_r24_owners": 901,
    "chart_r24_enrolled_seams": 1149,
    "chart_r24_refused_seams": 147,
    "chart_r24_hexagon_faces": 192,
    "booked_pairs_of_retained_singles": 110,
    "booked_pairs_with_zero_current": 49,
    "neutral_colour_one_contact_transfers": 28,
    "radius4_opening_stationary_minimum": "5/14",
    "opening_wait_only_contrast_r24": "1/2",
    "opening_driven_contrast_r24": "284/729",
    "opening_driven_net_payment_r24": "565/1458",
    "opening_driven_bookings": 197,
    "opening_forward_face_updates": 3,
    "infima_equal_one_half": 8,
    "infima_below_one_half": 20,
    "least_infimum_6dp": "0.339736",
    "original_opening_infimum": "25615/72102",
    "finite_budget_least": "217/486",
    "finite_budget_greatest": "530183/1062882",
    "finite_budget_least_6dp": "0.446502",
    "finite_budget_greatest_6dp": "0.498816",
    "finite_program_waits": [5, 7],
    "finite_program_bookings": [121, 443],
    "reversed_pulses_above_one_half": 20,
    "infima_strictly_above_charge_only_minimum": 27,
    "eight_hop_r24_intervals": [["3.679512", "3.784086"], ["2.187728", "2.230821"]],
    "eight_hop_r12_gap_6dp": "1.166913",
    "one_hop_held_gap_6dp": "0.134688",
    "contact_singlet_minus_octet_mean": "3/4",
    "sector_difference_bounds": ["0", "3/2"],
    "ground_line_difference_6dp": ["1.158424", "1.158426"],
    "mobile_configurations": 552,
    "farthest_routes": 20,
    "route_register_singlet_bare_sharp": ["1", "1/20"],
    "route_register_octet_bare_sharp": ["1/4", "1/80"],
    "relabelling_checks": 1764,
    "relabelling_failures": 0,
    "colour_word_work_difference": "0",
    "material_difference_contact_and_beyond": ["1", "0"],
}


class Mismatch(Exception):
    pass


def require(ok, reason):
    if not ok:
        raise Mismatch(reason)


def load(name):
    return json.loads((DATA / name).read_bytes())


def dec6(x):
    """Round a nonnegative rational to six decimals, half up, as a string."""
    scaled = (F(x) * 10**6 + F(1, 2)).__floor__()
    return f"{scaled // 10**6}.{scaled % 10**6:06d}"


# ---------------------------------------------------------------- the chart

def edge(a, b):
    return ((a, b), 1) if a < b else ((b, a), -1)


def hexagons(neighbors):
    """Each simple six-cycle once, oriented from its least address (enrolled seams only)."""
    faces = []

    def extend(path):
        first, last = path[0], path[-1]
        if len(path) == 6:
            if first in neighbors[last] and path[1] < last:
                faces.append(tuple(path))
            return
        for peer in neighbors[last]:
            if peer > first and peer not in path:
                extend(path + [peer])

    for site in neighbors:
        extend([site])
    return sorted(faces)


def chart(source, radius):
    rows = {p: (offset, ring, tuple(m), tuple(e)) for p, offset, ring, m, e in source["rows"] if ring <= radius}
    neighbors = {p: set() for p in rows}
    primary, slot, refused = {}, {}, 0
    for a, b, sa, sb, ma, mb, rank, wa, wb in source["gateways"]:
        if a not in rows or b not in rows:
            continue
        ea, eb = rows[a][3], rows[b][3]
        if rank is None:
            require(ea[sa] == eb[sb] == MISSING, "a refused seam carries a field reading")
            refused += 1
            continue
        require(a < b and ea[sa] == -eb[sb] != MISSING, "an enrolled seam lacks matching signed readings")
        primary[a, b] = F(ea[sa])
        slot[a, b], slot[b, a] = sa, sb
        neighbors[a].add(b)
        neighbors[b].add(a)
    faces = hexagons(neighbors)
    rims = [[edge(f[i], f[(i + 1) % 6]) for i in range(6)] for f in faces]
    return {"rows": rows, "neighbors": neighbors, "primary": primary, "slot": slot,
            "refused": refused, "faces": faces, "rims": rims}


def bookings(ch):
    """Booked seams, retained single pairs and the neutral/colour transfers, from the signed records."""
    rows, slot = ch["rows"], ch["slot"]
    booked, retained, impulses, transfers = 0, 0, Counter(), []
    for a, b in sorted(ch["primary"]):
        left, right = rows[a], rows[b]
        if left[3][7] != slot[a, b]:
            continue
        booked += 1
        if not (left[2] == right[2] == (1, 1, 1, 255)):
            continue
        retained += 1
        qa, qb = left[3][5], right[3][5]
        impulses[qb - qa] += 1
        if {qa, qb} == {0, 1}:
            home, donor = (a, b) if qa == 0 else (b, a)
            transfers.append((donor, home))
    return booked, retained, impulses, transfers


# ---------------------------------------------------------------- field algebra

def step(ch, e, m):
    """One forward face update at h = 1/3: B' = B - h C^T E, then E' = E + h C B'."""
    for j, rim in enumerate(ch["rims"]):
        m[j] -= H * sum(s * e[k] for k, s in rim)
    for j, rim in enumerate(ch["rims"]):
        for k, s in rim:
            e[k] += H * s * m[j]


def budget(ch, e, m):
    """U(E, B) = (|E|^2 + |B|^2 - h <E, C B>) / 2 in squared-third units."""
    cross = sum(m[j] * sum(s * e[k] for k, s in rim) for j, rim in enumerate(ch["rims"]))
    return (sum(v * v for v in e.values()) + sum(v * v for v in m) - H * cross) / 2


def opening_word(donor, home):
    """One third booked from donor to home: the outward reading of the low-to-high seam."""
    key = (min(donor, home), max(donor, home))
    return key, (F(-1) if donor < home else F(1))


def add_circulation(ch, e, face, count):
    j = ch["faces"].index(tuple(face))
    for k, s in ch["rims"][j]:
        e[k] += count * s


def run_program(ch, donor, home, schedule, background):
    """Opening at tick 0, then the commissioned face circulations of each tick, then a face update.

    Returns the field-contrast budget of active minus withheld copy and the net change of U on the
    active copy, which equals the sum of the local booking payments.
    """
    e = {k: (background.get(k, F(0))) for k in ch["primary"]}
    ref = dict(e)
    m, mref = [F(0)] * len(ch["faces"]), [F(0)] * len(ch["faces"])
    before = budget(ch, e, m)
    key, value = opening_word(donor, home)
    for t, drives in enumerate(schedule):
        if t:
            step(ch, e, m)
            step(ch, ref, mref)
        if t == 0:
            e[key] += value
        for face, count in drives:
            add_circulation(ch, e, face, count)
    diff = {k: e[k] - ref[k] for k in e}
    dm = [a - b for a, b in zip(m, mref)]
    return budget(ch, diff, dm), budget(ch, e, m) - before


def stationary_minimum(ch, donor, home):
    """|P e0|^2 / 2 with P = I - C G^{-1} C^T on the face component that touches the opening seam."""
    key, value = opening_word(donor, home)
    touching = [j for j, rim in enumerate(ch["rims"]) if any(k == key for k, _ in rim)]
    if not touching:
        return F(1, 2)
    by_edge = {}
    for j, rim in enumerate(ch["rims"]):
        for k, s in rim:
            by_edge.setdefault(k, []).append((j, s))
    component, queue = set(touching), deque(touching)
    while queue:
        j = queue.popleft()
        for k, _ in ch["rims"][j]:
            for i, _ in by_edge[k]:
                if i not in component:
                    component.add(i)
                    queue.append(i)
    order = sorted(component)
    index = {j: n for n, j in enumerate(order)}
    n = len(order)
    gram = [[0] * n for _ in range(n)]
    for k, members in by_edge.items():
        for i, si in members:
            if i in index:
                for j, sj in members:
                    gram[index[i]][index[j]] += si * sj
    rhs = [0] * n
    for j in touching:
        for k, s in ch["rims"][j]:
            if k == key:
                rhs[index[j]] += s * int(value)
    x = solve_integer(gram, rhs)
    return (1 - sum(F(r) * xi for r, xi in zip(rhs, x))) / 2


def solve_integer(a, b):
    """Exact solution of a x = b for an integer matrix by fraction-free (Bareiss) elimination."""
    n = len(a)
    m = [row[:] + [b[i]] for i, row in enumerate(a)]
    prev = 1
    for k in range(n - 1):
        if m[k][k] == 0:
            swap = next(i for i in range(k + 1, n) if m[i][k] != 0)
            m[k], m[swap] = m[swap], m[k]
        pivot = m[k][k]
        for i in range(k + 1, n):
            mik = m[i][k]
            row_i, row_k = m[i], m[k]
            for j in range(k + 1, n + 1):
                row_i[j] = (row_i[j] * pivot - mik * row_k[j]) // prev
            row_i[k] = 0
        prev = pivot
    x = [F(0)] * n
    for i in range(n - 1, -1, -1):
        acc = F(m[i][n]) - sum(m[i][j] * x[j] for j in range(i + 1, n))
        require(m[i][i] != 0, "singular face Gram matrix")
        x[i] = acc / m[i][i]
    return x


def three_free_denominator(x):
    d = F(x).denominator
    while d % 3 == 0:
        d //= 3
    return d


def shortest(neighbors, a, b):
    parent, frontier = {a: None}, deque([a])
    while b not in parent:
        require(bool(frontier), "a commanded circuit cannot be reached")
        p = frontier.popleft()
        for q in sorted(neighbors[p] - parent.keys()):
            parent[q] = p
            frontier.append(q)
    route = [b]
    while route[-1] != a:
        route.append(parent[route[-1]])
    return route[::-1]


def exchange_path(path):
    forward = list(zip(path, path[1:]))
    return forward + forward[:-1][::-1]


def booking_count(ch, donor, home, schedule):
    """Number of whole-stock exchanges in the commissioned program, opening included."""
    total = 1
    for drives in schedule:
        for face, count in drives:
            order = list(face[::-1]) if count > 0 else list(face)
            a, b = order[:2]
            neutral = home if a == donor else donor
            placement = exchange_path(shortest(ch["neighbors"], home, a)) + \
                exchange_path(shortest(ch["neighbors"], neutral, b))
            closed = [(a, b)] + exchange_path(order[1:] + [a])
            total += 2 * len(placement) + len(closed) * abs(count)
    return total


# ---------------------------------------------------------------- evaluation

def evaluate(d):
    out = {}
    source = d["source-chart.json"]
    obs = d["source-observations.json"]
    r24 = chart(source, 24)
    out["chart_r24_owners"] = len(r24["rows"])
    out["chart_r24_enrolled_seams"] = len(r24["primary"])
    out["chart_r24_refused_seams"] = r24["refused"]
    out["chart_r24_hexagon_faces"] = len(r24["faces"])
    panel = next(p for p in obs["panels"] if p["radius"] == 24)
    require((panel["owners"], panel["enrolled"], panel["refused"], panel["hexagons"]) ==
            (out["chart_r24_owners"], out["chart_r24_enrolled_seams"], out["chart_r24_refused_seams"],
             out["chart_r24_hexagon_faces"]), "chart census differs from the stored journal panel")
    booked, retained, impulses, transfers = bookings(r24)
    out["booked_pairs_of_retained_singles"] = retained
    out["booked_pairs_with_zero_current"] = impulses[0]
    out["neutral_colour_one_contact_transfers"] = len(transfers)
    outer = obs["outer_camera"]
    require(booked == outer["two_ended_bookings"] and retained == outer["retained_single_pairs"]
            and {str(q): n for q, n in sorted(impulses.items())} == outer["signed_impulse_thirds_at_lower_index"],
            "booking census differs from the stored source observations")

    # The original opening, its commissioned drive and the parked control.
    nw = d["native-work.json"]
    donor, home = nw["donor"], nw["home"]
    require((donor, home) == (source["donor"], source["home"]), "the drive receipt names another opening")
    schedule = [[(tuple(face), n) for face, n in tick] for tick in nw["drive_by_tick"]]
    r4 = chart(source, 4)
    out["radius4_opening_stationary_minimum"] = str(stationary_minimum(r4, donor, home))
    require(out["radius4_opening_stationary_minimum"] == nw["training_face_sector_infimum"],
            "the radius-4 stationary minimum differs from the training infimum of the drive receipt")
    for trial in nw["trials"]:
        ch = r24 if trial["radius"] == 24 else chart(source, trial["radius"])
        parked = [[] for _ in schedule]
        bare_c, bare_w = run_program(ch, donor, home, parked, ch["primary"])
        c, w = run_program(ch, donor, home, schedule, ch["primary"])
        require(str(bare_c) == trial["wait_only"]["field_contrast_budget"]
                and str(bare_w) == trial["wait_only"]["net_payment"],
                f"parked control at radius {trial['radius']} differs from the receipt")
        require(str(c) == trial["closed_drives"]["field_contrast_budget"]
                and str(w) == trial["closed_drives"]["net_payment"],
                f"driven budget or net payment at radius {trial['radius']} differs from the receipt")
        n = booking_count(ch, donor, home, schedule)
        require(n == trial["closed_drives"]["bookings"],
                f"booking count at radius {trial['radius']} differs from the receipt")
        if trial["radius"] == 24:
            out["opening_wait_only_contrast_r24"] = str(bare_c)
            out["opening_driven_contrast_r24"] = str(c)
            out["opening_driven_net_payment_r24"] = str(w)
            out["opening_driven_bookings"] = n
    out["opening_forward_face_updates"] = len(schedule) - 1

    # The 28 one-contact transfers: infima, finite programs and reversed pulses.
    bi = d["booking-infima.json"]
    stored = {(b["donor"], b["home"]): b for b in bi["bookings"]}
    require(set(stored) == set(transfers), "the infimum census names other transfers than the chart")
    half, below, least, budgets, waits, swaps, reversed_above, above_gauss = 0, 0, None, [], [], [], 0, 0
    for key in transfers:
        b = stored[key]
        exact = stationary_minimum(r24, *key)
        require(str(exact) == b["infimum"], f"stored infimum of {key} differs from the exact stationary minimum")
        attained = exact == F(1, 2)
        require(attained == b["attained_on_opening"], f"attainment flag of {key} is wrong")
        require(F(1, 2) >= exact, f"infimum of {key} exceeds the immediate budget")
        above_gauss += bool(b["strictly_above_full_gauss"])
        witness = b["finite_witness"]
        if attained:
            half += 1
            require(witness["pulse"] is None and witness["field_contrast_budget"] == "1/2",
                    f"the half-unit opening {key} carries a pulse")
            continue
        below += 1
        least = exact if least is None else min(least, exact)
        tail = three_free_denominator(2 * exact)
        require(tail != 1 and str(tail) == b["twice_budget_denominator_without_threes"],
                f"denominator test of {key} fails")
        pulse = witness["pulse"]
        sched = [[] for _ in range(witness["waits"] + 1)]
        for t in range(pulse["first_pulse_tick"], witness["waits"] + 1):
            sched[t] = [(tuple(pulse["face"]), pulse["circulations"][t - pulse["first_pulse_tick"]])]
        c, _ = run_program(r24, key[0], key[1], sched, {})
        require(str(c) == witness["field_contrast_budget"],
                f"finite program budget of {key} differs from the receipt")
        require(exact < c < F(1, 2), f"finite program of {key} does not lie between infimum and one half")
        require(three_free_denominator(2 * c) == 1, f"finite program budget of {key} leaves Z[1/3]")
        flipped = [[(f, -n) for f, n in tick] for tick in sched]
        rc, _ = run_program(r24, key[0], key[1], flipped, {})
        reversed_above += rc > F(1, 2)
        budgets.append(c)
        waits.append(witness["waits"])
        swaps.append(witness["bookings"])
    out["infima_equal_one_half"] = half
    out["infima_below_one_half"] = below
    out["least_infimum_6dp"] = dec6(least)
    out["original_opening_infimum"] = stored[donor, home]["infimum"]
    out["finite_budget_least"] = str(min(budgets))
    out["finite_budget_greatest"] = str(max(budgets))
    out["finite_budget_least_6dp"] = dec6(min(budgets))
    out["finite_budget_greatest_6dp"] = dec6(max(budgets))
    out["finite_program_waits"] = [min(waits), max(waits)]
    out["finite_program_bookings"] = [min(swaps), max(swaps)]
    out["reversed_pulses_above_one_half"] = reversed_above
    out["infima_strictly_above_charge_only_minimum"] = above_gauss  # stored flags, read back

    # Charge-only relaxed bounds: stored certified intervals, read back; arithmetic recomputed.
    rp = d["relaxed-potential.json"]
    w = {x["target"]: x for x in rp["inner_witnesses_on_outer_annuli"]}
    intervals = []
    for t in (48006123, 48006722):
        require(w[t]["hops"] == 8, "the witness is not at eight journal contacts")
        lo, hi = w[t]["wired_millionths_at_radii_12_16_24"][2][0], w[t]["open_millionths_at_radii_12_16_24"][2][1]
        intervals.append([dec6(F(lo, 10**6)), dec6(F(hi, 10**6))])
    out["eight_hop_r24_intervals"] = intervals
    hi_low = w[48006123]["wired_millionths_at_radii_12_16_24"][0][0]
    lo_high = w[48006722]["open_millionths_at_radii_12_16_24"][0][1]
    require(hi_low > lo_high, "the radius-12 eight-hop bounds overlap")
    out["eight_hop_r12_gap_6dp"] = dec6(F(hi_low - lo_high, 10**6))
    cases = {(c["donor"], c["home"]): c for c in rp["native_booked_openings"]["cases"]}
    upper = cases[tuple(rp["native_booked_openings"]["higher_held_opening"])]["enrolled_completion_millionths"][0]
    lower = cases[tuple(rp["native_booked_openings"]["lower_held_opening"])]["enrolled_completion_millionths"][1]
    require(upper - lower == rp["native_booked_openings"]["held_gap_at_least_millionths"],
            "the one-hop held gap differs from its stored value")
    out["one_hop_held_gap_6dp"] = dec6(F(upper - lower, 10**6))

    # Colour-sector instrument on the three-cell chamber.
    cc = d["colour-channel.json"]
    cm = cc["contact_multiplet"]
    octet_mean = sum(F(a) * F(p) for a, p in zip(cm["octet_lines"], cm["octet_weights"]))
    require(sum(F(p) for p in cm["octet_weights"]) == 1, "octet weights do not sum to one")
    out["contact_singlet_minus_octet_mean"] = str(F(cm["singlet"]) - octet_mean)
    spectra = cc["singlet_minus_full_octet_block_spectra"]
    lines = [F(x) for x in spectra["separated"] + spectra["contact"]]
    out["sector_difference_bounds"] = [str(min(lines)), str(max(lines))]
    g = cc["unrestricted_ground_intervals_millionths"]
    out["ground_line_difference_6dp"] = [dec6(F(g["singlet"][0] - g["octet"][1], 10**6)),
                                         dec6(F(g["singlet"][1] - g["octet"][0], 10**6))]
    out["mobile_configurations"] = cc["mobile_configurations"]
    for x in cc["destinations"]:
        half_order = (x["first_colour_moment_order"] - 1) // 2
        require(x["terminal_material_words"] == 1, "a destination has several terminal words")
        bare = F(3, 4) * F(1, 4**half_order) * x["return_paths"] ** 2
        sharp = F(3, 4) * F(1, 4**half_order) * x["return_paths"]
        require(str(bare) == x["bare_contrast"] and str(sharp) == x["sharp_electric_contrast"],
                f"first-moment contrast at site {x['colour_site']} differs from 3/4 4^-d N^2")
    far = cc["farthest_return_instrument"]
    out["farthest_routes"] = far["routes"]
    p = far["probabilities"]
    out["route_register_singlet_bare_sharp"] = [p["singlet"]["bare_uniform"][1], p["singlet"]["sharp_electric_uniform"][1]]
    out["route_register_octet_bare_sharp"] = [p["octet"]["bare_uniform"][1], p["octet"]["sharp_electric_uniform"][1]]
    for sector in ("singlet", "octet"):
        for arm in p[sector].values():
            require(sum(F(v) for v in arm) == 1, "a route-register outcome law loses weight")

    # Colour relabelling of the registered seam comparisons (stored summaries, read back).
    cw = d["colour-work.json"]
    require(cw["relabelling_check"]["checks"] == 6 * 49 * 3 * 2, "relabelling check count differs from its scope")
    out["relabelling_checks"] = cw["relabelling_check"]["checks"]
    out["relabelling_failures"] = cw["relabelling_check"]["failures"]
    diffs = {r["work_difference_between_colour_words"] for p in cw["paths"] for r in p["rows"]}
    out["colour_word_work_difference"] = diffs.pop() if len(diffs) == 1 else sorted(diffs)
    contact = {r["material_H_antisymmetric_minus_symmetric"] for p in cw["paths"] for r in p["rows"]
               if r["separation_hops"] == 1}
    beyond = {r["material_H_antisymmetric_minus_symmetric"] for p in cw["paths"] for r in p["rows"]
              if r["separation_hops"] > 1}
    require(len(contact) == len(beyond) == 1, "material difference is not uniform across paths")
    out["material_difference_contact_and_beyond"] = [contact.pop(), beyond.pop()]
    return out


def compare(out):
    bad = [k for k, v in STATED.items() if out.get(k) != v]
    require(not bad, "stated values differ: " + ", ".join(f"{k}={out.get(k)!r} (stated {STATED[k]!r})" for k in bad))


def main():
    names = sorted(p.name for p in DATA.glob("*.json"))
    raw = {n: (DATA / n).read_bytes() for n in names}
    data = {n: json.loads(b) for n, b in raw.items()}
    status = 0
    try:
        out = evaluate(data)
        compare(out)
    except Mismatch as error:
        print(f"FAIL: {error}")
        return 1
    for key, value in out.items():
        print(f"{key}: {value}")

    # Negative controls: one changed input each, which the checks must reject.
    controls = []
    changed = json.loads(raw["booking-infima.json"])
    for b in changed["bookings"]:
        if (b["donor"], b["home"]) == (48006004, 48006002):
            b["infimum"] = "1/2"
    try:
        evaluate({**data, "booking-infima.json": changed})
        controls.append("NOT REJECTED: original opening infimum replaced by 1/2")
        status = 1
    except Mismatch as error:
        controls.append(f"rejected (infimum of the original opening set to 1/2): {error}")
    changed = json.loads(raw["native-work.json"])
    changed["drive_by_tick"][0][0][1] = -changed["drive_by_tick"][0][0][1]
    try:
        evaluate({**data, "native-work.json": changed})
        controls.append("NOT REJECTED: sign of the first commissioned circulation reversed")
        status = 1
    except Mismatch as error:
        controls.append(f"rejected (sign of the first commissioned circulation reversed): {error}")
    for line in controls:
        print("negative control " + line)
    for n in names:
        print(f"sha256 data/{n}: {sha256(raw[n]).hexdigest()}")
    print("read back from stored summaries, not recomputed: strictly-above-charge-only flags, finite-program"
          " booking counts, relaxed-potential intervals, material spectra and ground-line intervals,"
          " route-register probabilities, colour-relabelling counts, colour-word work differences and"
          " material sector differences")
    print("OW-22 headline " + ("passed" if status == 0 else "FAILED"))
    return status


if __name__ == "__main__":
    sys.exit(main())
