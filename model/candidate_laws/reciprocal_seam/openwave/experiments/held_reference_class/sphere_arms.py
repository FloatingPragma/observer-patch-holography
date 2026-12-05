"""Closed cuts of the complete Level 2 sphere under two declarations of the opening field (first method).

Run from the RER root:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B \
        model/candidate_laws/reciprocal_seam/openwave/experiments/held_reference_class/sphere_arms.py --archive ARCHIVE

ARCHIVE is the `observations` folder of release 20261203-electric-seams-v1 (RUNS.md). The script reads the Level 2 run
file of RER (checked against the run manifest) through the helper `cut_census.load_level` of
openwave/premises/fractional_endpoints, declares a balanced opening field for each arm before any read (exact
rationals, helper `exact_recount.tree_field` of the same folder), applies the primary repair and the booked exchanges
with the registered code (`electric.repair_terms`, `electric.swap_term`, `electric.ElectricField`) and reads closed
cuts as sums of the facing owners' seam readings.
Arms: U, every held reference reads 0; C, the reference of a home whose stock was prepared at charge q reads -q.
Controls: a planted pair of +e/3 and -e/3 two enrolled hops apart; the colour levels relabelled as charge zero.
Shots 1 to 63 use the cohort rebuilt by the helper `exact_recount.cohort`, compared here with the registered kernel
on shots 1 and 63.

Every cut read here equals the enclosed declared charge by the Gauss comparison, and the script asserts it. The
census checks the field and the reader under each declaration. It is no independent record of the class of a held
reference. Writes sphere-arms.json beside this file.
"""
import argparse
import hashlib
import json
import os
import random
import re
import struct
import sys
from collections import Counter
from contextlib import contextmanager
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
HERE = Path(__file__).resolve().parent
LAW = ROOT / "model/candidate_laws/reciprocal_seam"
PREMISE = LAW / "openwave/premises/fractional_endpoints"
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(PREMISE))

import cut_census  # noqa: E402  helper: first method of the fractional-endpoints record
import exact_recount  # noqa: E402  helper: independent recount of the fractional-endpoints record
from model.candidate_laws.reciprocal_seam import electric  # noqa: E402

OUT = HERE / "sphere-arms.json"
RELEASE = "20261203-electric-seams-v1"
SEED = 2026120113
LEVEL = 2
REGISTERED = (0, 1, 1, 1, 0, -3, -3)
RELABELLED = (0, 0, 0, 0, 0, -3, -3)  # control: the three colour levels read as charge zero
VACANT, WEAK_UP, WEAK_DOWN, DOUBLE = 0, 4, 5, 6


def sha(b):
    return hashlib.sha256(b).hexdigest()


def compact(obj):
    """Indented JSON with every list of numbers or short strings on one line."""
    text = json.dumps(obj, indent=1)
    return re.sub(r"\[\s+([-\w.,\s\"/]+?)\s+\]", lambda m: "[" + re.sub(r",\s+", ", ", m.group(1)) + "]", text) + "\n"


@contextmanager
def calibration(charges):
    """Run the registered electric code with a changed charge table (used by the relabelling control only)."""
    saved = electric.CHARGE_THIRDS
    electric.CHARGE_THIRDS = tuple(charges)
    try:
        yield
    finally:
        electric.CHARGE_THIRDS = saved


def stock_label(shot, key):
    """Level read by `single_charge` of coupled/electric_run.cpp: 1, 2, 3 colour, 4 upper weak, 5 lower weak."""
    trial = 0
    while True:
        byte = hashlib.sha256(b"reciprocal-seam-electric-stock\0" + struct.pack("<4Q", SEED, shot, key, trial)).digest()[0]
        if byte < 255:
            return 1 + byte % 5
        trial += 1


class Sphere:
    def __init__(self, arr):
        self.rows = arr["primary_rows"]
        self.g = arr["neighbors"].astype(np.int64)
        self.rev = arr["reverse"].astype(np.int64)
        self.n, self.seams = cut_census.structure(arr)
        self.adj, self.comp, self.comps = cut_census.components(self.n, self.seams)
        self.edges = [(a, b) for a, s, b, t, st in self.seams]
        self.slot = {}
        for a, s, b, t, st in self.seams:
            self.slot[a, b], self.slot[b, a] = s, t
        self.strict = [(a, b) for a, s, b, t, st in self.seams if st == 1]
        self.load0 = self.rows[:, 0].astype(int)
        self.load1 = self.rows[:, 1].astype(int)
        self.payload = self.rows[:, 2].astype(int)
        self.homes = [v for v in range(self.n) if self.load0[v] == 1]
        self.bookings = []
        for a in range(self.n):
            if self.rows[a, 22] == 1:
                b = int(self.g[a, self.rows[a, 23]])
                self.bookings.append((a, b))
        self.giant = max(self.comps, key=len)
        # raw lists for the cohort rebuild of exact_recount
        self.R = [bytes(self.rows[i]) for i in range(self.n)]
        self.N = [tuple(int(x) for x in self.g[i]) for i in range(self.n)]
        self.V = [tuple(int(x) for x in self.rev[i]) for i in range(self.n)]

    def cohort(self, shot):
        return np.array(exact_recount.cohort(self.n, self.R, self.N, self.V, shot), dtype=np.int64)

    def labels(self, shot, el):
        """Stock label of every owner at preparation and after the primary repair."""
        prep, settled = [0] * self.n, [0] * self.n
        for v in range(self.n):
            prep[v] = VACANT if self.load0[v] == 0 else DOUBLE if self.load0[v] == 2 else stock_label(shot, v)
            assert REGISTERED[prep[v]] == el[v, 5]
            if self.load1[v] != 1:
                settled[v] = VACANT if self.load1[v] == 0 else DOUBLE
            elif self.payload[v] == 2:
                settled[v] = WEAK_UP if el[v, 6] == 0 else WEAK_DOWN
            else:
                settled[v] = prep[v]
            assert REGISTERED[settled[v]] == el[v, 6]
        return prep, settled


def compensators(sphere, rho, placement):
    """One static compensating charge per component whose total is not zero."""
    ext = [0] * sphere.n
    for members in sphere.comps:
        total = sum(rho[v] for v in members)
        if len(members) > 1 and total:
            ext[members[0] if placement == "smallest" else members[-1]] = -total
    return ext


class Arm:
    """One declared opening on one shot: reference charges, compensating charges, balanced field, primary repair."""

    def __init__(self, sphere, shot, el, arm, placement, charges=REGISTERED, planted=None, dressing=11):
        self.s, self.arm, self.placement, self.charges = sphere, arm, placement, charges
        prep, settled = sphere.labels(shot, el)
        n = sphere.n
        q_prep = [charges[x] for x in prep]
        self.reference = [(-q_prep[v] if arm == "C" and sphere.load0[v] == 1 else 0) for v in range(n)]
        rho = [q_prep[v] + self.reference[v] for v in range(n)]
        if placement == "home":      # arm C only: the whole compensating charge of each double sits at its home
            assert arm == "C"
            self.ext = [-rho[v] for v in range(n)]
            assert all(x % 3 == 0 for x in self.ext)
        else:
            self.ext = compensators(sphere, rho, placement)
        if planted:
            for v, x in planted.items():
                self.ext[v] += x
        self.static = [self.reference[v] + self.ext[v] for v in range(n)]
        target = [rho[v] + self.ext[v] for v in range(n)]
        if placement == "home" and not planted:
            opening = {}
        else:
            opening = exact_recount.tree_field(sphere.seams, sphere.adj, sphere.comps, target,
                                               random.Random(dressing) if dressing is not None else _NoDressing())
        with calibration(charges):
            self.field = electric.ElectricField(sphere.edges, opening)
            self.opening = {edge: self.field.read(*edge) for edge in sphere.edges}
            div = self.field.divergence()
            assert all(div.get(v, 0) == target[v] for v in range(n)), "opening field is not balanced"
            self.prepared_cut = [self.owner_cut(v) for v in range(n)]
            self.lab = list(prep)
            # Strict services first. An owner takes part in at most one strict write, so every quiet service then
            # meets the labels it met in the ballot order of the law (same order as the Collider replay of the fractional-endpoints record).
            for wanted in (1, 0):
                for a, s, b, t, st in sphere.seams:
                    if (st == 1) != bool(wanted):
                        continue
                    terms = electric.repair_terms(self.lab[a], self.lab[b], self.field.read(a, b))
                    if st == 1:
                        chosen = [x for x in terms if (x.left, x.right) == (settled[a], settled[b])]
                        assert len(terms) == 4 and len(chosen) == 2 and chosen[0].flux == chosen[1].flux
                        term = chosen[0]
                    else:
                        assert len(terms) == 1 and terms[0].flux == terms[0].prior_flux
                        term = terms[0]
                    self.field.apply_term(a, b, term)
                    self.lab[a], self.lab[b] = term.left, term.right
        assert self.lab == settled
        if charges == REGISTERED:    # the field change on every enrolled seam is the archived primary record
            for a, s, b, t, st in sphere.seams:
                assert self.field.read(a, b) - self.opening[a, b] == el[a, s]

    def stock(self, v):
        return self.charges[self.lab[v]]

    def owner_cut(self, v):
        """Sum of the readings of the owners facing v on its enrolled gateways, outward from v, in e/3."""
        total = sum((self.field.read(v, w) for w in self.s.adj[v]), Fraction(0))
        assert total.denominator == 1
        return int(total)

    def pair_cut(self, a, b):
        total = self.field.enclosed({a, b})
        assert Fraction(total).denominator == 1
        return int(total)

    def region_cut(self, region):
        total = Fraction(self.field.enclosed(region))
        assert total.denominator == 1
        return int(total)

    def gauss(self, v):
        return self.stock(v) + self.static[v]

    def exchange(self, a, b):
        """Booked full exchange on the seam (a, b) and its inverse; cuts of a, b and the pair at the three stages."""
        with calibration(self.charges):
            record = [(self.owner_cut(a), self.owner_cut(b), self.pair_cut(a, b))]
            flux0 = self.field.read(a, b)
            for _ in range(2):
                term = electric.swap_term(self.lab[a], self.lab[b], self.field.read(a, b))
                self.field.apply_term(a, b, term)
                self.lab[a], self.lab[b] = term.left, term.right
                assert self.owner_cut(a) == self.gauss(a) and self.owner_cut(b) == self.gauss(b)
                record.append((self.owner_cut(a), self.owner_cut(b), self.pair_cut(a, b)))
            assert self.field.read(a, b) == flux0, "the inverse exchange does not restore the seam"
        return record


class _NoDressing:
    def random(self):
        return 1.0


def classes(values):
    c = Counter(x % 3 for x in values)
    return {str(k): c[k] for k in sorted(c)}


def colour_neutral(q_a, q_b):
    return {q_a, q_b} == {0, 1}


def read_arm(sphere, shot, el, arm, placement, charges=REGISTERED, full=True):
    A = Arm(sphere, shot, el, arm, placement, charges)
    n = sphere.n
    cuts = [A.owner_cut(v) for v in range(n)]
    assert all(cuts[v] == A.gauss(v) for v in range(n)), "a cut differs from the enclosed charge"
    data = [charges[x] for x in sphere.labels(shot, el)[0]]          # reading of the data half at preparation
    home_table = Counter((data[v], cuts[v] % 3) for v in sphere.homes)
    out = {
        "arm": arm, "placement": placement,
        "component_totals_before_compensation_thirds":
            [[len(m), sum(A.gauss(v) - A.ext[v] for v in m)] for m in sphere.comps if len(m) > 1],
        "compensating_charges_thirds": {str(v): A.ext[v] for v in range(n) if A.ext[v]} if placement != "home"
            else {"at_each_double_home": 3, "homes": sum(1 for x in A.ext if x)},
        "compensating_charges_all_whole_units": all(x % 3 == 0 for x in A.ext),
        "load_one_homes": len(sphere.homes),
        "load_one_homes_with_fractional_cut_at_preparation": sum(1 for v in sphere.homes if A.prepared_cut[v] % 3),
        "load_one_homes_with_fractional_cut_before_any_booking": sum(1 for v in sphere.homes if cuts[v] % 3),
        "of_which_hold_a_compensating_charge": sum(1 for v in sphere.homes if cuts[v] % 3 and A.ext[v]),
        "load_one_homes_by_data_half_reading_and_cut_class":
            {f"data{d:+d}_class{c}": k for (d, c), k in sorted(home_table.items())},
        "all_owner_cut_classes": classes(cuts),
        "owner_cuts_digest": sha("".join(f"{v}:{cuts[v]};" for v in range(n)).encode()),
    }
    if full:
        canon, nested_classes = [], Counter()
        for a, b in sphere.strict:
            for r, ball in enumerate(cut_census.nested((a, b), sphere.adj, sphere.comps[sphere.comp[a]])):
                if cut_census.boundary_count(ball, sphere.seams) == 0:
                    continue
                x = A.region_cut(ball)
                assert x == sum(A.gauss(v) for v in ball)
                nested_classes[x % 3] += 1
                canon.append((a, b, r, x))
        out["nested_cuts_around_strict_births"] = len(canon)
        out["nested_cuts_with_nonzero_class"] = nested_classes[1] + nested_classes[2]
        out["nested_cut_classes"] = {str(k): nested_classes[k] for k in sorted(nested_classes)}
        out["nested_digest"] = sha("".join(f"{a},{b},{r},{x};" for a, b, r, x in canon).encode())
        out["_nested"] = canon
    # native bookings of the run
    book, canon = [], []
    for a, b in sphere.bookings:
        qa, qb = A.stock(a), A.stock(b)
        rec = A.exchange(a, b)
        if charges == REGISTERED:
            s = sphere.slot[a, b]
            assert rec[1][0] - rec[0][0] == el[a, 3] - el[a, s] and rec[2][0] - rec[0][0] == el[a, 4] - el[a, s]
        book.append((a, b, qa, qb, rec))
        canon.append(f"{a},{b}:" + ",".join(str(x) for stage in rec for x in stage[:2]) + ";")
    out["native_bookings"] = booking_summary(book)
    out["native_bookings_digest"] = sha("".join(canon).encode())
    # commissioned exchange of every colour home with its lowest-slot neutral enrolled neighbour
    comm, canon, without = [], [], 0
    for v in sphere.homes:
        if REGISTERED[A.lab[v]] != 1:      # homes whose stock is at a colour level (selection by the registered table)
            continue
        choice = None
        for s in range(3):
            if int(sphere.rows[v, 4 + s]) >> 4 == 3:
                continue
            b = int(sphere.g[v, s])
            neutral = sphere.load1[b] == 0 or (sphere.payload[b] == 1 and REGISTERED[A.lab[b]] == 0)
            if neutral:
                choice = b
                break
        if choice is None:
            without += 1
            continue
        qa, qb = A.stock(v), A.stock(choice)
        rec = A.exchange(v, choice)
        comm.append((v, choice, qa, qb, rec))
        canon.append(f"{v},{choice}:" + ",".join(str(x) for stage in rec for x in stage[:2]) + ";")
    out["commissioned_exchanges"] = booking_summary(comm)
    out["commissioned_exchanges"]["colour_homes_without_a_neutral_enrolled_neighbour"] = without
    out["commissioned_exchanges"]["neighbour_is_a_vacant_home"] = sum(1 for _, b, *_r in comm if sphere.load1[b] == 0)
    out["commissioned_exchanges_digest"] = sha("".join(canon).encode())
    out["_changes"] = [[(stage[0] - rec[0][0], stage[1] - rec[0][1]) for stage in rec] for *_x, rec in book + comm]
    # a colour stock moved to a vacant home: while the exchange holds, its own home holds the reference alone
    emptied, origin = [], Counter()
    for kind, exchanges in (("native", book), ("commissioned", comm)):
        for a, b, qa, qb, rec in exchanges:
            if qa == 1 and sphere.load1[b] == 0:
                emptied.append(rec[1][0] - A.ext[a])
            elif qb == 1 and sphere.load1[a] == 0:
                emptied.append(rec[1][1] - A.ext[b])
            else:
                continue
            origin[kind] += 1
    out["home_left_with_its_reference_alone"] = {
        "exchanges_native_and_commissioned": len(emptied),
        "of_which_native": origin["native"], "of_which_commissioned": origin["commissioned"],
        "cut_of_that_home_net_of_compensating_charge_thirds": {str(k): v for k, v in sorted(Counter(emptied).items())}}
    return out, A


def booking_summary(book):
    """Counts over booked exchanges. Stage 0 before, 1 while the stocks are exchanged, 2 after the inverse."""
    mixed = [(a, b, qa, qb, rec) for a, b, qa, qb, rec in book if colour_neutral(qa, qb)]
    pattern_c = pattern_u = class_c = class_u = 0
    for a, b, qa, qb, rec in mixed:
        col, neu = (0, 1) if qa == 1 else (1, 0)   # index of the home that holds the colour stock before
        seq = [(stage[col], stage[neu]) for stage in rec]
        pattern_c += seq == [(0, 0), (-1, 1), (0, 0)]
        pattern_u += seq == [(1, 0), (0, 1), (1, 0)]
        mod = [(x % 3, y % 3) for x, y in seq]
        class_c += mod == [(0, 0), (2, 1), (0, 0)]
        class_u += mod == [(1, 0), (0, 1), (1, 0)]
    first = None
    if mixed:
        a, b, qa, qb, rec = mixed[0]
        first = {"homes": [int(a), int(b)], "stock_charges_before_thirds": [int(qa), int(qb)],
                 "cuts_of_the_two_homes_before_during_after_thirds": [[int(x) for x in stage[:2]] for stage in rec]}
    transfers = Counter(qb - qa for _, _, qa, qb, _ in book)
    return {
        "exchanges": len(book),
        "transfer_into_the_first_home_thirds": {str(k): transfers[k] for k in sorted(transfers)},
        "exchanges_with_a_fractional_home_cut_before": sum(1 for *_x, rec in book if rec[0][0] % 3 or rec[0][1] % 3),
        "exchanges_with_a_fractional_home_cut_during": sum(1 for *_x, rec in book if rec[1][0] % 3 or rec[1][1] % 3),
        "exchanges_with_a_fractional_home_cut_after_inverse": sum(1 for *_x, rec in book if rec[2][0] % 3 or rec[2][1] % 3),
        "pair_cuts_that_change": sum(1 for *_x, rec in book if len({stage[2] for stage in rec}) > 1),
        "pair_cuts_with_nonzero_class": sum(1 for *_x, rec in book if rec[0][2] % 3),
        "after_inverse_equals_before": sum(1 for *_x, rec in book if rec[2] == rec[0]),
        "colour_stock_exchanged_with_neutral_stock": len(mixed),
        "of_these_colour_home_0_to_minus1_to_0_and_other_home_0_to_plus1_to_0": pattern_c,
        "of_these_colour_home_plus1_to_0_to_plus1_and_other_home_0_to_plus1_to_0": pattern_u,
        "of_these_classes_colour_home_0_2_0_and_other_home_0_1_0": class_c,
        "of_these_classes_colour_home_1_0_1_and_other_home_0_1_0": class_u,
        "first_colour_with_neutral": first,
    }


def planted_control(sphere, el):
    """+e/3 at p and -e/3 at the smallest owner two enrolled hops away, on the arm C opening."""
    giant = sphere.giant
    p = giant[len(giant) // 2]
    dist, queue = {p: 0}, [p]
    for x in queue:
        for y in sphere.adj[x]:
            if y not in dist:
                dist[y] = dist[x] + 1
                queue.append(y)
    partner = min(v for v, d in dist.items() if d == 2)
    A = Arm(sphere, 0, el, "C", "smallest", planted={p: 1, partner: -1})
    fractional = [v for v in range(sphere.n) if A.owner_cut(v) % 3]
    seq = {}
    for name, centre in (("endpoint", p), ("partner", partner)):
        seq[name] = [A.region_cut(ball) % 3 for ball in cut_census.nested((centre,), sphere.adj, giant)
                     if cut_census.boundary_count(ball, sphere.seams)][:8]
    B = Arm(sphere, 0, el, "C", "smallest")
    plant = {p: 1, partner: -1}
    assert all(A.ext[v] - plant.get(v, 0) == B.ext[v] for v in range(sphere.n))
    # a weakened reader that leaves out one facing owner at every home with more than one enrolled gateway
    weak = [v for v in range(sphere.n)
            if sum((A.field.read(v, w) for w in sphere.adj[v][:max(1, len(sphere.adj[v]) - 1)]), Fraction(0)) % 3]
    return {"planted_plus_third_at": int(p), "planted_minus_third_at": int(partner), "enrolled_hops_apart": 2,
            "weakened_reader_one_facing_owner_left_out_owners_with_fractional_sum": len(weak),
            "weakened_reader_finds_exactly_the_two_ends": weak == sorted((int(p), int(partner))),
            "owners_with_fractional_cut": fractional,
            "owners_with_fractional_cut_without_the_plant": [v for v in range(sphere.n) if B.owner_cut(v) % 3],
            "class_sequence_around_the_plus_end": seq["endpoint"],
            "class_sequence_around_the_minus_end": seq["partner"],
            "both_ends_found": fractional == sorted((int(p), int(partner))),
            "planted_owners_preparation_load_and_data_half_reading_thirds":
                {str(int(v)): [int(sphere.load0[v]), int(el[v, 5])] for v in (p, partner)},
            "compensating_charges_thirds_beside_the_plant": {str(v): B.ext[v] for v in range(sphere.n) if B.ext[v]},
            "compensating_charges_beside_the_plant_all_whole_units": all(x % 3 == 0 for x in B.ext),
            "read_as_constants_of_the_held_reference":
                f"the plant is the same on all five levels of a home, so it equals the arm C declaration with the "
                f"reference of home {int(p)} shifted by +e/3 and that of home {int(partner)} by -e/3"}


def relabel_control(sphere, el):
    out = {}
    for arm in ("U", "C"):
        res, _ = read_arm(sphere, 0, el, arm, "smallest", charges=RELABELLED)
        res.pop("_changes")
        out[arm] = {
            "load_one_homes_with_fractional_cut_before_any_booking": res["load_one_homes_with_fractional_cut_before_any_booking"],
            "nested_cuts_with_nonzero_class": res["nested_cuts_with_nonzero_class"],
            "native_bookings_with_a_fractional_home_cut_during":
                res["native_bookings"]["exchanges_with_a_fractional_home_cut_during"],
            "commissioned_exchanges": res["commissioned_exchanges"]["exchanges"],
            "commissioned_exchanges_with_a_fractional_home_cut_during":
                res["commissioned_exchanges"]["exchanges_with_a_fractional_home_cut_during"],
            "compensating_charges_all_whole_units": res["compensating_charges_all_whole_units"],
        }
    out["data_half_readings_of_one_third_after_relabelling"] = int(sum(1 for v in sphere.homes
                                                                        if RELABELLED[stock_label(0, v)] % 3))
    return out


def shots(sphere, el0, count=64):
    rows = []
    for shot in range(count):
        el = el0 if shot == 0 else sphere.cohort(shot)
        row = {"shot": shot, "colour_readings_of_the_data_half": int(sum(1 for v in sphere.homes if el[v, 5] == 1))}
        for arm in ("U", "C"):
            A = Arm(sphere, shot, el, arm, "smallest", dressing=None)
            cuts = [A.owner_cut(v) for v in range(sphere.n)]
            assert all(cuts[v] == A.gauss(v) for v in range(sphere.n))
            book = []
            for a, b in sphere.bookings:
                qa, qb = A.stock(a), A.stock(b)
                book.append((a, b, qa, qb, A.exchange(a, b)))
            summary = booking_summary(book)
            totals = [sum(A.gauss(v) - A.ext[v] for v in m) for m in sphere.comps]
            row[arm] = {
                "homes_with_fractional_cut_before": sum(1 for v in sphere.homes if cuts[v] % 3),
                "of_which_hold_a_compensating_charge": sum(1 for v in sphere.homes if cuts[v] % 3 and A.ext[v]),
                "sphere_total_class": sum(totals) % 3,
                "components_with_fractional_total": sum(1 for t in totals if t % 3),
                "compensating_charges_all_whole_units": all(x % 3 == 0 for x in A.ext),
                "bookings_colour_with_neutral": summary["colour_stock_exchanged_with_neutral_stock"],
                "pattern_C": summary["of_these_classes_colour_home_0_2_0_and_other_home_0_1_0"],
                "pattern_U": summary["of_these_classes_colour_home_1_0_1_and_other_home_0_1_0"],
                "bookings_with_fractional_cut_during": summary["exchanges_with_a_fractional_home_cut_during"],
            }
        rows.append(row)
    homes = len(sphere.homes)
    agg = {"shots": count, "load_one_homes_per_shot": homes,
           "colour_readings_total": sum(r["colour_readings_of_the_data_half"] for r in rows),
           "colour_readings_min_max": [min(r["colour_readings_of_the_data_half"] for r in rows),
                                       max(r["colour_readings_of_the_data_half"] for r in rows)]}
    for arm in ("U", "C"):
        agg[arm] = {
            "homes_with_fractional_cut_before_total": sum(r[arm]["homes_with_fractional_cut_before"] for r in rows),
            "of_which_hold_a_compensating_charge": sum(r[arm]["of_which_hold_a_compensating_charge"] for r in rows),
            "home_cuts_read": homes * count,
            "shots_whose_sphere_total_is_fractional": sum(1 for r in rows if r[arm]["sphere_total_class"]),
            "shots_with_a_component_of_fractional_total": sum(1 for r in rows if r[arm]["components_with_fractional_total"]),
            "shots_whose_compensating_charges_are_all_whole": sum(1 for r in rows if r[arm]["compensating_charges_all_whole_units"]),
            "bookings_colour_with_neutral_total": sum(r[arm]["bookings_colour_with_neutral"] for r in rows),
            "class_pattern_C_total": sum(r[arm]["pattern_C"] for r in rows),
            "class_pattern_U_total": sum(r[arm]["pattern_U"] for r in rows),
            "bookings_with_fractional_cut_during_total": sum(r[arm]["bookings_with_fractional_cut_during"] for r in rows),
            "bookings_read": len(sphere.bookings) * count,
        }
    keys = list(rows[0]["U"])
    table = {"columns": ["shot", "colour_readings_of_the_data_half"] + [f"{arm}: {k}" for arm in ("U", "C") for k in keys],
             "rows": [[r["shot"], r["colour_readings_of_the_data_half"]] + [int(r[arm][k]) for arm in ("U", "C") for k in keys]
                      for r in rows]}
    return agg, table


def registered_shots(sphere, check):
    """The rebuild of the electric cohort by exact_recount against the registered kernel, prepared again from the seed."""
    from model.candidate_laws.reciprocal_seam.coupled.native import prepared_sphere
    out = {}
    for shot in check:
        reg = prepared_sphere(LEVEL, SEED, electric_shot=shot)
        assert np.array_equal(reg.rows, sphere.rows)
        out[str(shot)] = {"registered_electric_sha256": sha(np.ascontiguousarray(reg.electric).tobytes()),
                          "rebuilt_equals_registered": bool(np.array_equal(reg.electric.astype(np.int64),
                                                                           sphere.cohort(shot)))}
    return out


def main():
    cli = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    cli.add_argument("--archive", type=Path, required=True)
    cli.add_argument("--skip-registered", action="store_true", help="skip the two kernel regenerations")
    args = cli.parse_args()
    arr, provenance = cut_census.load_level(args.archive, LEVEL)
    sphere = Sphere(arr)
    el0 = arr["electric"].astype(np.int64)
    assert np.array_equal(sphere.cohort(0), el0), "rebuilt shot 0 differs from the archive"
    report = {"release": RELEASE, "seed": SEED, "level": LEVEL, "electric_shot": 0, "inputs": provenance,
              "code_sha256": {name: sha((LAW / name).read_bytes()) for name in
                              ("electric.py", "coupled/electric_run.cpp", "coupled/coupled_run.cpp")},
              "helpers_sha256": {f"openwave/premises/fractional_endpoints/{name}": sha((PREMISE / name).read_bytes())
                                 for name in ("cut_census.py", "exact_recount.py", "cut-census.json")},
              "owners": sphere.n, "enrolled_seams": len(sphere.seams), "strict_births": len(sphere.strict),
              "load_one_homes": len(sphere.homes), "native_bookings": len(sphere.bookings),
              "data_half_readings_at_load_one_homes_thirds":
                  {str(k): v for k, v in sorted(Counter(int(el0[v, 5]) for v in sphere.homes).items())}}
    report["components_of_enrolled_gateways"] = [
        {"owners": len(m), "members_if_small": [int(v) for v in m] if len(m) <= 8 else None,
         "preparation_loads_if_small": [int(sphere.load0[v]) for v in m] if len(m) <= 8 else None,
         "data_half_readings_thirds_if_small": [int(el0[v, 5]) for v in m] if len(m) <= 8 else None,
         "total_of_stock_readings_thirds": int(sum(el0[v, 5] for v in m)),
         "doubles": int(sum(1 for v in m if sphere.load0[v] == 2))} for m in sphere.comps]
    arms, nested, fields, changes = {}, {}, {}, {}
    for arm, placement in (("U", "smallest"), ("U", "largest"), ("C", "smallest"), ("C", "largest"), ("C", "home")):
        res, fields[arm, placement] = read_arm(sphere, 0, el0, arm, placement)
        nested[arm, placement] = res.pop("_nested")
        changes[arm, placement] = res.pop("_changes")
        arms[f"{arm}_{placement}"] = res
    report["shot0"] = arms
    # every change of a home cut under a booked exchange is the same in both arms: the cut comparison separates the
    # arms only through the opening value
    report["changes_of_home_cuts_under_booked_exchanges"] = {
        "exchanges": len(changes["U", "smallest"]),
        "equal_in_arm_U_and_arm_C": sum(x == y for x, y in zip(changes["U", "smallest"], changes["C", "smallest"], strict=True)),
        "equal_across_all_five_openings": sum(len({json.dumps(changes[k][n]) for k in changes}) == 1
                                              for n in range(len(changes["U", "smallest"])))}
    # the registered archive reference R0 (change since preparation) is the arm C field with the doubles compensated at home
    r0 = [(a, b, r, sum(int(el0[v, 6] - el0[v, 5]) for v in ball))
          for a, b in sphere.strict
          for r, ball in enumerate(cut_census.nested((a, b), sphere.adj, sphere.comps[sphere.comp[a]]))
          if cut_census.boundary_count(ball, sphere.seams)]
    report["archive_reference_R0"] = {
        "nested_cuts": len(r0),
        "nested_cuts_equal_to_arm_C_with_doubles_compensated_at_home": sum(x == y for x, y in zip(r0, nested["C", "home"], strict=True)),
        "owner_cuts": sphere.n,
        "owner_cuts_equal_to_arm_C_with_doubles_compensated_at_home": int(sum(
            1 for v in range(sphere.n)
            if fields["C", "home"].owner_cut(v) == int(sum(el0[v, s] for s in range(3) if el0[v, s] != -128)))),
    }
    # the nested readings of arm U, smallest owner, are those of the fractional-endpoints record (its rule R1)
    first = json.loads((PREMISE / "cut-census.json").read_text())["levels"]["2"]["census_shot0"]
    canon = "".join(f"{a},{b},{r},{x},{y[3]};" for (a, b, r, x), y in zip(nested["U", "smallest"], r0, strict=True))
    report["fractional_endpoints_cross_check"] = {"cuts_digest_of_that_record": first["cuts_digest"],
                                                  "this_run_cuts_digest": sha(canon.encode()),
                                                  "equal": sha(canon.encode()) == first["cuts_digest"]}
    report["control_planted_pair"] = planted_control(sphere, el0)
    report["control_colour_relabelled_as_charge_zero"] = relabel_control(sphere, el0)
    if not args.skip_registered:
        report["rebuilt_cohort_against_registered_kernel"] = registered_shots(sphere, (1, 63))
    agg, rows = shots(sphere, el0)
    report["shots_0_63"] = agg
    report["shots_0_63_rows"] = rows
    OUT.write_text(compact(report))
    for key, res in arms.items():
        nb, ce = res["native_bookings"], res["commissioned_exchanges"]
        print(key, "homes fractional before:", res["load_one_homes_with_fractional_cut_before_any_booking"], "of",
              res["load_one_homes"], "; nested nonzero", res["nested_cuts_with_nonzero_class"], "of",
              res["nested_cuts_around_strict_births"], "; native colour-neutral", nb["colour_stock_exchanged_with_neutral_stock"],
              "class pattern C", nb["of_these_classes_colour_home_0_2_0_and_other_home_0_1_0"], "class pattern U",
              nb["of_these_classes_colour_home_1_0_1_and_other_home_0_1_0"], "; commissioned",
              ce["exchanges"], "class pattern C", ce["of_these_classes_colour_home_0_2_0_and_other_home_0_1_0"],
              "class pattern U", ce["of_these_classes_colour_home_1_0_1_and_other_home_0_1_0"])
    print("changes:", report["changes_of_home_cuts_under_booked_exchanges"])
    print("R0:", report["archive_reference_R0"])
    print("digest equal to the fractional-endpoints record:", report["fractional_endpoints_cross_check"]["equal"])
    print("planted:", report["control_planted_pair"])
    print("relabel:", report["control_colour_relabelled_as_charge_zero"])
    print("registered shots:", report.get("rebuilt_cohort_against_registered_kernel"))
    print("shots:", json.dumps(agg))


if __name__ == "__main__":
    main()
