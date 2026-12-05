"""The complete two-ended record of the rim of one region against the counts of its wiring, method 1.

From the RER root:

    python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/edge_record/edge_record.py

Region: the cut of owners 1 and 25 of the complete Level 1 sphere (80 owners, seed 2026120113, release
20261203-electric-seams-v1). The archived rows of that sphere are read with the archive reader of
premises/area_and_stress/archive_area.py (enrollment, service ranks, home loads, the predecessor-closed set).
Every comparison term comes from the registered electric.repair_terms. The planted law takes the unguarded write
charged_write of the joined-seam prototype.

In exact fractions over the ordinary preparation (home loads independent with odds 1, 5, 1, the Book of the seed
held fixed) the script computes
  * the law of the guard decisions and collar signs at the four rim seams, by a dictionary recursion over the
    predecessor-closed set of the rim;
  * for every home-load word the number of distinct two-ended rim records in one sharp setting (signed collars,
    coins and flux) and of each sub-register, with their weights;
  * the same counts for an interior word that names the two inside home loads alone;
  * the four wiring counts under three home-load words, from the registered journal engine;
  * the controls: the coin law and the census of two-cell cuts of area_and_stress, a planted law tallied by a
    separate function, altered preparations, sub-registers and the registered flux reader on the two births;
  * three bookings of the shared facts between interior word and exterior completion, the spectra of the reduced
    states of one formed pair (a diagnostic of the computation) and the finite identity;
  * the label words of the exposed stocks under two declared alphabets, counted and not read, and how they order
    home-load words against the complete record;
  * the candidate predictions for a ruler on this cut, and two readings for its preparation.
Writes edge-record.json beside this file.
"""
from fractions import Fraction as F
from itertools import product
from math import log2
from pathlib import Path
import importlib.util
import json
import os
import sys

HERE = Path(__file__).resolve().parent
RER = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(RER))
LAW = RER / "model/candidate_laws/reciprocal_seam"
PREMISE = LAW / "openwave/premises/area_and_stress"
spec = importlib.util.spec_from_file_location("archive_area", PREMISE / "archive_area.py")
area = importlib.util.module_from_spec(spec)
spec.loader.exec_module(area)

import numpy as np  # noqa: E402
from model.candidate_laws.reciprocal_seam import electric, engine  # noqa: E402
from model.experiments.joined_seam import replay as prototype  # noqa: E402

INSIDE = (1, 25)
CONTROL_CUT = (1, 3)
QUIET = ("quiet",)
COMPLETE, COIN = "complete (signed collar, coin, flux, own stock)", "coin (the registered coin reader)"
FIVE, ONE = "five labels per single that never formed", "one label per single that never formed"
require = area.require


def frac(x):
    return F(str(x))


# ---------- the registered comparison, as the two ends of a rim seam hold it ----------
def strict_records(load_in, load_out):
    """The four terms of the registered strict write: probability, inside-end record, outside-end record.

    An end's record is (receipt, own signed collar, coin, own outward flux change in thirds of e, own stock).
    The outside end's description is taken from the registered write with the two owners interchanged.
    """
    left, right = electric.SHARP_STOCKS[load_in], electric.SHARP_STOCKS[load_out]
    mine, theirs = electric.repair_terms(left, right), electric.repair_terms(right, left)
    require(len(mine) == len(theirs) == 4, "a strict write has four terms")
    out = []
    for t in mine:
        coin, contrast = t.collar
        mirror = [u for u in theirs if u.collar[0] == coin and (u.left, u.right) == (t.right, t.left)]
        require(len(mirror) == 1, "the other end does not hold exactly one copy of the term")
        u = mirror[0]
        require(u.collar[1] == -contrast and u.flux == -t.flux and abs(u.amplitude) == abs(t.amplitude),
                "the two ends disagree on collar, flux or weight")
        require(contrast == load_in - load_out and t.prior_flux == 0, "the collar is not the incoming load contrast")
        require(prototype.LOADS[t.left] == prototype.LOADS[t.right] == 1, "a strict write does not leave two singles")
        out.append((frac(abs(t.amplitude) ** 2), ("strict", contrast, coin, t.flux, t.left),
                    ("strict", -contrast, coin, -t.flux, t.right)))
    require(sum(p for p, _, _ in out) == 1, "the strict weights do not sum to one")
    return out


def quiet_census():
    """Every ordered pair of stock labels other than double and vacancy: one term, no collar, flux unchanged."""
    count = 0
    for left in range(len(electric.CHARGE_THIRDS)):
        for right in range(len(electric.CHARGE_THIRDS)):
            terms = electric.repair_terms(left, right, 0)
            if {left, right} == {electric.VACANT, electric.DOUBLE}:
                require(len(terms) == 4, "strict pair")
                continue
            t, = terms
            require((t.left, t.right, t.flux, t.amplitude, t.collar) == (left, right, 0, 1, None),
                    "a quiet comparison leaves a record")
            count += 1
    return count


PROJECTIONS = {  # sub-registers of one end's seam record
    COMPLETE: lambda r: r,
    "signed collar, coin and flux": lambda r: r[:4],
    "coin and flux": lambda r: r if r == QUIET else (r[0], r[2], r[3]),
    COIN: lambda r: r if r == QUIET else (r[0], r[2]),
    "flux": lambda r: r if r == QUIET else (r[0], r[3]),
    "signed collar": lambda r: r if r == QUIET else (r[0], r[1]),
    "guard receipt": lambda r: r[:1],
}


def completions(skel):
    """Every two-ended rim record of one skeleton: (probability, inside-end word, outside-end word)."""
    options = []
    for mark in skel:
        if mark == 0:
            options.append([(F(1), QUIET, QUIET)])
        else:
            load_in = 2 if mark > 0 else 0
            options.append(strict_records(load_in, 2 - load_in))
    out = []
    for combo in product(*options):
        p = F(1)
        for q, _, _ in combo:
            p *= q
        out.append((p, tuple(c[1] for c in combo), tuple(c[2] for c in combo)))
    return out


def count_words(records, project):
    """Distinct projected two-ended words, their weights, and whether the weights are equal."""
    law = {}
    for p, inner, outer in records:
        key = (tuple(project(r) for r in inner), tuple(project(r) for r in outer))
        law[key] = law.get(key, 0) + p
    return len(law), len(set(law.values())) == 1, law


BOOKINGS = {  # which registers of the inside ends are booked in the interior outcome
    "home loads only": lambda inner: (),
    "home loads and the inside owners' own stocks": lambda inner: tuple(None if r == QUIET else r[4] for r in inner),
    "home loads, own stocks and the inside ends' readings of collar, coin and flux": lambda inner: inner,
}


def booking_counts(records):
    """For each booking of the shared facts: interior words, and outside-end words left open by each of them."""
    out, equal = {}, True
    for name, g in BOOKINGS.items():
        groups = {}
        for p, inner, outer in records:
            groups.setdefault(g(inner), {})
            groups[g(inner)][outer] = groups[g(inner)].get(outer, 0) + p
        sizes = {len(v) for v in groups.values()}
        require(len(sizes) == 1 and len({sum(v.values()) for v in groups.values()}) == 1,
                "the interior words of one booking differ in weight or in completions")
        equal &= all(len(set(v.values())) == 1 for v in groups.values())
        out[name] = [len(groups), sizes.pop()]
    return out, equal


def pair_spectra(left, right):
    """Nonzero spectrum of the reduced state of register subsets of one formed pair, from the registered
    amplitudes. A diagnostic of the computation, no record of an observer."""
    import sympy as sp
    terms = electric.repair_terms(left, right)
    labels = [{"coin": t.collar[0], "collar": t.collar[1], "stock_in": t.left, "stock_out": t.right, "flux": t.flux}
              for t in terms]
    amps = [sp.nsimplify(t.amplitude) for t in terms]
    names = list(labels[0])

    def spectrum(keep):
        rest = [k for k in names if k not in keep]
        keys = sorted({tuple(lab[k] for k in keep) for lab in labels})
        rho = sp.zeros(len(keys), len(keys))
        for la, a in zip(labels, amps):
            for lb, b in zip(labels, amps):
                if all(la[k] == lb[k] for k in rest):
                    rho[keys.index(tuple(la[k] for k in keep)), keys.index(tuple(lb[k] for k in keep))] += a * b
        require(rho.trace() == 1, "a reduced state is not normalized")
        values = sorted((v for v, mult in rho.eigenvals().items() for _ in range(mult) if v != 0), reverse=True)
        return [str(v) for v in values]

    subsets = {"coin": ["coin"], "inside stock": ["stock_in"], "outside stock": ["stock_out"], "flux": ["flux"],
               "inside stock and flux": ["stock_in", "flux"],
               "inside stock with coin, collar and flux": ["stock_in", "coin", "collar", "flux"],
               "two stocks, collar and flux, without the coin": ["collar", "stock_in", "stock_out", "flux"],
               "all five registers": names}
    by_rest = {}
    for lab, a in zip(labels, amps):
        by_rest.setdefault(tuple(lab[k] for k in names if k != "coin"), {})[lab["coin"]] = a
    return {name: spectrum(keep) for name, keep in subsets.items()}, all(v[0] == v[1] for v in by_rest.values())


# ---------- the cut, its rim and the recursion over the predecessor-closed set ----------
def cut_geometry(inside, nb, seam_of):
    sides, rim = 0, []
    for a in inside:
        for s in range(3):
            b = int(nb[a, s])
            if b in inside:
                continue
            sides += 1
            g = seam_of.get((min(a, b), max(a, b)))
            if g:
                rim.append((g, a, b))
    return sides, rim


def closed_order(rim, local, memo):
    relevant = set()
    for g, _, _ in rim:
        relevant |= area.closed_set(g, local, memo)
    order = sorted(relevant, key=lambda h: (h[2], h[0]))
    return order, sorted({x for h in order for x in h[:2]})


def serve(d, h, rimmap, skel):
    """One enrolled comparison on sharp loads. Returns the skeleton with this seam's mark."""
    a, b = h[0], h[1]
    strict = {d[a], d[b]} == {0, 2}
    if h in rimmap:
        j, x_in = rimmap[h]
        x_out = b if x_in == a else a
        skel = skel[:j] + ((d[x_in] - d[x_out]) if strict else 0,) + skel[j + 1:]
    if strict:
        d[a] = d[b] = 1
    return skel


def skeleton_law(inside, rim, order):
    """Exact law of (inside home loads, guard decision and collar sign at each rim seam)."""
    rimmap = {g: (j, a) for j, (g, a, _) in enumerate(rim)}
    last = {}
    for i, h in enumerate(order):
        last[h[0]] = last[h[1]] = i
    states, seen = {((), (), (None,) * len(rim)): 1}, set()
    for i, h in enumerate(order):
        for x in h[:2]:
            if x in seen:
                continue
            seen.add(x)
            grown = {}
            for (live, homes, skel), w in states.items():
                for v in range(3):
                    key = (tuple(sorted(live + ((x, v),))),
                           tuple(sorted(homes + ((x, v),))) if x in inside else homes, skel)
                    grown[key] = grown.get(key, 0) + w * area.ODDS[v]
            states = grown
        moved = {}
        for (live, homes, skel), w in states.items():
            d = dict(live)
            skel = serve(d, h, rimmap, skel)
            for x in h[:2]:
                if last[x] == i:
                    del d[x]
            key = (tuple(sorted(d.items())), homes, skel)
            moved[key] = moved.get(key, 0) + w
        states = moved
    total = 7 ** len(seen)
    law = {}
    for (live, homes, skel), w in states.items():
        require(live == () and None not in skel and len(homes) == len(inside), "the recursion did not close")
        key = (tuple(v for _, v in homes), skel)
        law[key] = law.get(key, 0) + F(w, total)
    require(sum(law.values()) == 1, "the skeleton law does not sum to one")
    return law, rimmap


def replay_word(word, order, rimmap, nrim):
    d, skel = dict(word), (None,) * nrim
    for h in order:
        skel = serve(d, h, rimmap, skel)
    return skel


def settle_sphere(home, seams):
    """The primary settlement of the whole sphere on sharp loads, in rank order."""
    load, born = [int(v) for v in home], []
    for g in sorted(seams, key=lambda g: g[2]):
        if {load[g[0]], load[g[1]]} == {0, 2}:
            load[g[0]] = load[g[1]] = 1
            born.append(g)
    return load, born


def bits(law):
    return -sum(float(p) * log2(float(p)) for p in law.values() if p)


def order_of_two_draws(joint):
    """Two words drawn independently from a joint law of two counts: the probability that the counts order the
    two words oppositely, and the probability that they order them the same way. A tie in either count is neither."""
    opposite = same = F(0)
    for (a1, b1), p1 in joint.items():
        for (a2, b2), p2 in joint.items():
            if a1 == a2 or b1 == b2:
                continue
            if (a1 < a2) == (b1 < b2):
                same += p1 * p2
            else:
                opposite += p1 * p2
    return opposite, same


def contrast(at_a, at_b):
    """Counts at two words, and the difference of their logarithms: as text, and in bits."""
    ratio = F(at_a, at_b)
    text = "0" if ratio == 1 else f"ln {ratio}" if ratio > 1 else f"-ln({1 / ratio})"
    return [at_a, at_b, text, round(log2(at_a) - log2(at_b), 6)]


# ---------- the planted law: the collar is written at every enrolled comparison ----------
def planted_coin_words(word, order, rim):
    """Law of the coin word of the rim under the unguarded prototype write on every enrolled comparison.

    A separate tally: it does not pass through `completions` and `count_words`, the reader of the main reading.
    """
    rimpos = {g: j for j, (g, _, _) in enumerate(rim)}
    start = {x: (electric.VACANT, 1, electric.DOUBLE)[v] for x, v in word.items()}  # a single: stock label 1
    states = {(tuple(sorted(start.items())), (None,) * len(rim)): F(1)}
    for h in order:
        moved = {}
        for (stocks, coins), p in states.items():
            d = dict(stocks)
            for (coin, _, x, y), amp in prototype.charged_write(d[h[0]], d[h[1]]).items():
                e = dict(d)
                e[h[0]], e[h[1]] = x, y
                c = coins
                if h in rimpos:
                    j = rimpos[h]
                    c = coins[:j] + (coin,) + coins[j + 1:]
                key = (tuple(sorted(e.items())), c)
                moved[key] = moved.get(key, 0) + p * frac(amp ** 2)
        states = moved
    law = {}
    for (_, coins), p in states.items():
        law[coins] = law.get(coins, 0) + p
    require(sum(law.values()) == 1, "the planted law does not sum to one")
    return law


def main(write=True):
    nb, rev, rows, receipts, run = area.load(1)
    seams, local = area.seams_of(nb, rev, rows)
    seam_of = {(g[0], g[1]): g for g in seams}
    memo = {}
    z = np.load(area.RUNS / run["archive"], allow_pickle=False)
    home = [int(v) for v in rows[:, 0]]

    # the replay of this script equals the registered settlement on the registered word
    load, born = settle_sphere(home, seams)
    require(load == [int(v) for v in rows[:, 1]] and sorted(born) == sorted(g for g in seams if g[3]),
            "the replay differs from the archived settlement")

    sides, rim = cut_geometry(INSIDE, nb, seam_of)
    order, owners = closed_order(rim, local, memo)
    law, rimmap = skeleton_law(INSIDE, rim, order)
    quiet_pairs = quiet_census()

    out = {"release": area.RELEASE, "seed": area.SEED, "generated_by": "edge_record.py", "level": 1,
           "owners": len(home), "preparation": "home loads independent with odds 1, 5, 1; Book of the seed held fixed",
           "inputs": {"run_manifest_sha256": area.file_sha(area.RUNS / "manifest.json"),
                      "level1_archive_sha256": run["archive_sha256"],
                      "level1_primary_rows_sha256": run["primary_rows_sha256"],
                      "electric_py_sha256": area.file_sha(LAW / "electric.py"),
                      "engine_py_sha256": area.file_sha(LAW / "engine.py"),
                      "row_schema_json_sha256": area.file_sha(LAW / "coupled/row_schema.json"),
                      "joined_seam_replay_py_sha256": area.file_sha(RER / "model/experiments/joined_seam/replay.py"),
                      "archive_area_py_sha256": area.file_sha(PREMISE / "archive_area.py"),
                      "word_law_json_sha256": area.file_sha(PREMISE / "word-law.json"),
                      "collider_area_json_sha256": area.file_sha(PREMISE / "collider-area.json")}}

    # ---- the registered write as both ends hold it ----
    spectra, coin_factor = pair_spectra(electric.DOUBLE, electric.VACANT)
    require((spectra, coin_factor) == pair_spectra(electric.VACANT, electric.DOUBLE),
            "the two orientations of the write differ in a reduced spectrum")
    out["registered_write"] = {
        "quiet_ordered_stock_pairs_with_one_term_no_collar_flux_unchanged": quiet_pairs,
        "end_record": "(receipt, own signed collar, coin, own outward flux change in thirds of e, own stock label)",
        "inside_double_outside_vacancy": [[str(p), list(a), list(b)] for p, a, b in strict_records(2, 0)],
        "inside_vacancy_outside_double": [[str(p), list(a), list(b)] for p, a, b in strict_records(0, 2)],
        "distinct_values_among_the_four_terms": {
            name: len({f(a) for _, a, _ in strict_records(2, 0)}) for name, f in PROJECTIONS.items()},
        "nonzero_spectrum_of_the_reduced_state_of_register_subsets_of_one_formed_pair": spectra,
        "amplitude_equal_for_both_coin_labels_on_every_other_reading": coin_factor}
    require(out["registered_write"]["distinct_values_among_the_four_terms"] == {
        COMPLETE: 4, "signed collar, coin and flux": 4, "coin and flux": 4, COIN: 2, "flux": 2, "signed collar": 1,
        "guard receipt": 1}, "the term census of the strict write changed")

    # ---- the cut and the four wiring counts under three home-load words ----
    graph, reverse, raw = z["neighbors"], z["reverse"], z["primary_rows"]
    ports, loads = engine.native_inputs(graph, reverse, raw)
    require(loads == home, "the registered engine reads other home loads")
    word_a = {x: home[x] for x in owners}
    word_b = {x: 1 for x in owners}
    word_c = dict(word_a)
    word_c[66] = 1
    require(word_a[66] == 0, "partner 66 is not a vacancy in the registered word")
    words = (("w_A", word_a), ("w_B", word_b), ("w_C", word_c))

    def sphere_word(word):
        full = list(home)
        for x, v in word.items():
            full[x] = v
        return full

    def journal_shape(observer, full):
        j = engine.observer_journal(ports, full, observer)
        return [(v["version"], [(d["port_slot"], d["supplier"], [o for o, _ in d["readings"]])
                                for d in v["deliveries"]]) for v in j["versions"]], j

    def wiring_counts(full):
        shell = set()
        for a in INSIDE:
            _, j = journal_shape(a, full)
            shell |= {o for d in j["versions"][0]["deliveries"] for o, _ in d["readings"]}
        return {"carrier_sides": sides, "enrolled_rim_seams": len(rim),
                "rim_matching": area.matching([(a, b) for _, a, b in rim]),
                "journal_shell": len(shell - set(INSIDE))}

    counts = {name: wiring_counts(sphere_word(w)) for name, w in words}
    require(counts["w_A"] == counts["w_B"] == counts["w_C"], "a wiring count depends on the home-load word")
    shapes_equal = all(journal_shape(a, sphere_word(word_a))[0] == journal_shape(a, sphere_word(word_b))[0]
                       for a in INSIDE)
    require(shapes_equal, "a journal version depends on the home-load word")
    version = np.where(receipts == 65535, -1, receipts >> 4)
    out["cut"] = {"owners_inside": list(INSIDE), "volume_home_records_inside": len(INSIDE),
                  "rim_seams_inside_outside_rank_registered_strict": [[a, b, g[2], int(g[3])] for g, a, b in rim],
                  "four_wiring_counts": counts["w_A"], "same_under_w_A_w_B_w_C": True,
                  "every_journal_version_and_supplier_of_owners_1_and_25_same_under_w_A_and_w_B": shapes_equal,
                  "predecessor_closed_set": {"owners": owners,
                                             "seams_a_b_rank": [[h[0], h[1], h[2]] for h in order]},
                  "journal_version_at_which_owners_1_and_25_hold_every_home_load_of_that_set": [
                      int(max(version[a, x] for x in owners)) for a in INSIDE]}

    # ---- primary reading: counts at a fixed home-load word ----
    def word_reading(word):
        skel = replay_word(word, order, rimmap, len(rim))
        recs = completions(skel)
        registers = {name: count_words(recs, f)[:2] for name, f in PROJECTIONS.items()}
        bookings, equal = booking_counts(recs)
        return {"home_loads_in_the_order_of_the_owners_of_the_set": [word[x] for x in owners],
                "probability_of_the_word": str(F(int(np.prod([area.ODDS[v] for v in word.values()])),
                                                 7 ** len(owners))),
                "rim_skeleton_quiet_0_or_inside_signed_collar": list(skel),
                "crossing_births": sum(1 for m in skel if m),
                "two_ended_words": {name: n for name, (n, _) in registers.items()},
                "every_count_has_equally_weighted_words": equal and all(eq for _, eq in registers.values()),
                "inside_end_words_outside_end_words_and_pairs": [
                    len({a for _, a, _ in recs}), len({b for _, _, b in recs}), len({(a, b) for _, a, b in recs})],
                "bookings_interior_words_and_exterior_completions_of_each": bookings}

    named = {name: word_reading(w) for name, w in words}
    out["home_load_words"] = {"names": {"w_A": "the registered history", "w_B": "every owner of the set single",
                                        "w_C": "the registered history with owner 66 single"}, **named}
    complete_at = {name: named[name]["two_ended_words"][COMPLETE] for name, _ in words}
    coin_at = {name: named[name]["two_ended_words"][COIN] for name, _ in words}

    # the same count for every home-load word: it depends on the skeleton only
    by_k, by_counts = {}, {}
    for (homes, skel), p in law.items():
        k = sum(1 for m in skel if m)
        recs = completions(skel)
        n_full, eq_full, _ = count_words(recs, PROJECTIONS[COMPLETE])
        n_coin, eq_coin, _ = count_words(recs, PROJECTIONS[COIN])
        n_flux, _, _ = count_words(recs, PROJECTIONS["flux"])
        n_sign, _, _ = count_words(recs, PROJECTIONS["signed collar"])
        require((n_full, n_coin, n_flux, n_sign) == (4 ** k, 2 ** k, 2 ** k, 1) and eq_full and eq_coin,
                "a count is not a power of the number of crossing births")
        by_k[k] = by_k.get(k, 0) + p
        by_counts[(n_coin, n_full)] = by_counts.get((n_coin, n_full), 0) + p
    first = json.loads((PREMISE / "word-law.json").read_text())["level_1_cuts"][0]
    require(first["owners_inside"] == list(INSIDE), "the area_and_stress record lists another cut first")
    mine = [str(by_k.get(k, F(0))) for k in (0, 1, 2)]
    out["control_1_coin_law"] = {
        "probability_of_1_2_4_coin_words": mine, "decimal": [round(float(by_k.get(k, 0)), 6) for k in (0, 1, 2)],
        "area_and_stress_word_law_json": first["probability_of_1_2_4_words"],
        "equal": mine == first["probability_of_1_2_4_words"]}
    require(out["control_1_coin_law"]["equal"],
            "CONTROL 1 FAILED: the coin law differs from the area_and_stress record")
    # the same reader on every two-cell cut at the registered word, against the census of area_and_stress
    census = {}
    for a in range(len(home)):
        for sl in range(3):
            b = int(nb[a, sl])
            if a >= b:
                continue
            _, rim2 = cut_geometry((a, b), nb, seam_of)
            order2, owners2 = closed_order(rim2, local, memo)
            recs = completions(replay_word({x: home[x] for x in owners2}, order2,
                                           {g: (j, x) for j, (g, x, _) in enumerate(rim2)}, len(rim2)))
            key = (count_words(recs, PROJECTIONS[COIN])[0], count_words(recs, PROJECTIONS[COMPLETE])[0])
            census[key] = census.get(key, 0) + 1
    theirs = json.loads((PREMISE / "collider-area.json").read_text())["levels"][0]["families"]["two_cell_cuts"]
    out["control_1b_every_two_cell_cut_at_the_registered_word"] = {
        "two_cell_cuts": sum(census.values()),
        "cuts_by_coin_words_and_complete_words": [[c, n, m] for (c, n), m in sorted(census.items())],
        "area_and_stress_cuts_by_boundary_words": theirs["cuts_by_boundary_words"],
        "equal": {f"words {c}": m for (c, _), m in sorted(census.items())} == theirs["cuts_by_boundary_words"]
        and all(n == c * c for c, n in census)}
    require(out["control_1b_every_two_cell_cut_at_the_registered_word"]["equal"],
            "CONTROL 1b FAILED: the census of two-cell cuts differs from the area_and_stress record")
    e_k = sum(k * p for k, p in by_k.items())
    e2, e4 = sum(2 ** k * p for k, p in by_k.items()), sum(4 ** k * p for k, p in by_k.items())
    fine_words = e4 * 7 ** len(owners)
    require(fine_words.denominator == 1, "the number of joint words is not whole")
    out["every_home_load_word"] = {
        "coin_words_and_complete_two_ended_words_with_probability": [
            [c, n, str(p), round(float(p), 6)] for (c, n), p in sorted(by_counts.items())],
        "complete_count_is_4_to_the_crossing_births_and_coin_count_2_to_it": True,
        "mean_crossing_births": str(e_k),
        "mean_log2_complete_count_bits": [str(2 * e_k), round(float(2 * e_k), 6)],
        "finite_identity_with_the_home_word_as_interior_outcome": {
            "note": "each single counted with its five labels; N = sum of d over the equally weighted fine home "
                    "words; deficit = log2(E d) - E log2 d",
            "joint_words_N_with_the_complete_record": int(fine_words),
            "E_coin_count": str(e2), "E_complete_count": str(e4),
            "deficit_bits_coin": round(log2(float(e2)) - float(e_k), 6),
            "deficit_bits_complete": round(log2(float(e4)) - 2 * float(e_k), 6)}}

    # ---- the closing relation with a wiring count as the area: one area and one volume for every word ----
    out["closing_relation_with_a_wiring_count_as_the_area"] = {
        "area_and_volume_the_same_for_w_A_w_B_w_C": True,
        "complete_words_at_w_A_w_B_w_C": [complete_at[name] for name, _ in words],
        "coin_words_at_w_A_w_B_w_C": [coin_at[name] for name, _ in words],
        "least_residual_for_w_A_and_w_B_half_the_difference_of_the_log_counts_bits": {
            "complete record": round((log2(complete_at["w_A"]) - log2(complete_at["w_B"])) / 2, 6),
            "coin register": round((log2(coin_at["w_A"]) - log2(coin_at["w_B"])) / 2, 6)}}

    # ---- secondary reading: the interior word names the two inside home loads alone ----
    region = {}
    for homes in product(range(3), repeat=len(INSIDE)):
        p_i = sum(p for (h, _), p in law.items() if h == homes)
        row = [str(p_i)]
        for name in (COMPLETE, COIN):
            f, cond, shared = PROJECTIONS[name], {}, {}
            for (h, skel), p in law.items():
                if h != homes:
                    continue
                for q, inner, outer in completions(skel):
                    a, b = tuple(f(r) for r in inner), tuple(f(r) for r in outer)
                    cond[b] = cond.get(b, 0) + p * q / p_i
                    shared.setdefault(a, set()).add(b)
            require(sum(cond.values()) == 1, "a conditional law does not sum to one")
            require(max(len(v) for v in shared.values()) == 1, "an inside-end word has two outside partners")
            row += [len(cond), len(set(cond.values())) == 1, str(min(cond.values())), str(max(cond.values())),
                    abs(round(bits(cond), 6))]
        region[str(list(homes))] = row
    out["interior_word_is_the_two_inside_home_loads"] = {
        "columns": ["probability", "complete record: exterior completions", "equally weighted", "least weight",
                    "greatest weight", "entropy in bits", "coin register: exterior completions", "equally weighted",
                    "least weight", "greatest weight", "entropy in bits"],
        "inside_home_loads_of_owners_1_and_25": region}

    # ---- control 2: the planted law ----
    planted = {}
    for cut in (INSIDE, CONTROL_CUT):
        _, rim2 = cut_geometry(cut, nb, seam_of)
        order2, owners2 = closed_order(rim2, local, memo)
        for name, base in (("registered", 0), ("every owner single", 1)):
            w = {x: (home[x] if base == 0 else 1) for x in owners2}
            coins = planted_coin_words(w, order2, rim2)
            planted[f"cut {list(cut)}, word {name}"] = {
                "enrolled_rim_seams": len(rim2), "coin_words": len(coins),
                "equally_weighted": len(set(coins.values())) == 1,
                "registered_law_complete_words": count_words(completions(replay_word(
                    w, order2, {g: (j, a) for j, (g, a, _) in enumerate(rim2)}, len(rim2))),
                    PROJECTIONS[COMPLETE])[0]}
    census = 0
    for left in range(len(prototype.LOADS)):
        for right in range(len(prototype.LOADS)):
            marginal = {}
            for (coin, _, _, _), amp in prototype.charged_write(left, right).items():
                marginal[coin] = marginal.get(coin, 0) + frac(amp ** 2)
            require(marginal == {0: F(1, 2), 1: F(1, 2)}, "the prototype coin is not fair on a stock pair")
            census += 1
    planted["ordered_stock_pairs_on_which_the_prototype_write_leaves_a_fair_coin"] = census
    planted["tally"] = "planted_coin_words, a function apart from the reader of the main reading"
    out["control_2_planted_law_collar_at_every_enrolled_comparison"] = planted
    require(all(v["coin_words"] == 2 ** v["enrolled_rim_seams"] and v["equally_weighted"]
                for v in planted.values() if isinstance(v, dict)),
            "CONTROL 2 FAILED: the planted law does not return 2 to the enrolled rim seams")

    # ---- control 3: altered preparations ----
    outside = [x for x in range(len(home)) if x not in owners]
    full_far = sphere_word(word_a)
    for x in outside:
        full_far[x] = (full_far[x] + 1) % 3     # every home load outside the predecessor-closed set changed
    _, born_far = settle_sphere(full_far, seams)
    _, born_c = settle_sphere(sphere_word(word_c), seams)
    rimset = {g for g, _, _ in rim}
    require(complete_at["w_C"] != complete_at["w_A"], "CONTROL 3 FAILED: the altered preparation leaves the reading")
    out["control_3_altered_preparations"] = {
        "w_C_owner_66_from_vacancy_to_single": {
            "complete_words": complete_at["w_C"],
            "crossing_births_whole_sphere_replay": sum(1 for g in born_c if g in rimset)},
        "every_home_load_outside_the_predecessor_closed_set_changed": {
            "owners_changed": len(outside),
            "crossing_births_whole_sphere_replay": sum(1 for g in born_far if g in rimset),
            "crossing_births_unchanged": sorted(g for g in born_far if g in rimset) == sorted(
                g for g in born if g in rimset)}}
    require(out["control_3_altered_preparations"]["every_home_load_outside_the_predecessor_closed_set_changed"][
        "crossing_births_unchanged"],
        "CONTROL 3 FAILED: a home load outside the predecessor-closed set changes the rim")

    # ---- the label words of the exposed stocks, counted from a declared alphabet and not read on this cut ----
    # Labels of an inside owner's settled stock: vacancy 1, double 1, a formed stock 2 (upper or lower weak, tied to
    # the flux of its birth), a single that never formed 5 (the five labels of its code, equal weights) or 1.
    # An outside receiver holds them after a booked full exchange over a rim seam and a colour analysis: both are
    # commissioned and neither is run here.
    nrim = len(rim)
    inner = [(g, g[0], g[1]) for g in order if g[0] in INSIDE and g[1] in INSIDE]
    law5, map5 = skeleton_law(INSIDE, rim + inner, order)
    back = {}
    for (homes, skel), p in law5.items():
        back[(homes, skel[:nrim])] = back.get((homes, skel[:nrim]), 0) + p
    require(back == law, "tracking the interior seam changes the law of the rim skeleton")
    single_labels = [x for x, v in enumerate(prototype.LOADS) if v == 1]
    formed_labels = sorted({t.left for t in electric.repair_terms(electric.DOUBLE, electric.VACANT)})
    require(len(single_labels) == 5 and formed_labels == [prototype.WEAK_UP, prototype.WEAK_DOWN],
            "the label alphabet changed")

    def exposed(homes, skel, single):
        """Sharp label words of the two inside stocks."""
        if any(skel[nrim:]):                      # the two inside owners formed with each other
            return len(formed_labels)
        n = 1
        for i, x in enumerate(INSIDE):
            if any(skel[j] for j, (_, a, _) in enumerate(rim) if a == x):
                n *= len(formed_labels)
            elif homes[i] == 1:
                n *= single
        return n

    pilot = prototype.WEAK_UP
    arrive = [electric.swap_term(x, pilot) for x in range(len(prototype.LOADS))]
    require(all(t.left == pilot and t.right == x and t.amplitude == 1 for x, t in enumerate(arrive)),
            "the booked exchange does not deliver the label")
    alphabets, exposed_at = {}, {}
    for label, single in ((FIVE, len(single_labels)), (ONE, 1)):
        by_exposed, joint = {}, {}
        for (homes, skel), p in law5.items():
            n = exposed(homes, skel, single)
            full = 4 ** sum(1 for m in skel[:nrim] if m)
            by_exposed[n] = by_exposed.get(n, 0) + p
            joint[(full, n)] = joint.get((full, n), 0) + p
        opposite, same = order_of_two_draws(joint)
        at = {name: exposed((w[1], w[25]), replay_word(w, order, map5, nrim + len(inner)), single)
              for name, w in words}
        exposed_at[label] = at

        def named_order(u, v):
            sign = (complete_at[u] - complete_at[v]) * (at[u] - at[v])
            return "opposite" if sign < 0 else "same" if sign > 0 else "tie"

        alphabets[label] = {
            "labels_per_inside_stock": {"vacancy": 1, "double": 1, "single that never formed": single,
                                        "formed": len(formed_labels)},
            "label_words_at_w_A_w_B_w_C": [at[name] for name, _ in words],
            "law_of_the_label_words": [[n, str(q), round(float(q), 6)] for n, q in sorted(by_exposed.items())],
            "order_against_the_complete_record": {
                "w_A and w_B": named_order("w_A", "w_B"), "w_A and w_C": named_order("w_A", "w_C"),
                "w_C and w_B": named_order("w_C", "w_B"),
                "two_words_drawn_independently_from_the_ordinary_preparation": {
                    "opposite": [str(opposite), round(float(opposite), 6)],
                    "same": [str(same), round(float(same), 6)]}}}
    out["exposed_stocks_counted_from_a_declared_label_alphabet"] = {
        "source": "the sharp labels of the exposed guard stocks of the six-owner instance of row_26/rim_capacity, "
                  "carried to this cut with the births varying; counted from the alphabet, not read on this cut",
        "booked_exchange_census": {
            "labels_delivered_unchanged_to_a_receiver_holding_an_upper_weak_pilot": len(arrive),
            "classes_by_load_and_current": len({(prototype.LOADS[x], t.flux) for x, t in enumerate(arrive)})},
        "complete_words_at_w_A_w_B_w_C": [complete_at[name] for name, _ in words],
        **alphabets}

    # ---- the ruler test on this cut: candidate predictions for w_A and w_B, and two readings for its preparation ----
    booked_edge = {name: [named[w]["bookings_interior_words_and_exterior_completions_of_each"][name][1]
                          for w in ("w_A", "w_B")] for name in BOOKINGS}
    predictions = [
        ["complete record, the inside ends' readings booked as edge", *contrast(*booked_edge["home loads only"])],
        ["booking of the registered coin reader",
         *contrast(*booked_edge["home loads and the inside owners' own stocks"])],
        ["the inside ends' readings booked as interior", *contrast(*booked_edge[
            "home loads, own stocks and the inside ends' readings of collar, coin and flux"])],
        ["exposed stocks, " + FIVE, *contrast(exposed_at[FIVE]["w_A"], exposed_at[FIVE]["w_B"])],
        ["exposed stocks, " + ONE, *contrast(exposed_at[ONE]["w_A"], exposed_at[ONE]["w_B"])]]
    arms = {}
    for s1 in (2, 0):
        for s25 in (2, 0):
            w = dict(word_a)
            w[1], w[3], w[25], w[66] = s1, 2 - s1, s25, 2 - s25
            _, born_arm = settle_sphere(sphere_word(w), seams)
            arms[str([s1, 2 - s1, s25, 2 - s25])] = {
                "rim_skeleton": list(replay_word(w, order, rimmap, len(rim))),
                "births_that_touch_owners_1_3_25_66": [f"{g[0]}-{g[1]}" for g in sorted(born_arm)
                                                       if {g[0], g[1]} & {1, 3, 25, 66}]}
    two = {}
    for (_, skel), p in law.items():
        if sum(1 for m in skel if m) == 2:
            two[skel] = two.get(skel, 0) + p
    agree = sum(p for skel, p in two.items() if len({m for m in skel if m}) == 1) / sum(two.values())
    out["ruler_test_on_this_cut"] = {
        "relation": "at matched volume the closing relation gives eta (A(w_A) - A(w_B)) = ln d(w_A) - ln d(w_B)",
        "columns": ["edge record", "count at w_A", "count at w_B", "eta times the area difference", "the same in bits"],
        "candidate_predictions": predictions,
        "orientation_arms_home_loads_of_1_3_25_66_with_the_registered_surroundings": arms,
        "sign_patterns_with_two_crossing_births": len(two),
        "probability_that_the_two_inside_signed_collars_agree_given_two_crossing_births": [
            str(agree), round(float(agree), 6)]}

    # ---- the registered flux reader on the two births, shots 0 to 31 ----
    primaries = {o: electric.primary_comparisons(graph, reverse, raw, observer=o)[0] for o in (1, 3, 25, 66)}
    shots, reciprocal = {}, True
    for shot in range(32):
        read = {o: {s["peer"]: s["outward_flux_change"] for s in
                    electric.sharp_readings(primaries[o], area.SEED, shot)["seams"]} for o in primaries}
        reciprocal &= read[1][3] == -read[3][1] and read[25][66] == -read[66][25]
        shots[(read[1][3], read[25][66])] = shots.get((read[1][3], read[25][66]), 0) + 1
    archived = z["electric"]
    slot = {(a, b): next(s for s in range(3) if int(nb[a, s]) == b) for a, b in ((1, 3), (3, 1), (25, 66), (66, 25))}
    zero = {f"{a}->{b}": int(archived[a, slot[(a, b)]]) for (a, b) in slot}
    read0 = {o: {s["peer"]: s["outward_flux_change"] for s in
                 electric.sharp_readings(primaries[o], area.SEED, 0)["seams"]} for o in primaries}
    require(zero == {"1->3": read0[1][3], "3->1": read0[3][1], "25->66": read0[25][66], "66->25": read0[66][25]},
            "shot zero of the registered reader differs from the archived electric record")
    fields = [f["name"] for f in json.loads((LAW / "coupled/row_schema.json").read_text())["fields"]]
    out["registered_flux_reader_on_the_two_births"] = {
        "reader": "electric.primary_comparisons and electric.sharp_readings, shots 0 to 31",
        "shots_per_flux_word_of_owner_1_to_3_and_owner_25_to_66": {str(list(k)): v for k, v in sorted(shots.items())},
        "distinct_flux_words": len(shots), "both_ends_read_opposite_signs_at_every_shot": bool(reciprocal),
        "archived_shot_zero": zero,
        "fields_of_the_archived_row": len(fields), "fields_named_coin": sum("coin" in f for f in fields),
        "columns_of_the_archived_electric_record": int(archived.shape[1])}

    # ---- outside the counted record: booked terminal exchanges (step 3) across this rim in the registered history ----
    booked = []
    for a in range(len(home)):
        s3 = int(archived[a, 7])
        if s3 < 0:
            continue
        b = int(nb[a, s3])
        if (a in INSIDE) != (b in INSIDE):
            booked.append({"owner": a, "peer": b, "outward_flux_change_thirds": int(archived[a, 3]),
                           "after_the_inverse": int(archived[a, 4]), "own_settled_charge_thirds": int(archived[a, 6])})
    out["booked_terminal_exchanges_across_the_rim_archived_shot_zero_not_counted"] = booked

    if not write:
        return out
    (HERE / "edge-record.json").write_text(area.compact(json.dumps(out, indent=1)) + "\n")

    print("cut", list(INSIDE), "rim", out["cut"]["rim_seams_inside_outside_rank_registered_strict"])
    print("four wiring counts, same under w_A, w_B, w_C:", out["cut"]["four_wiring_counts"])
    print("control 1, coin law:", mine, out["control_1_coin_law"]["decimal"], "equal to area_and_stress:",
          out["control_1_coin_law"]["equal"])
    print("control 1b, two-cell cuts at the registered word (coin words, complete words, cuts):",
          out["control_1b_every_two_cell_cut_at_the_registered_word"]["cuts_by_coin_words_and_complete_words"])
    for name, _ in words:
        r = named[name]
        print(name, "crossing births", r["crossing_births"], r["two_ended_words"], "bookings",
              list(r["bookings_interior_words_and_exterior_completions_of_each"].values()))
    print("every home-load word (coin words, complete words, probability):",
          out["every_home_load_word"]["coin_words_and_complete_two_ended_words_with_probability"])
    print("finite identity:", out["every_home_load_word"]["finite_identity_with_the_home_word_as_interior_outcome"])
    print("reduced spectra of one formed pair:", spectra)
    for k, v in region.items():
        print("inside home loads", k, v)
    print("control 2, planted law:", planted)
    print("control 3:", out["control_3_altered_preparations"])
    for label, v in alphabets.items():
        print("exposed stocks,", label, v["label_words_at_w_A_w_B_w_C"], v["order_against_the_complete_record"])
    print("candidate predictions for the ruler:", predictions)
    print("ruler preparation:", arms, out["ruler_test_on_this_cut"][
        "probability_that_the_two_inside_signed_collars_agree_given_two_crossing_births"])
    print("flux reader:", out["registered_flux_reader_on_the_two_births"])
    print("booked terminal exchanges across the rim (not counted):", booked)


if __name__ == "__main__":
    sys.exit(main())
