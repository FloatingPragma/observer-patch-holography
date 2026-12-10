"""Row 09: the complete output record of the registered primary service at every strict seam of a complete sphere.

The reader follows prereg.json, whose SHA-256 it holds. It reads the archives of the registered complete spheres
(Levels 1 to 4, seed 2026120113), replays the primary gateway batch in the order of the Book depths, and evaluates

  each strict seam    with the registered terms (electric.repair_terms on a double beside a vacancy), the flux on
                      the registered ElectricField over all mutually enrolled seams, and three closed cuts: around
                      the owner P of the double, around the owner V of the vacancy, and around both;
  each quiet seam     with the registered terms on every pair of basis labels consistent with its two loads;
  the alternatives    the booked full exchange in the place of the strict write, the unguarded write in the place
                      of the quiet service, and the output labels planted without their flux;
  the native cohort   the archive's sharp electric shot 0 against the reader, as a custody check.

Every probability is exact. No field of the booked terminal comparison (cut 2) is read: the reader blanks those
bytes after it has checked the archive hashes. Standard library, NumPy and the registered modules.
"""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam import RELEASE
from model.candidate_laws.reciprocal_seam.electric import (
    CHARGE_THIRDS, ElectricField, LinkTerm, flux_after, repair_terms, swap_term,
)
from model.candidate_laws.reciprocal_seam.engine import native_inputs
from model.experiments.joined_seam import replay as joined_seam


HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[2] / "runs"
OUTPUT = HERE / "released-neutral.json"
PREREG = HERE / "prereg.json"
PREREG_SHA256 = "87b4fe519808ed4f1227d897d402bb2114a3a9c9e8fc05a625a3cac56aa52bb4"
MANIFEST_SHA256 = "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"
SEED = 2026120113
LEVELS = (1, 2, 3, 4)
LOADS = (0, 1, 1, 1, 1, 1, 2)
VACANT, UPPER, LOWER, DOUBLE = 0, 4, 5, 6
CODES = (1, 2, 3, 4, 5)
WEAK = (UPPER, LOWER)
ABSENT = -128
QUIET, STRICT, ABSTAINED = 0, 1, 3
# The four records that the owner of a vacancy can hold after a service: (load, change of its closed cut).
NOTHING, NEUTRAL_SINGLE, CHARGED_SINGLE, WHOLE_DOUBLE = (0, 0), (1, 0), (1, -3), (2, -3)
EXPECTED = {((1, 0), (1, 0), 0): Fraction(1, 2), ((1, 3), (1, -3), 0): Fraction(1, 2)}


# The fields of a strict seam's record that do not name its owners, its depth or its neighbours.
SHARED = ("receipt_loads_at_service", "prepared_loads", "settled_loads", "output_record", "output_labels_and_flux",
          "charges_by_declared_table_thirds", "probability_parent_reads_load_two_after",
          "probability_vacancy_owner_reads_load_zero_after", "probability_neutral_arrival_at_vacancy_owner",
          "gauss_residuals_of_registered_terms", "exchange_alternative", "planted_labels_gauss_residual")


class ReaderStop(ValueError):
    """The archive and the replay disagree, so no reading is taken."""


def require(condition, message):
    if not condition:
        raise ReaderStop(message)


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def exact(value):
    """A squared amplitude of the registered write as an exact fraction."""
    squared = abs(value) ** 2
    return Fraction(int(squared.p), int(squared.q)) if hasattr(squared, "p") else Fraction(squared)


def text(value):
    return str(Fraction(value))


def load_level(level):
    """The archived arrays of one registered complete sphere, with every hash checked against the manifest."""
    manifest = RUNS / "manifest.json"
    require(digest(manifest) == MANIFEST_SHA256, "Run manifest differs from the pre-registered one")
    package = json.loads(manifest.read_text())
    require(package["release"] == RELEASE, "Run manifest belongs to another release")
    run, = (r for r in package["runs"] if r["level"] == level and r["seed"] == SEED)
    archive = RUNS / run["archive"]
    require(digest(archive) == run["archive_sha256"], "Archive differs from the manifest")
    with np.load(archive, allow_pickle=False) as stored:
        arrays = {name: stored[name] for name in ("neighbors", "reverse", "primary_rows", "electric")}
    require(sha256(np.ascontiguousarray(arrays["primary_rows"])).hexdigest() == run["primary_rows_sha256"]
            and sha256(np.ascontiguousarray(arrays["electric"])).hexdigest()
            == run["electric_summary"]["electric_sha256"], "Archived rows differ from the manifest")
    rows = arrays["primary_rows"].copy()
    electric = arrays["electric"].astype(int)
    rows[:, 14:] = 0            # ballot and every terminal field of cut 2
    electric[:, [3, 4, 7]] = 0  # the booked idle cohort of cut 2
    summary = run["material_summary"]
    return {"graph": arrays["neighbors"].astype(int), "reverse": arrays["reverse"].astype(int), "rows": rows,
            "electric": electric,
            "manifest_counts": [summary["strict_all_owners"], summary["quiet_all_owners"],
                                summary["abstained_all_owners"]],
            "hashes": {"archive": run["archive"], "archive_sha256": run["archive_sha256"],
                       "primary_rows_sha256": run["primary_rows_sha256"],
                       "electric_sha256": run["electric_summary"]["electric_sha256"]}}


def decode(graph, reverse, rows):
    """Mutually enrolled seams with both receipts, one entry per seam, in ascending Book depth."""
    native_inputs(graph.astype(np.uint32), reverse.astype(np.uint8), rows)  # the registered consistency checks
    words = rows[:, 4:7].astype(int)
    depths = np.ascontiguousarray(rows[:, 8:14]).view("<u2").astype(int)
    slots = np.arange(3)[None, :]
    mutual = (((rows[:, 7, None] >> slots) & (rows[graph, 7] >> reverse)) & 1).astype(bool)
    seams, abstained = [], []
    for a in range(len(rows)):
        for slot in range(3):
            b, back = int(graph[a, slot]), int(reverse[a, slot])
            if a > b:
                continue
            if not mutual[a, slot]:
                abstained.append((a, b))
                continue
            seams.append({"a": a, "b": b, "slot": slot, "back": back, "depth": int(depths[a, slot]),
                          "decision": int(words[a, slot] >> 4),
                          "receipt_a": (int(words[a, slot] & 3), int(words[a, slot] >> 2 & 3)),
                          "receipt_b": (int(words[b, back] & 3), int(words[b, back] >> 2 & 3))})
    seams.sort(key=lambda seam: (seam["depth"], seam["a"], seam["b"]))
    return seams, abstained


def basis(load, formed):
    if load == 0:
        return (VACANT,)
    if load == 2:
        return (DOUBLE,)
    return WEAK if formed else CODES


def record(field, term, left, right):
    """What the two owners and the pair cut read after one term: (load, cut change) twice and the pair cut."""
    return ((LOADS[term.left], int(field.enclosed({left}))), (LOADS[term.right], int(field.enclosed({right}))),
            int(field.enclosed({left, right})))


def gauss(field, term, left, right, before):
    """Cut change against the table change of the labels at the two owners. Zero where flux and labels agree."""
    return (int(field.enclosed({left})) - (CHARGE_THIRDS[term.left] - CHARGE_THIRDS[before[0]]),
            int(field.enclosed({right})) - (CHARGE_THIRDS[term.right] - CHARGE_THIRDS[before[1]]))


class Reference:
    """The registered field on all mutually enrolled seams, held at the prepared reference between readings."""

    def __init__(self, edges):
        self.field = ElectricField(edges)

    def read(self, left, right, term, reading):
        """Apply one term to the seam, take the reading, and put the seam back to its prepared value."""
        self.field.apply_term(left, right, term)
        value = reading(self.field)
        self.field.apply_term(left, right, LinkTerm(term.left, term.right, 0, 1, None, term.flux))
        return value


def strict_seam(reference, parent, vacancy):
    """The exact output record of the registered service on a double at `parent` beside a vacancy at `vacancy`."""
    distribution, labels, residuals = Counter(), Counter(), set()
    for term in repair_terms(DOUBLE, VACANT, 0):
        seen, residual = reference.read(parent, vacancy, term, lambda field: (
            record(field, term, parent, vacancy), gauss(field, term, parent, vacancy, (DOUBLE, VACANT))))
        weight = exact(term.amplitude)
        distribution[seen] += weight
        labels[(term.left, term.right, int(term.flux))] += weight
        residuals.add(residual)
    table = sorted((CHARGE_THIRDS[DOUBLE] + cut_p, CHARGE_THIRDS[VACANT] + cut_v)
                   for (_, cut_p), (_, cut_v), _ in distribution)
    return {"distribution": dict(distribution), "labels": dict(labels), "gauss_residuals": sorted(residuals),
            "charges_by_table": table,
            "parent_load_two_after": sum((w for (p, _, _), w in distribution.items() if p[0] == 2), Fraction(0)),
            "vacancy_load_zero_after": sum((w for (_, v, _), w in distribution.items() if v[0] == 0), Fraction(0)),
            "neutral_arrival_at_vacancy_owner": sum(
                (w for (p, v, _), w in distribution.items() if v == NEUTRAL_SINGLE and p == (1, 0)), Fraction(0))}


def exchange_alternative(reference, parent, vacancy):
    """Changed law: the booked full exchange in the place of the strict write."""
    term = swap_term(DOUBLE, VACANT, 0)
    return reference.read(parent, vacancy, term, lambda field: record(field, term, parent, vacancy))


def planted_labels(reference, parent, vacancy):
    """Output labels of the +3 branch with the seam flux left at its prepared value."""
    term = LinkTerm(UPPER, LOWER, 0, 1, None, 0)
    return reference.read(parent, vacancy, term,
                          lambda field: gauss(field, term, parent, vacancy, (DOUBLE, VACANT)))


def quiet_service(left, right):
    """True where the registered service returns the pair of labels unchanged with no flux change."""
    terms = repair_terms(left, right, 0)
    return (len(terms) == 1 and terms[0].amplitude == 1 and (terms[0].left, terms[0].right) == (left, right)
            and terms[0].flux == 0 and terms[0].collar is None)


def unguarded_arrival(reference, single_owner, vacant_owner, label):
    """Changed law: the write without its coarse guard on a single beside a vacancy.
    Returns the exact distribution of the vacant owner's record (load, cut change)."""
    distribution = Counter()
    for (coin, contrast, left, right), amplitude in joined_seam.charged_write(label, VACANT).items():
        term = LinkTerm(left, right, flux_after(label, VACANT, left, right, 0), amplitude, (coin, contrast), 0)
        cut = reference.read(single_owner, vacant_owner, term, lambda field: int(field.enclosed({vacant_owner})))
        distribution[(LOADS[right], cut)] += exact(amplitude)
    require(sum(distribution.values()) == 1, "Unguarded write is not normalized")
    return distribution


def read_sphere(graph, reverse, rows, electric=None, *, every_birth=True):
    """Replay the primary gateway batch of one complete sphere and take every reading of the pre-registration.

    With every_birth the result lists the full record of each strict seam. Without it the result lists one
    row per strict seam and each distinct full record once with its number of seams."""
    seams, abstained = decode(graph, reverse, rows)
    edges = [(seam["a"], seam["b"]) for seam in seams]
    reference = Reference(edges)
    prepared = rows[:, 0].astype(int).tolist()
    settled = rows[:, 1].astype(int).tolist()
    current = list(prepared)
    formed = set()
    strict_depth = {}
    for seam in seams:
        if seam["decision"] == STRICT:
            for owner in (seam["a"], seam["b"]):
                require(owner not in strict_depth, "An owner took part in more than one strict write")
                strict_depth[owner] = seam["depth"]
    counts = Counter()
    births, survivors = [], []
    witnesses = {owner: Counter() for owner in strict_depth}
    unguarded = Counter()
    for seam in seams:
        a, b = seam["a"], seam["b"]
        require(seam["receipt_a"] == (current[a], current[b]) and seam["receipt_b"] == (current[b], current[a]),
                f"Receipt loads at seam {a}-{b} differ from the replayed loads")
        if seam["decision"] == STRICT:
            require({current[a], current[b]} == {0, 2}, "Strict receipt on loads other than a double and a vacancy")
            parent, vacancy = (a, b) if current[a] == 2 else (b, a)
            reading = strict_seam(reference, parent, vacancy)
            reading.update(parent=parent, vacancy=vacancy, depth=seam["depth"],
                           receipt_loads=[current[parent], current[vacancy]],
                           prepared_loads=[prepared[parent], prepared[vacancy]],
                           exchange_alternative=exchange_alternative(reference, parent, vacancy),
                           planted_residual=planted_labels(reference, parent, vacancy))
            births.append(reading)
            current[parent] = current[vacancy] = 1
            formed |= {parent, vacancy}
            counts["strict seams"] += 1
            continue
        require(seam["decision"] == QUIET, "Unknown decision on an enrolled seam")
        counts["quiet seams"] += 1
        if {current[a], current[b]} == {0, 2}:
            survivors.append([a, b, seam["depth"]])
        pairs = [(x, y) for x in basis(current[a], a in formed) for y in basis(current[b], b in formed)]
        kept = sum(quiet_service(x, y) for x, y in pairs)
        counts["quiet label pairs"] += len(pairs)
        counts["quiet label pairs returned unchanged"] += kept
        counts["quiet seams with every label pair unchanged"] += int(kept == len(pairs))
        vacant_end = 0 in (current[a], current[b])
        single_end = 1 in (current[a], current[b])
        counts["quiet seams with a vacant end"] += int(vacant_end)
        if vacant_end and single_end:
            counts["quiet seams with a single beside a vacancy"] += 1
            single, vacant = (a, b) if current[a] == 1 else (b, a)
            arrivals = [unguarded_arrival(reference, single, vacant, label)
                        for label in basis(1, single in formed)]
            flagged = all(sum(w for rec, w in d.items() if rec[0] != 0) > 0 for d in arrivals)
            counts["of these flagged under the unguarded write"] += int(flagged)
            for distribution in arrivals:
                for rec, weight in distribution.items():
                    unguarded[rec] += weight
        for owner, peer in ((a, b), (b, a)):
            if owner not in strict_depth:
                continue
            when = "later" if seam["depth"] > strict_depth[owner] else "earlier"
            # The third owner's receipt holds the sharp load of the birth owner at this service.
            peer_reads = seam["receipt_b"][1] if owner == a else seam["receipt_a"][1]
            witnesses[owner][(when, peer_reads)] += 1
            if when == "later":
                counts["later services at a product owner"] += 1
                counts["later services at a product owner, unchanged"] += int(kept == len(pairs))
    require(current == settled, "Replayed settled loads differ from the archive")

    enrolled_contrast_two = sum({settled[a], settled[b]} == {0, 2} for a, b in edges)
    unenrolled_contrast_two = sum({settled[a], settled[b]} == {0, 2} for a, b in abstained)
    prepared_contrast_two = Counter()
    for seam in seams:
        if {prepared[seam["a"]], prepared[seam["b"]]} == {0, 2}:
            prepared_contrast_two["strict" if seam["decision"] == STRICT else "quiet at service time"] += 1
    prepared_contrast_two["without mutual enrollment"] = sum(
        {prepared[a], prepared[b]} == {0, 2} for a, b in abstained)
    new_doubles = sum(settled[i] == 2 and prepared[i] != 2 for i in range(len(rows)))

    for birth in births:
        at_parent, at_vacancy = witnesses[birth["parent"]], witnesses[birth["vacancy"]]
        expected = (at_parent[("earlier", 2)], at_vacancy[("earlier", 0)],
                    at_parent[("later", 1)] + at_vacancy[("later", 1)])
        birth["third_owner_receipts"] = {
            "earlier, reading the parent's load two": expected[0],
            "earlier, reading the vacancy's load zero": expected[1],
            "later, reading a product's load one": expected[2],
            "any other reading": sum(at_parent.values()) + sum(at_vacancy.values()) - sum(expected),
        }
        birth["settled_loads"] = [settled[birth["parent"]], settled[birth["vacancy"]]]

    custody = native_cohort(graph, reverse, rows, electric, seams, births, edges) if electric is not None else None
    result = {
        "owners": len(rows), "gateways": len(seams) + len(abstained), "mutually_enrolled_seams": len(seams),
        "strict_seams": counts["strict seams"], "quiet_seams": counts["quiet seams"],
        "gateways_without_mutual_enrollment": len(abstained),
        "prepared_loads": [prepared.count(load) for load in (0, 1, 2)],
        "settled_loads": [settled.count(load) for load in (0, 1, 2)],
        "prepared_doubles": prepared.count(2),
        "prepared_doubles_in_a_strict_write": len(births),
        "prepared_doubles_settled_at_load_two": sum(prepared[i] == 2 and settled[i] == 2 for i in range(len(rows))),
        "owners_settled_at_load_two_without_a_prepared_double": new_doubles,
        "gateways_with_prepared_loads_two_and_zero": dict(prepared_contrast_two),
        "contrast_two_pairs_in_the_settled_record": {"on mutually enrolled seams": enrolled_contrast_two,
                                                     "on gateways without mutual enrollment": unenrolled_contrast_two},
        "enrolled_seams_quiet_at_contrast_two": survivors,
        "quiet": {key: counts[key] for key in (
            "quiet seams", "quiet seams with every label pair unchanged", "quiet label pairs",
            "quiet label pairs returned unchanged", "quiet seams with a vacant end",
            "quiet seams with a single beside a vacancy", "of these flagged under the unguarded write",
            "later services at a product owner", "later services at a product owner, unchanged")},
        "unguarded_write_weight_at_the_vacant_owner_summed_over_label_instances": {
            f"load {load}, cut change {cut}": text(weight) for (load, cut), weight in sorted(unguarded.items())},
        "native_cohort": custody,
    }
    shown = [present(birth) for birth in births]
    distinct = Counter(json.dumps({key: row[key] for key in SHARED}, sort_keys=True) for row in shown)
    result["strict_seam_records"] = [{"strict_seams": n, **json.loads(row)} for row, n in sorted(distinct.items())]
    result["third_owner_receipts"] = {
        key: sum(row["third_owner_receipts"][key] for row in shown)
        for key in ("earlier, reading the parent's load two", "earlier, reading the vacancy's load zero",
                    "later, reading a product's load one", "any other reading")}
    if every_birth:
        result["strict_seams_in_full"] = shown
    else:
        result["strict_seam_row_fields"] = ["parent owner", "vacancy owner", "Book depth", "native shot 0: 1 where the neutral is at the vacancy's owner"]
        result["strict_seam_rows"] = [
            [row["parent_owner"], row["vacancy_owner"], row["book_depth"],
             int(row["native_shot_0"] == "neutral at the vacancy's owner")] for row in shown]
    result["criteria"] = criteria(result, births)
    return result


def native_cohort(graph, reverse, rows, electric, seams, births, edges):
    """Custody: the archive's sharp electric shot 0 against the reader."""
    ok = True
    field = ElectricField(edges)
    parents = {birth["parent"]: birth for birth in births}
    branch = Counter()
    for seam in seams:
        a, b = seam["a"], seam["b"]
        out, back = int(electric[a, seam["slot"]]), int(electric[b, seam["back"]])
        ok &= out == -back and ABSENT not in (out, back)
        if seam["decision"] == QUIET:
            ok &= out == 0
            continue
        parent, flux = (a, out) if a in parents else (b, back)
        vacancy = b if parent == a else a
        support = {key[2]: key for key in parents[parent]["labels"]}
        ok &= flux in support
        if flux in support:
            left, right, _ = support[flux]
            field.apply_term(parent, vacancy, LinkTerm(left, right, flux, 1, None, 0))
            where = "neutral at the vacancy's owner" if right == UPPER else "neutral at the parent's owner"
            branch[where] += 1
            parents[parent]["shot_0"] = where
            ok &= (int(electric[parent, 5]), int(electric[vacancy, 5])) == (-3, 0)
            ok &= (int(electric[parent, 6]), int(electric[vacancy, 6])) == (CHARGE_THIRDS[left], CHARGE_THIRDS[right])
    slots = np.arange(3)[None, :]
    mutual = (((rows[:, 7, None] >> slots) & (rows[graph, 7] >> reverse)) & 1).astype(bool)
    ok &= bool(np.all(electric[:, :3][~mutual] == ABSENT))
    changes = np.where(mutual, electric[:, :3], 0).sum(axis=1)
    ok &= bool(np.all(electric[:, 6] - electric[:, 5] == changes))
    cuts = field.divergence()
    ok &= all(int(cuts.get(owner, 0)) == int(changes[owner]) for owner in range(len(rows)))
    return {"agrees_with_reader": bool(ok), "shot": 0, "branches": dict(branch)}


def present(birth):
    return {
        "parent_owner": birth["parent"], "vacancy_owner": birth["vacancy"], "book_depth": birth["depth"],
        "receipt_loads_at_service": birth["receipt_loads"], "prepared_loads": birth["prepared_loads"],
        "settled_loads": birth["settled_loads"],
        "output_record": [{"parent_owner": {"load": p[0], "cut_change_thirds": p[1]},
                           "vacancy_owner": {"load": v[0], "cut_change_thirds": v[1]},
                           "pair_cut_change_thirds": pair, "probability": text(weight)}
                          for (p, v, pair), weight in sorted(birth["distribution"].items())],
        "output_labels_and_flux": [{"parent_owner": left, "vacancy_owner": right, "outward_flux_thirds": flux,
                                    "probability": text(weight)}
                                   for (left, right, flux), weight in sorted(birth["labels"].items())],
        "charges_by_declared_table_thirds": [list(pair) for pair in birth["charges_by_table"]],
        "probability_parent_reads_load_two_after": text(birth["parent_load_two_after"]),
        "probability_vacancy_owner_reads_load_zero_after": text(birth["vacancy_load_zero_after"]),
        "probability_neutral_arrival_at_vacancy_owner": text(birth["neutral_arrival_at_vacancy_owner"]),
        "gauss_residuals_of_registered_terms": [list(pair) for pair in birth["gauss_residuals"]],
        "exchange_alternative": {"parent_owner": list(birth["exchange_alternative"][0]),
                                 "vacancy_owner": list(birth["exchange_alternative"][1]),
                                 "pair_cut_change_thirds": birth["exchange_alternative"][2]},
        "planted_labels_gauss_residual": list(birth["planted_residual"]),
        "third_owner_receipts": birth["third_owner_receipts"],
        "native_shot_0": birth.get("shot_0"),
    }


def criteria(result, births):
    quiet = result["quiet"]
    settled_pairs = result["contrast_two_pairs_in_the_settled_record"]
    registered_records = {v for birth in births for (_, v, _) in birth["distribution"]}
    exchange_records = {birth["exchange_alternative"][1] for birth in births}
    verdict = {
        "K1": result["strict_seams"] >= 1,
        "K2": bool(births) and not result["enrolled_seams_quiet_at_contrast_two"] and all(
            birth["receipt_loads"] == [2, 0] == birth["prepared_loads"] and birth["parent_load_two_after"] == 0
            and birth["vacancy_load_zero_after"] == 0 and birth["settled_loads"] == [1, 1] for birth in births),
        "K3": bool(births) and all(
            birth["distribution"] == EXPECTED and birth["charges_by_table"] == [(-3, 0), (0, -3)]
            for birth in births),
        "K4": bool(births) and all(
            birth["neutral_arrival_at_vacancy_owner"] == Fraction(1, 2) for birth in births),
        "K5": (quiet["later services at a product owner"] == quiet["later services at a product owner, unchanged"]
               and result["owners_settled_at_load_two_without_a_prepared_double"] == 0
               and settled_pairs["on mutually enrolled seams"] == 0),
        "C1": (quiet["quiet seams"] == quiet["quiet seams with every label pair unchanged"]
               and quiet["quiet label pairs"] == quiet["quiet label pairs returned unchanged"]),
        "C2": settled_pairs["on mutually enrolled seams"] == 0,
        "C3a": bool(births) and exchange_records == {WHOLE_DOUBLE}
        and all(birth["exchange_alternative"][0] == (0, 3) for birth in births)
        and registered_records == {NEUTRAL_SINGLE, CHARGED_SINGLE}
        and not registered_records & (exchange_records | {NOTHING}) and NOTHING not in exchange_records,
        "C3b": quiet["of these flagged under the unguarded write"] >= 1,
        "C4": bool(births) and all(
            birth["gauss_residuals"] == [(0, 0)] and 0 not in birth["planted_residual"] for birth in births),
    }
    if result["native_cohort"] is not None:
        verdict["C5"] = result["native_cohort"]["agrees_with_reader"]
    verdict["pass"] = all(verdict[name] for name in ("K1", "K2", "K3", "K4", "K5", "C1", "C3a", "C3b", "C4"))
    return verdict


def kernel_table():
    """The records of a vacancy's owner on the registered kernel, with no sphere."""
    reference = Reference([(0, 1)])
    registered = strict_seam(reference, 0, 1)
    beside_single = {}
    for label, name in zip(CODES, ("colour 1", "colour 2", "colour 3", "neutral weak single", "charged single")):
        term, = repair_terms(label, VACANT, 0)
        beside_single[name] = list(reference.read(0, 1, term, lambda field: record(field, term, 0, 1))[1])
    unguarded = {name: {f"load {load}, cut change {cut}": text(weight)
                        for (load, cut), weight in sorted(unguarded_arrival(reference, 0, 1, label).items())}
                 for label, name in ((UPPER, "neutral weak single"), (LOWER, "charged single"))}
    return {
        "vacancy_owner_record_is": "[load, change of its closed cut in thirds of e]",
        "registered_service_on_double_beside_vacancy": {
            f"load {v[0]}, cut change {v[1]}": text(weight)
            for (_, v, _), weight in sorted(registered["distribution"].items())},
        "registered_service_on_single_beside_vacancy": beside_single,
        "registered_service_returns_double_beside_each_occupied_peer_unchanged": sum(
            quiet_service(DOUBLE, peer) and quiet_service(peer, DOUBLE) for peer in range(1, 7)),
        "occupied_peer_labels": 6,
        "full_exchange_on_double_beside_vacancy": list(exchange_alternative(reference, 0, 1)[1]),
        "unguarded_write_on_single_beside_vacancy": unguarded,
    }


def evaluate():
    require(digest(PREREG) == PREREG_SHA256, "Pre-registration text differs from the one this reader holds")
    levels = {}
    for level in LEVELS:
        data = load_level(level)
        reading = read_sphere(data["graph"], data["reverse"], data["rows"], data["electric"],
                              every_birth=level == 1)
        reading["manifest_counts_match"] = data["manifest_counts"] == [
            reading["strict_seams"], reading["quiet_seams"], reading["gateways_without_mutual_enrollment"]]
        reading["inputs"] = data["hashes"]
        levels[str(level)] = reading
    return {
        "experiment": "row 09, released neutral: output record of the registered primary service at strict seams",
        "release": RELEASE, "seed": SEED, "prereg_sha256": PREREG_SHA256, "run_manifest_sha256": MANIFEST_SHA256,
        "unit": "e/3", "reference": "change from the prepared seam flux; the declared table supplies the prepared charges",
        "cut_2_fields_read": 0,
        "kernel": kernel_table(),
        "levels": levels,
        "pass_on_level_1": levels["1"]["criteria"]["pass"],
        "replication": {level: levels[level]["criteria"]["pass"] for level in ("2", "3", "4")},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="write the receipt")
    parser.add_argument("--verify", action="store_true", help="recompute, compare with the receipt, write nothing")
    args = parser.parse_args()
    result = json.loads(json.dumps(evaluate()))
    if args.verify:
        if result != json.loads(OUTPUT.read_text()):
            raise SystemExit("Recomputed record differs from released-neutral.json")
        print("Verified released-neutral.json: strict seams, quiet controls, alternatives and native cohort.")
    elif args.write:
        OUTPUT.write_text(json.dumps(result, indent=1) + "\n")
        print(f"Wrote {OUTPUT.name}")
    else:
        print(json.dumps(result, indent=1))


if __name__ == "__main__":
    main()
