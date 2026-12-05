"""Method A of the test "one body or a relay" (row 02, Step 1) on Reciprocal Seam.

From the RER root:

    python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/one_body_or_relay/reunion_python.py
    python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/one_body_or_relay/reunion_python.py --level 2

Complete Level 1 sphere of release 20261203-electric-seams-v1, seed 2026120113, read from the archived rows.
For each of the 136 signed launches of the row 30 record the script

* replays the primary pass of both replicas on sharp loads and compares the path of the one-load difference
  and the changed strict/quiet flags with the row 30 record;
* replays the pass of the tagged replica as an exact pure state: every load-one home stock is the registered
  Choi stock with its held reference, every service is `electric.repair_terms`, amplitudes are exact rationals;
* reads the reunion detector between every owner's stock and the launch owner's reference (reader M: matter
  only; reader L: with the seam flux along the path translated by the charge of the read stock);
* runs the controls: C1 planted relay, C2 booked full swap (`electric.swap_term`), C3 changed law with every
  quiet service replaced by a full exchange.

`--level 2` runs the replication on the Level 2 sphere of the same record, with the controls C1 and C2 only.
Writes reunion-python.json (Level 1) or reunion-python-level2.json beside this file. Exact arithmetic
throughout (fractions.Fraction).
"""
import argparse
import json
import os
import random
import re
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RER = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(RER))

from model.candidate_laws.reciprocal_seam import RELEASE, electric  # noqa: E402

LAW = RER / "model/candidate_laws/reciprocal_seam"
SEED = 2026120113
ROUTES = LAW / "openwave/row_30/material-routes.json"
# Release run manifests (level1/manifest.json, level2/manifest.json), the archives and the primary rows
# that they list. The script stops if an archive or its primary rows differ from these digests.
MANIFEST_SHA256 = {1: "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3",
                   2: "1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594"}
MANIFEST_ARCHIVE_SHA256 = {1: "7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e",
                           2: "81382f8608b0123fc68cf1fec7362bd68a2737022b863e8cd95cf8e94ba8cdeb"}
MANIFEST_PRIMARY_ROWS_SHA256 = {1: "01741517ec180547959f4bcc4a11a32a1be2b951f77296aede5186b8bbe28d8a",
                                2: "a3f989aa83af6d3b13746c03f96d9c7421e86f4aa4d6a9a3a2c713e5d7967976"}
Q3 = electric.CHARGE_THIRDS            # (0, 1, 1, 1, 0, -3, -3), thirds of e
LOAD = (0, 1, 1, 1, 1, 1, 2)           # SPEC.md: vacancy, three colours, weak upper, weak lower, double
CODES = (1, 2, 3, 4, 5)
VAC, DBL = electric.VACANT, electric.DOUBLE
KINDS = ("V+", "V-", "D+", "D-")       # home load 0 to 1, 1 to 0, 1 to 2, 2 to 1 at the launch owner
LAUNCH_COLUMNS = (
    "source", "sign", "kind", "tagged replica", "path", "end owner",
    "hops (from, to, dependency rank, replica with the strict write)",
    "settled load at the end owner (registered, launch)",
    "M at the launch owner", "M at the end owner", "L at the end owner",
    "load law at the end owner in the tagged replica",
    "C1 (the one value of all sixteen readings, or the table of the eight planted states)",
    "C2 route",
    "C2 (target, M at target, L at target, M at the launch owner, load law at target, M at the launch owner"
    " after the inverse)",
    "C3 (final holder, walk hops, M at the launch owner, M at final holder, L at final holder)",
    "agreement over the code assignments of the other singles",
    "sum of M over all owners", "end stock in the tagged replica", "end stock in the loaded replica",
)


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def archive_path(level):
    return LAW / f"runs/level{level}-seed{SEED}.npz"


def dump(head, rows=None):
    """Indented JSON with every flat array on one line and one line per launch."""
    text = json.dumps(head, indent=1)
    text = re.sub(r"\[[^\[\]{}]*\]",
                  lambda m: "[" + re.sub(r"\s*\n\s*", " ", m.group(0)[1:-1]).strip() + "]", text)
    if rows is not None:
        block = ",\n".join("  " + json.dumps(row, separators=(",", ":")) for row in rows)
        text = text.replace('"@launches@"', "[\n" + block + "\n ]")
    return text + "\n"


# ---------------------------------------------------------------- the registered preparation and its order
def read_sphere(level):
    archive = archive_path(level)
    if digest(archive) != MANIFEST_ARCHIVE_SHA256[level]:
        raise ValueError("Archive differs from the digest listed in the release manifest")
    with np.load(archive, allow_pickle=False) as z:
        if int(z["seed"]) != SEED or int(z["level"]) != level:
            raise ValueError("Archive is not the registered sphere of this level")
        rows = np.array(z["primary_rows"])
        graph = np.array(z["neighbors"]).astype(int)
        back = np.array(z["reverse"]).astype(int)
    if sha256(np.ascontiguousarray(rows)).hexdigest() != MANIFEST_PRIMARY_ROWS_SHA256[level]:
        raise ValueError("Primary rows differ from the digest listed in the release manifest")
    n = len(rows)
    ballot = [int.from_bytes(bytes(rows[i, 14:22]), "little") for i in range(n)]
    home = [int(v) for v in rows[:, 0]]
    offers = [int(v) for v in rows[:, 7]]
    return rows, graph, back, ballot, home, offers


def kernel_order(graph, back, ballot):
    """The serialization of coupled_run.cpp `settle`: owners by falling ballot, at each owner the gateways by
    falling peer ballot, a gateway served at its higher owner."""
    order = sorted(range(len(ballot)), key=lambda i: -ballot[i])
    schedule = []
    for a in order:
        for s in sorted(range(3), key=lambda k: -ballot[graph[a][k]]):
            b = int(graph[a][s])
            if ballot[a] > ballot[b]:
                schedule.append((a, s, b, int(back[a][s])))
    return schedule


def sharp_pass(home, graph, offers, schedule, law="native"):
    """Sharp loads through one pass. Returns settled loads, per-service receipts and the loads after each one."""
    n = len(home)
    load, last = list(home), [0] * n
    words = [[255] * 3 for _ in range(n)]
    depth = [[0] * 3 for _ in range(n)]
    payload = [1 if v == 1 else 0 for v in home]
    partner = [255] * n
    changes = [0] * n
    receipts, history = [], []
    for a, s, b, t in schedule:
        before, other, status = load[a], load[b], 0
        if not (offers[a] >> s & 1 and offers[b] >> t & 1):
            status = 3
        else:
            foot = [a, b, *map(int, graph[a]), *map(int, graph[b])]
            d = max(1, 1 + max(last[p] for p in foot))
            for p in foot:
                last[p] = d
            depth[a][s] = depth[b][t] = d
            if {before, other} == {0, 2}:
                status = 1
                load[a] = load[b] = 1
                payload[a] = payload[b] = 2
                partner[a], partner[b] = s, t
            elif law == "exchange":
                load[a], load[b] = other, before
            changes[a] += load[a] != before
            changes[b] += load[b] != other
        words[a][s] = before | other << 2 | status << 4
        words[b][t] = other | before << 2 | status << 4
        receipts.append((a, s, b, t, status, before, other, depth[a][s]))
        history.append(tuple(load))
    return {"load": load, "words": words, "depth": depth, "payload": payload, "partner": partner,
            "receipts": receipts, "history": history, "changes": changes}


def check_registered(rows, sharp):
    """The re-implemented pass has to equal the archived native rows on every owner and primary field."""
    n = len(rows)
    bad = 0
    for i in range(n):
        bad += int(rows[i, 1]) != sharp["load"][i]
        bad += int(rows[i, 2]) != sharp["payload"][i]
        bad += int(rows[i, 3]) != sharp["partner"][i]
        for s in range(3):
            bad += int(rows[i, 4 + s]) != sharp["words"][i][s]
            bad += int(rows[i, 8 + 2 * s]) + 256 * int(rows[i, 9 + 2 * s]) != sharp["depth"][i][s]
    return bad


# ---------------------------------------------------------------- an exact product state with lazy joins
class Product:
    """A pure state kept as a tensor product of factors. A factor is a list of registers and a map from
    value tuples to exact amplitudes. Registers: ('P', i) port stock, ('R', i) held reference,
    ('F', e) seam flux outward from the lower owner in thirds of e, ('C', e) seam collar,
    ('X', i) a removed stock, ('Y', i) partner of a planted stock."""

    def __init__(self):
        self.where, self.regs, self.amp, self.count = {}, {}, {}, 0

    def copy(self):
        other = Product()
        other.where, other.count = dict(self.where), self.count
        other.regs = {k: list(v) for k, v in self.regs.items()}
        other.amp = {k: dict(v) for k, v in self.amp.items()}
        return other

    def add(self, regs, amp):
        f = self.count
        self.count += 1
        self.regs[f], self.amp[f] = list(regs), dict(amp)
        for r in regs:
            if r in self.where:
                raise ValueError(f"Register {r} exists")
            self.where[r] = f
        return f

    def ensure(self, reg, default):
        if reg not in self.where:
            self.add([reg], {(default,): Fraction(1)})

    def support(self, reg):
        f = self.where[reg]
        k = self.regs[f].index(reg)
        return {key[k] for key in self.amp[f]}

    def present(self, regs):
        """Every combination of values of `regs` that occurs in the state."""
        groups = defaultdict(list)
        for k, r in enumerate(regs):
            groups[self.where[r]].append(k)
        parts = []
        for f, ks in groups.items():
            pos = [self.regs[f].index(regs[k]) for k in ks]
            parts.append((ks, sorted({tuple(key[p] for p in pos) for key in self.amp[f]}, key=repr)))
        combos = []
        for choice in product(*(values for _, values in parts)):
            row = [None] * len(regs)
            for (ks, _), values in zip(parts, choice):
                for k, v in zip(ks, values):
                    row[k] = v
            combos.append(tuple(row))
        return combos

    def join(self, regs):
        """One factor that holds all the given registers."""
        ids = []
        for r in regs:
            if self.where[r] not in ids:
                ids.append(self.where[r])
        first = ids[0]
        for g in ids[1:]:
            self.amp[first] = {ka + kb: va * vb for ka, va in self.amp[first].items()
                               for kb, vb in self.amp[g].items()}
            self.regs[first] += self.regs[g]
            for r in self.regs[g]:
                self.where[r] = first
            del self.regs[g], self.amp[g]
        return first

    def apply(self, regs, fn):
        """Apply a linear map given on the basis values of `regs`: fn(values) -> [(new values, amplitude)].
        If the map is the identity on every combination of values present, the state is left as it is."""
        images = {values: fn(values) for values in self.present(regs)}
        if all(image == [(values, Fraction(1))] for values, image in images.items()):
            return False
        f = self.join(regs)
        pos = [self.regs[f].index(r) for r in regs]
        out = defaultdict(Fraction)
        for key, a in self.amp[f].items():
            for new, b in images[tuple(key[p] for p in pos)]:
                image = list(key)
                for p, v in zip(pos, new):
                    image[p] = v
                out[tuple(image)] += a * b
        self.amp[f] = {k: v for k, v in out.items() if v}
        return True

    def rename(self, old, new):
        f = self.where.pop(old)
        self.regs[f][self.regs[f].index(old)] = new
        self.where[new] = f

    def load_law(self, owner):
        """Probabilities of the sharp load readings 0, 1, 2 of an owner."""
        f = self.where[("P", owner)]
        k = self.regs[f].index(("P", owner))
        weight = [Fraction(0)] * 3
        for key, a in self.amp[f].items():
            weight[LOAD[key[k]]] += a * a
        total = sum(weight)
        return [w / total for w in weight]


def edge(a, b):
    return (a, b) if a < b else (b, a)


def link_fn(operation, a, b):
    """The registered completed operation on (stock a, stock b, flux, collar) of one seam."""
    low = a < b

    def fn(values):
        x, y, flux, collar = values
        strict_pair = (x, y) in ((VAC, DBL), (DBL, VAC))
        if operation == "repair" or (operation == "changed" and strict_pair):
            terms = electric.repair_terms(x, y, flux if low else -flux)      # native service
        elif operation in ("exchange", "changed"):
            terms = (electric.swap_term(x, y, flux if low else -flux),)      # booked full exchange
        else:
            raise ValueError(operation)
        out = []
        for term in terms:
            if term.collar is not None and collar is not None:
                raise ValueError("A second strict write on one seam")
            out.append(((term.left, term.right, term.flux if low else -term.flux,
                         collar if term.collar is None else term.collar), Fraction(str(term.amplitude))))
        return out
    return fn


def serve(state, operation, a, b):
    e = edge(a, b)
    state.ensure(("F", e), 0)
    state.ensure(("C", e), None)
    return state.apply([("P", a), ("P", b), ("F", e), ("C", e)], link_fn(operation, a, b))


def prepare(home, codes=None):
    """Registered preparation: a vacancy, a double, or a Choi stock with its held reference.
    `codes` gives sharp codes to the named owners instead (their references are then not carried)."""
    state = Product()
    for i, value in enumerate(home):
        if value == 0:
            state.add([("P", i)], {(VAC,): Fraction(1)})
        elif value == 2:
            state.add([("P", i)], {(DBL,): Fraction(1)})
        elif codes is not None and i in codes:
            state.add([("P", i)], {(codes[i],): Fraction(1)})
        else:
            state.add([("P", i), ("R", i)], {(c, c): Fraction(1) for c in CODES})
    return state


def quantum_pass(home, offers, schedule, law="native", codes=None, follow=None):
    """One pass on the exact state. Returns the state, the strict/quiet flags and the walk of `follow`."""
    state = prepare(home, codes)
    flags, walk, here = [], [], follow
    for a, s, b, t in schedule:
        if not (offers[a] >> s & 1 and offers[b] >> t & 1):
            flags.append(3)
            continue
        loads = {(LOAD[x], LOAD[y]) for x in state.support(("P", a)) for y in state.support(("P", b))}
        strict = {pair in ((0, 2), (2, 0)) for pair in loads}
        if len(strict) != 1:
            raise ValueError("The coarse guard met a superposition of strict and quiet inputs")
        strict = strict.pop()
        flags.append(int(strict))
        changed = serve(state, "repair" if law == "native" else "changed", a, b)
        if law == "native" and changed != strict:
            raise ValueError("A quiet service changed the state")
        if law != "native" and not strict and here in (a, b):
            there = b if here == a else a
            walk.append((here, there))
            here = there
    return state, flags, walk, here


# ---------------------------------------------------------------- the reunion detector
def reduced(state, regs, blank=None):
    """The joint factor of the given registers, built without changing the state.
    Registers listed in `blank` and absent from the state enter with their blank value."""
    blank = blank or {}
    names, amp, seen = [], {(): Fraction(1)}, []
    for r in regs:
        if r not in state.where:
            names, amp = names + [r], {k + (blank[r],): v for k, v in amp.items()}
            continue
        f = state.where[r]
        if f in seen:
            continue
        seen.append(f)
        names = names + state.regs[f]
        amp = {ka + kb: va * vb for ka, va in amp.items() for kb, vb in state.amp[f].items()}
    return names, amp


def reunion(state, u, s, route=(), codes=CODES):
    """Acceptance of the matched entangled projector on (stock of u, reference of s).
    Reader M: route empty, every seam register unread. Reader L: the flux of each seam of `route`
    (hops from the launch owner towards u) is first translated by the charge of the stock at u.
    `codes` names the code levels of the tagged stock (all five in the test)."""
    seam_regs = [("F", edge(x, y)) for x, y in route]
    names, amp = reduced(state, [("P", u), ("R", s)] + seam_regs, {r: 0 for r in seam_regs})
    pu, pr = names.index(("P", u)), names.index(("R", s))
    hops = [(names.index(("F", edge(x, y))), 1 if x < y else -1) for x, y in route]
    rest = [k for k in range(len(names)) if k not in (pu, pr)]
    residual = defaultdict(Fraction)
    for key, a in amp.items():
        if key[pu] != key[pr] or key[pu] not in codes:
            continue
        image = list(key)
        for k, sign in hops:
            image[k] += sign * Q3[key[pu]]
        residual[tuple(image[k] for k in rest)] += a
    return sum((v * v for v in residual.values()), Fraction(0)) / len(codes) / sum(v * v for v in amp.values())


def calibration():
    """The readers on one seam. Owner 0 holds the tagged stock, owner 1 a vacancy, a Choi single or a double."""
    out = {}
    for name, peer in (("vacancy", 0), ("Choi single", 1), ("double", 2)):
        state = prepare([1, peer])
        serve(state, "repair", 0, 1)
        row = {"native service: M at the launch owner, M at the peer":
               [str(reunion(state, 0, 0)), str(reunion(state, 1, 0))]}
        state = prepare([1, peer])
        serve(state, "exchange", 0, 1)
        row["booked exchange: M at the launch owner, M at the peer, L at the peer"] = [
            str(reunion(state, 0, 0)), str(reunion(state, 1, 0)), str(reunion(state, 1, 0, [(0, 1)]))]
        serve(state, "exchange", 0, 1)
        row["exchange and its inverse: M at the launch owner"] = str(reunion(state, 0, 0))
        out["peer holds a " + name] = row
    # a tagged stock on the three colour codes, which carry one charge: no charge record tells its codes apart
    colours = (1, 2, 3)
    state = Product()
    state.add([("P", 0), ("R", 0)], {(c, c): Fraction(1) for c in colours})
    state.add([("P", 1)], {(VAC,): Fraction(1)})
    serve(state, "exchange", 0, 1)
    delivered = reunion(state, 1, 0, codes=colours)
    state = Product()
    state.add([("P", 0), ("R", 0)], {(c, c): Fraction(1) for c in colours})
    state.add([("P", 1)], {(2,): Fraction(1)})
    out["tagged stock on the three colour codes"] = {
        "booked exchange onto a vacancy: M at the peer": str(delivered),
        "independent colour stock at the peer: M at the peer": str(reunion(state, 1, 0, codes=colours))}
    return out


def pair_reading(state, t, q):
    """Readings of the weak half at t and of its partner at q (the previous holder), with their seam.
    Sharp weak labels at both owners; the weak determinant projector on the two stocks with the seam
    unread; the same projector after the seam flux is translated by the charge of the stock at t."""
    reg = ("F", edge(q, t))
    names, amp = reduced(state, [("P", t), ("P", q), reg], {reg: 0})
    pt, pq, pf = names.index(("P", t)), names.index(("P", q)), names.index(reg)
    rest = [k for k in range(len(names)) if k not in (pt, pq)]
    total = sum(v * v for v in amp.values())
    upper = sum((v * v for k, v in amp.items() if k[pt] == 4), Fraction(0)) / total
    opposite = sum((v * v for k, v in amp.items() if {k[pt], k[pq]} == {4, 5}), Fraction(0)) / total
    out = {"end_owner_reads_weak_upper": upper, "the_two_owners_read_opposite_weak_labels": opposite}
    for name, dressed in (("determinant_projector_seam_unread", False), ("determinant_projector_with_seam", True)):
        residual = defaultdict(Fraction)
        for key, a in amp.items():
            if {key[pt], key[pq]} != {4, 5}:
                continue
            image = list(key)
            if dressed:
                image[pf] += (1 if q < t else -1) * Q3[key[pt]]
            residual[tuple(image[k] for k in rest)] += a if key[pt] == 4 else -a
        out[name] = sum((v * v for v in residual.values()), Fraction(0)) / 2 / total
    return out


PLANTS = {
    "sharp code 1": ([], {(1,): 1}), "sharp code 2": ([], {(2,): 1}), "sharp code 3": ([], {(3,): 1}),
    "sharp code 4": ([], {(4,): 1}), "sharp code 5": ([], {(5,): 1}),
    "equal superposition": ([], {(c,): 1 for c in CODES}),
    "half of a fresh Choi pair": (["Y"], {(c, c): 1 for c in CODES}),
    "half of a fresh weak determinant": (["Y"], {(4, 5): 1, (5, 4): -1}),
}


def planted_relay(state, t, s, route):
    """C1: the stock of t is taken away and an independent code stock is put in its place."""
    out = {}
    for name, (extra, amp) in PLANTS.items():
        work = state.copy()
        work.rename(("P", t), ("X", t))
        work.add([("P", t)] + [(tag, t) for tag in extra], {k: Fraction(v) for k, v in amp.items()})
        out[name] = [reunion(work, t, s), reunion(work, t, s, route)]
    return out


def full_swap(state, s, route):
    """C2: booked full exchanges along the route, then the same exchanges in reverse order."""
    work = state.copy()
    for x, y in route:
        serve(work, "exchange", x, y)
    target = route[-1][1]
    there = {"target": target, "M_target": reunion(work, target, s), "L_target": reunion(work, target, s, route),
             "M_home": reunion(work, s, s), "load_law_target": work.load_law(target)}
    for x, y in reversed(route):
        serve(work, "exchange", x, y)
    there["M_home_after_inverse"] = reunion(work, s, s)
    return there


def fractions(values):
    return [str(v) for v in values]


# ---------------------------------------------------------------- the test
def main(level=1):
    rows, graph, back, ballot, home, offers = read_sphere(level)
    n = len(home)
    schedule = kernel_order(graph, back, ballot)
    record = json.loads(ROUTES.read_text())
    survey = next(x for x in record["surveys"] if x["level"] == level)
    if survey["seed"] != SEED:
        raise ValueError("Row 30 record names another seed")

    registered = sharp_pass(home, graph, offers, schedule)
    mismatches = check_registered(rows, registered)
    enrolled = [(i, int(graph[i][s])) for i in range(n) for s in range(3)
                if int(rows[i, 4 + s]) >> 4 != 3 and i < int(graph[i][s])]
    index_of = {pair: k for k, pair in enumerate(enrolled)}
    strict_edges = sorted(index_of[edge(a, b)] for a, _, b, _, status, *_ in registered["receipts"] if status == 1)
    slots_enrolled = [[s for s in range(3) if offers[i] >> s & 1 and offers[int(graph[i][s])] >> int(back[i][s]) & 1]
                      for i in range(n)]

    # the registered replica as an exact state, once
    state_registered, flags_registered, _, _ = quantum_pass(home, offers, schedule)
    if [f for f in flags_registered if f != 3] != [r[4] for r in registered["receipts"] if r[4] != 3]:
        raise ValueError("Exact and sharp replays disagree on a guard flag")

    rng_assignments = []
    for k in CODES:
        rng_assignments.append((f"every other single at code {k}", lambda i, k=k: k))
    for salt in (11, 12, 13):
        draw = random.Random(SEED * 100 + salt)
        table = [draw.choice(CODES) for _ in range(n)]
        rng_assignments.append((f"seeded random codes {salt}", lambda i, table=table: table[i]))

    launches, reconstruction_mismatch, flags_elsewhere = [], 0, 0
    most_changes = max(registered["changes"])
    for item in survey["all_launches"]:
        s, delta = item["source"], item["sign"]
        trial_home = list(home)
        trial_home[s] += delta
        trial = sharp_pass(trial_home, graph, offers, schedule)
        most_changes = max(most_changes, *trial["changes"])
        # the one-load difference between the two replicas, after every service
        path, hops = [s], []
        for receipt_r, receipt_t, loads_r, loads_t in zip(registered["receipts"], trial["receipts"],
                                                          registered["history"], trial["history"]):
            differing = [i for i in range(n) if loads_r[i] != loads_t[i]]
            if len(differing) != 1 or loads_t[differing[0]] - loads_r[differing[0]] != delta:
                raise ValueError("The two replicas do not differ at one owner by one load")
            if differing[0] != path[-1]:
                a, _, b, _, status_r, *_ = receipt_r
                status_t, rank = receipt_t[4], receipt_t[7]
                if {a, b} != {path[-1], differing[0]} or {status_r, status_t} != {0, 1}:
                    raise ValueError("A hop without exactly one strict replica")
                hops.append({"from": path[-1], "to": differing[0], "rank": rank,
                             "strict_in": "registered" if status_r == 1 else "launch"})
                path.append(differing[0])
        t = path[-1]
        changed = sorted(index_of[edge(r[0], r[2])] for r, q in zip(registered["receipts"], trial["receipts"])
                         if r[4] != q[4])
        reconstruction_mismatch += path != item["path"] or changed != item["changed_guard_edges"]
        flags_elsewhere += changed != sorted(index_of[edge(h["from"], h["to"])] for h in hops)

        base = home[s]
        kind = {(0, 1): "V+", (1, -1): "V-", (1, 1): "D+", (2, -1): "D-"}[(base, delta)]
        tagged_is_launch = kind in ("V+", "D-")
        tagged_home = trial_home if tagged_is_launch else home
        if tagged_home[s] != 1:
            raise ValueError("The tagged replica has no load-one stock at the launch owner")
        if tagged_is_launch:
            state, flags, _, _ = quantum_pass(tagged_home, offers, schedule)
            if [f for f in flags if f != 3] != [r[4] for r in trial["receipts"] if r[4] != 3]:
                raise ValueError("Exact and sharp replays disagree on a guard flag of the launch replica")
        else:
            state = state_registered
        tagged_sharp, other_sharp = (trial, registered) if tagged_is_launch else (registered, trial)
        route = [(x, y) for x, y in zip(path, path[1:])]

        profile_m = [reunion(state, u, s) for u in range(n)]
        load_laws = [state.load_law(u) for u in range(n)]
        closed = [Fraction(1) if u == s else load_laws[u][1] / 25 for u in range(n)]
        end_m, end_l = profile_m[t], reunion(state, t, s, route)
        home_m = profile_m[s]

        def stock(sharp, owner):
            value = sharp["load"][owner]
            if value == 0:
                return "vacancy"
            if value == 2:
                return "own prepared double"
            if sharp["payload"][owner] == 2:
                return f"weak half formed with owner {int(graph[owner][sharp['partner'][owner]])}"
            return "prepared Choi single"

        # the loaded replica has one load more; a hop is a split when that replica makes the strict write
        loaded_is_launch = delta == 1
        loaded_sharp = trial if loaded_is_launch else registered
        for hop in hops:
            hop["kind"] = ("a double of the loaded replica splits across the seam"
                           if (hop["strict_in"] == "launch") == loaded_is_launch
                           else "the loaded replica stays as it is; the other replica writes")
        loaded_pair = None
        if t != s and loaded_sharp["load"][t] == 1:
            if loaded_is_launch == tagged_is_launch:
                loaded_state = state
            elif loaded_is_launch:
                loaded_state = quantum_pass(trial_home, offers, schedule)[0]
            else:
                loaded_state = state_registered
            partner_owner = int(graph[t][loaded_sharp["partner"][t]])
            if loaded_sharp["payload"][t] != 2 or partner_owner != path[-2]:
                raise ValueError("The end stock of the loaded replica is not a half formed with the previous holder")
            loaded_pair = pair_reading(loaded_state, t, partner_owner)

        entry = {
            "source": s, "sign": delta, "kind": kind,
            "tagged_replica": "launch" if tagged_is_launch else "registered",
            "end_stock_in_loaded_replica": stock(loaded_sharp, t), "loaded_replica_pair_reading": loaded_pair,
            "path": path, "end_owner": t, "hops": hops,
            "settled_load_at_end": [registered["load"][t], trial["load"][t]],
            "end_stock_in_tagged_replica": stock(tagged_sharp, t),
            "end_stock_in_other_replica": stock(other_sharp, t),
            "load_law_at_end": load_laws[t],
            "M_home": home_m, "M_end": end_m, "L_end": end_l,
            "M_profile_matches_closed_form": profile_m == closed,
            "M_profile_owners_above_1_over_25": [u for u in range(n) if profile_m[u] > Fraction(1, 25)],
            "M_profile_sum": sum(profile_m),
        }
        # C1 planted relay at the end owner
        entry["C1"] = planted_relay(state, t, s, route)
        # C2 booked full swap along the path; for a stationary launch to the first enrolled neighbour
        swap_route = route or ([(s, int(graph[s][slots_enrolled[s][0]]))] if slots_enrolled[s] else [])
        entry["C2"] = full_swap(state, s, swap_route) if swap_route else None
        entry["C2_route"] = swap_route
        # C3 changed law: every quiet service a full exchange; other singles at sharp codes (Level 1 only)
        c3 = []
        for name, code_of in (rng_assignments if level == 1 else []):
            codes = {i: code_of(i) for i in range(n) if tagged_home[i] == 1 and i != s}
            changed_state, _, walk, final = quantum_pass(tagged_home, offers, schedule, law="exchange",
                                                         codes=codes, follow=s)
            c3.append({"final_holder": final, "walk_hops": len(walk),
                       "M_home": reunion(changed_state, s, s), "M_final": reunion(changed_state, final, s),
                       "L_final": reunion(changed_state, final, s, walk)})
        entry["C3"] = {"assignments_agree": all(x == c3[0] for x in c3), **c3[0]} if c3 else None
        launches.append(entry)

    # ------------------------------------------------------------ summary
    def tally(rows_, key):
        return dict(sorted(Counter(str(key(x)) for x in rows_).items()))

    def short(text):
        return text.split(" formed")[0]

    one_25 = Fraction(1, 25)
    moved = [x for x in launches if x["end_owner"] != x["source"]]      # the difference ends at another owner
    stayed = [x for x in launches if x["end_owner"] == x["source"]]     # the difference stays at the launch owner

    def decide(x):
        if x["L_end"] == 1 and x["M_home"] <= one_25:
            return "one body"
        if max(x["M_end"], x["L_end"]) <= one_25 and x["M_home"] == 1:
            return "relay"
        return "other"

    def reading(x):
        """The state and owner that the launch owner's detector reads: one registered single is read
        through its V- and its D+ launch, and every launch replica is a preparation of its own."""
        return ("launch", x["source"], x["sign"]) if x["tagged_replica"] == "launch" else ("registered", x["source"])

    by_kind = {}
    for kind in KINDS:
        sub = [x for x in launches if x["kind"] == kind]
        sub_moved = [x for x in sub if x["end_owner"] != x["source"]]
        by_kind[kind] = {
            "launches": len(sub), "tagged_replica": sub[0]["tagged_replica"],
            "loaded_replica": "launch" if sub[0]["sign"] == 1 else "registered",
            "difference_stays_at_the_launch_owner": len(sub) - len(sub_moved),
            "difference_ends_at_another_owner": len(sub_moved),
            "hops_histogram": tally(sub, lambda x: len(x["hops"])),
            "M_home": tally(sub, lambda x: x["M_home"]),
            "M_end_where_the_difference_ends_at_another_owner": tally(sub_moved, lambda x: x["M_end"]),
            "L_end_where_the_difference_ends_at_another_owner": tally(sub_moved, lambda x: x["L_end"]),
            "end_stock_in_tagged_replica": tally(sub_moved, lambda x: short(x["end_stock_in_tagged_replica"])),
            "end_stock_in_other_replica": tally(sub_moved, lambda x: short(x["end_stock_in_other_replica"])),
            "end_stock_in_loaded_replica": tally(sub_moved, lambda x: short(x["end_stock_in_loaded_replica"])),
        }
    code_all = [x for x in launches if x["kind"] in ("V+", "V-")]
    double_all = [x for x in launches if x["kind"] in ("D+", "D-")]
    code_moved = [x for x in moved if x["kind"] in ("V+", "V-")]
    double_moved = [x for x in moved if x["kind"] in ("D+", "D-")]
    hop_replica = Counter((k, h["strict_in"]) for x in launches for k, h in enumerate(x["hops"], 1))
    pairs = [x["loaded_replica_pair_reading"] for x in moved if x["loaded_replica_pair_reading"]]
    c1_all = [v for x in launches for pair in x["C1"].values() for v in pair]
    c1_stayed = [v for x in stayed for pair in x["C1"].values() for v in pair]
    c1_moved = [v for x in moved for pair in x["C1"].values() for v in pair]
    c2 = [x["C2"] for x in launches if x["C2"]]
    c3 = [x["C3"] for x in launches if x["C3"]]
    summary = {
        "launches": len(launches), "launches_by_sign": tally(launches, lambda x: x["sign"]),
        "difference_ends_at_another_owner": len(moved), "difference_stays_at_the_launch_owner": len(stayed),
        "paths_by_number_of_hops": tally(moved, lambda x: len(x["hops"])),
        "largest_number_of_load_changes_of_one_owner_in_one_replica": most_changes,
        "code_stock_launches (V+ and V-)": {
            "launches": len(code_all),
            "difference_stays_at_the_launch_owner": len(code_all) - len(code_moved),
            "difference_ends_at_another_owner": len(code_moved),
            "decision_where_the_difference_ends_at_another_owner": {
                "relay (M_end, L_end <= 1/25 and M_home = 1)": sum(decide(x) == "relay" for x in code_moved),
                "one body (L_end = 1 and M_home <= 1/25)": sum(decide(x) == "one body" for x in code_moved),
                "other": sum(decide(x) == "other" for x in code_moved)},
            "M_home": tally(code_all, lambda x: x["M_home"]),
            "M_end_where_the_difference_ends_at_another_owner": tally(code_moved, lambda x: x["M_end"]),
            "first_hop": tally(code_moved, lambda x: x["hops"][0]["kind"]),
        },
        "double_launches (D+ and D-), not decided": {
            "reason": "the detector reads the load-one stock of the replica without the extra load",
            "launches": len(double_all),
            "difference_stays_at_the_launch_owner": len(double_all) - len(double_moved),
            "difference_ends_at_another_owner": len(double_moved),
            "M_home_on_that_stock": tally(double_all, lambda x: x["M_home"]),
            "M_end_on_that_stock_where_the_difference_ends_at_another_owner":
                tally(double_moved, lambda x: x["M_end"]),
            "with_a_weak_half_at_the_end_owner_in_the_loaded_replica":
                sum(x["end_stock_in_loaded_replica"].startswith("weak half") for x in double_moved),
            "first_hop": tally(double_moved, lambda x: x["hops"][0]["kind"]),
        },
        "M_home_all_launches": tally(launches, lambda x: x["M_home"]),
        "distinct_readings_of_the_launch_owner": {
            "distinct pairs of replica and owner": len({reading(x) for x in launches}),
            "registered singles, each read through one V- and one D+ launch":
                len({reading(x) for x in launches if x["tagged_replica"] == "registered"}),
            "launch replicas of V+ and D-": len({reading(x) for x in launches if x["tagged_replica"] == "launch"}),
        },
        "M_end_where_the_difference_ends_at_another_owner": tally(moved, lambda x: x["M_end"]),
        "L_end_where_the_difference_ends_at_another_owner": tally(moved, lambda x: x["L_end"]),
        "M_end_where_the_difference_stays": tally(stayed, lambda x: x["M_end"]),
        "launches_ending_at_another_owner_that_read_1_over_25_there_exactly_when_the_path_has_an_even_number_of_hops":
            sum((x["M_end"] == one_25) == (len(x["hops"]) % 2 == 0) for x in moved),
        "closed_form_matches_all_owner_profiles": all(x["M_profile_matches_closed_form"] for x in launches),
        "owners_above_1_over_25_is_the_launch_owner_only":
            all(x["M_profile_owners_above_1_over_25"] == [x["source"]] for x in launches),
        "by_kind": by_kind,
        "tagged_replica": {
            "end_stock_where_the_difference_ends_at_another_owner":
                tally(moved, lambda x: short(x["end_stock_in_tagged_replica"])),
        },
        "loaded_replica": {
            "end_stock_where_the_difference_ends_at_another_owner":
                tally(moved, lambda x: short(x["end_stock_in_loaded_replica"])),
            "hop_kinds": tally([h for x in launches for h in x["hops"]], lambda h: h["kind"]),
            "launches_by_hop_kinds_in_order": tally(moved, lambda x: " | ".join(
                "split" if h["kind"].startswith("a double") else "pass" for h in x["hops"])),
            "weak_half_arrivals": len(pairs),
            "pair_readings": {k: tally(pairs, lambda r, k=k: r[k]) for k in (
                "end_owner_reads_weak_upper", "the_two_owners_read_opposite_weak_labels",
                "determinant_projector_seam_unread", "determinant_projector_with_seam")},
        },
        "hops": sum(len(x["hops"]) for x in launches),
        "hops_by_replica_with_the_strict_write": tally([h for x in launches for h in x["hops"]],
                                                       lambda h: h["strict_in"]),
        "launches_whose_differing_flags_are_not_exactly_their_hop_contacts": flags_elsewhere,
        "hop_number_and_replica_with_the_strict_write": {f"hop {k}, strict in the {name} replica": v
                                                         for (k, name), v in sorted(hop_replica.items())},
        "C1_planted_relay": {
            "values_M_and_L_over_all_launches_and_states": dict(Counter(str(v) for v in c1_all)),
            "values_where_the_end_owner_is_the_launch_owner": dict(Counter(str(v) for v in c1_stayed)),
            "launches_where_the_end_owner_is_the_launch_owner": len(stayed),
            "distinct_pairs_of_replica_and_owner_among_them": len({reading(x) for x in stayed}),
            "values_where_the_end_owner_is_another_owner": dict(Counter(str(v) for v in c1_moved)),
        },
        "C2_full_swap": {
            "launches_with_a_route": len(c2),
            "distinct_pairs_of_replica_and_route": len({(reading(x), tuple(x["C2_route"])) for x in launches if x["C2"]}),
            "stationary_launches_without_enrolled_gateway": sum(x["C2"] is None for x in launches),
            "L_target": tally(c2, lambda x: x["L_target"]), "M_target": tally(c2, lambda x: x["M_target"]),
            "M_home": tally(c2, lambda x: x["M_home"]),
            "M_home_after_inverse": tally(c2, lambda x: x["M_home_after_inverse"]),
            "load_law_target": tally(c2, lambda x: " ".join(fractions(x["load_law_target"])))},
        "C3_changed_law": "not run on this level" if level != 1 else {
            "code_assignments_of_the_other_singles": len(rng_assignments),
            "assignments_agree_on_every_launch": all(x["assignments_agree"] for x in c3),
            "distinct_pairs_of_replica_and_owner": len({reading(x) for x in launches}),
            "tagged_stock_left_home": sum(x["C3"]["final_holder"] != x["source"] for x in launches),
            "tagged_stock_ended_at_home": sum(x["C3"]["final_holder"] == x["source"] for x in launches),
            "M_home": tally(c3, lambda x: x["M_home"]), "M_final": tally(c3, lambda x: x["M_final"]),
            "L_final": tally(c3, lambda x: x["L_final"]),
            "walk_hops": tally(c3, lambda x: x["walk_hops"])},
    }

    def row(x):
        c1 = {str(v) for pair in x["C1"].values() for v in pair}
        c2_, c3_ = x["C2"], x["C3"]
        cells = dict(zip(LAUNCH_COLUMNS, [
            x["source"], x["sign"], x["kind"], x["tagged_replica"], x["path"], x["end_owner"],
            [[h["from"], h["to"], h["rank"], h["strict_in"]] for h in x["hops"]], x["settled_load_at_end"],
            str(x["M_home"]), str(x["M_end"]), str(x["L_end"]), fractions(x["load_law_at_end"]),
            c1.pop() if len(c1) == 1 else {k: fractions(v) for k, v in x["C1"].items()},
            [list(pair) for pair in x["C2_route"]],
            None if c2_ is None else [c2_["target"], str(c2_["M_target"]), str(c2_["L_target"]), str(c2_["M_home"]),
                                      fractions(c2_["load_law_target"]), str(c2_["M_home_after_inverse"])],
            None if c3_ is None else [c3_["final_holder"], c3_["walk_hops"], str(c3_["M_home"]),
                                      str(c3_["M_final"]), str(c3_["L_final"])],
            None if c3_ is None else c3_["assignments_agree"],
            str(x["M_profile_sum"]), short(x["end_stock_in_tagged_replica"]),
            short(x["end_stock_in_loaded_replica"]),
        ]))
        return [cells[name] for name in columns]

    # Level 1 keeps every column; the replication keeps the columns that the third way reads
    columns = LAUNCH_COLUMNS if level == 1 else (
        "source", "sign", "kind", "path", "M at the launch owner", "M at the end owner", "L at the end owner",
        "sum of M over all owners")

    result = {
        "test": "One body or a relay (row 02, Step 1), method A: Python, registered electric law",
        "release": RELEASE, "seed": SEED, "level": level, "owners": n,
        "scope": "declared test" if level == 1 else "replication outside the declared design, controls C1 and C2 only",
        "charges_of_the_five_codes_in_thirds_of_e": [Q3[c] for c in CODES],
        "inputs_sha256": {
            f"release manifest level{level}/manifest.json (constant of this script)": MANIFEST_SHA256[level],
            f"runs/level{level}-seed{SEED}.npz, as listed in the manifest": digest(archive_path(level)),
            "primary rows, as listed in the manifest": sha256(np.ascontiguousarray(rows)).hexdigest(),
            "openwave/row_30/material-routes.json": digest(ROUTES),
            "electric.py": digest(LAW / "electric.py"),
            "model/experiments/joined_seam/replay.py": digest(RER / "model/experiments/joined_seam/replay.py"),
        },
        "reconstruction": {
            "registered_pass_field_mismatches_against_archived_rows": mismatches,
            "services_strict_quiet_abstained": [sum(r[4] == k for r in registered["receipts"]) for k in (1, 0, 3)],
            "settled_loads_0_1_2": [registered["load"].count(v) for v in range(3)],
            "home_loads_0_1_2": [home.count(v) for v in range(3)],
            "enrolled_contacts": len(enrolled),
            "enrolled_edge_list_equals_row_30_record": [list(e) for e in enrolled] == survey["enrolled_edge_endpoints"],
            "registered_strict_edge_indices": strict_edges,
            "registered_strict_edges_equal_row_30_record": strict_edges == survey["sham_strict_edge_indices"],
            "launches_in_row_30_record": len(survey["all_launches"]),
            "launches_with_path_or_guard_edges_differing_from_the_record": reconstruction_mismatch,
        },
        "one_seam_calibration_of_the_readers": calibration() if level == 1 else None,
        "summary": summary, "launch_columns": list(columns), "launches": "@launches@",
    }
    output = HERE / ("reunion-python.json" if level == 1 else f"reunion-python-level{level}.json")
    output.write_text(dump(result, [row(x) for x in launches]))
    print(dump({k: result[k] for k in ("release", "seed", "level", "inputs_sha256", "reconstruction", "summary")}),
          end="")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--level", type=int, choices=(1, 2), default=1)
    main(parser.parse_args().level)
