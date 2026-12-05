"""Row 19, experiment E, method 1: does a registered process pay for the joint record of a formed pair?

From the RER root, with the Python packages of requirements.txt (the registered work probe and the row 2 modules
that this script imports need SciPy):

    python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/joint_record_payment/pay_census.py [--collider PATH]

PATH is the checkout of the Large Defect Collider (default: the folder large-defect-collider beside the RER
checkout). The script reads four of its files for the citations and the digests of the census and runs none of
its code.

Three arms of one pair: I, the pair as the registered strict write leaves it; F, the same pair after a known sign
reversal of one member (sign -1 on the lower weak level); D, the fair unread mixture of I and F. Per-arm lists in
the result file follow the order I, F with the reversal on the lower address, F with the reversal on the higher
address, D with the reversal on the lower address.

Registered code for every operation:
  electric.repair_terms (strict write and quiet repair), electric.swap_term (booked full exchange with its flux
  transport), electric.ElectricField.step (source-free face step and inverse, on one sharp word per term),
  thermal_probes/work/work_probe.py (observed, instrument, step, trial: the registered weight and its strokes),
  openwave/row_02/tagged_energy.transducer (the strict-write adjoint with its gap weight),
  coupled/joint_structure.turns and pulse (the registered signed port pulses, exact in Q(exp(2 pi i/60))),
  and the archive reader `sphere` of the premise record premises/area_and_stress/pair_seam.py (import by path).

Parts
  A  registered Level 1 and Level 2 spheres, seed 2026120113: every strict birth, each member, each enrolled outside
     seam of that member. Process: the booked full exchange of the member with that neighbour, and its inverse.
     Readers: the joint reading of the pair's seam (odd-exchange probability), the registered weight under the site
     and the bond assignment, the field budget sum(E^2)/18, every sharp record, the declared bond generator on every
     enrolled bond that touches the three owners. Control: the weight on the vacancy and double standard of the birth.
  B  declared three-owner chart (owners 0, 1, 2, seams 0-1, 0-2, 1-2, face (0, 1, 2), step 1/3): every sequence of
     one to LMAX registered sharp-word operations, seven stocks at owner 2, both orientations of the write.
  C  the registered signed port pulses on one member, routed over the forming seam (24 pulses, both members).
  D  the strict-write adjoint with its gap weight: the registered transducer with the link unread, and its lift to
     the electric write image (a declaration of this test, compared with the registered matrix). Operator balances
     under three assignments: the site assignment of the work meter, the declared bond generator, and the written
     form of the declared bond generator.
  E  planted control: a two-rung store coupled to the exchange parity by a transposition of the same kind. This
     script reads it by projection onto the formed and the reversed pair; independent_check.py reads the rung of
     the same planted store as a sharp record.
  F  changed law: the exchange without flux transport.
  G  one registered face step on the three Level 1 births, on the declared Level 1 chart of the premise record
     premises/seam_field_on_matter (level1_chart.py, import by path).

The census of this script lists the operations and stores of SOURCES below and no others. The commissioned
exchange-strength ledger of openwave/row_19/COMPACT_COUPLING_WORK.md and the operations that this census leaves
out are read by independent_check.py. The script stops when a cited line has moved and when a weight does not
read its vacancy and double standard. It holds no stop on the contrast of the joint reading: that contrast is
compared, case by case, by pay_census_kernel.mjs.
Writes pay-census.json beside this file.
"""
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
import argparse
import importlib.util
import json
import os
import re
import sys
import time

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
RER = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(RER))
LAW = RER / "model/candidate_laws/reciprocal_seam"

from model.candidate_laws.reciprocal_seam.electric import (  # noqa: E402
    CHARGE_THIRDS, ElectricField, repair_terms, swap_term)
from model.experiments.joined_seam.replay import DOUBLE, KAPPA, LOADS, VACANT, WEAK_DOWN, WEAK_UP  # noqa: E402
from model.candidate_laws.reciprocal_seam.thermal_probes.work import work_probe as wp  # noqa: E402
from model.candidate_laws.reciprocal_seam.openwave.row_02.tagged_energy import transducer  # noqa: E402
from model.candidate_laws.reciprocal_seam.coupled import joint_structure as js  # noqa: E402

FIRST = LAW / "openwave/premises/area_and_stress/pair_seam.py"
spec = importlib.util.spec_from_file_location("area_and_stress_pair_seam", FIRST)
first = importlib.util.module_from_spec(spec)
spec.loader.exec_module(first)

RELEASE, SEED = "20261203-electric-seams-v1", 2026120113
FINE = {0: (VACANT,), 1: (1, 2, 3, 4, 5), 2: (DOUBLE,)}      # the ordinary sharp refinement of a load (area_and_stress)
H_STEP = F(1, 3)                                             # registered default step of ElectricField.step
LMAX = 4                                                     # longest sequence of part B, a declaration of this test
Q = CHARGE_THIRDS
L = "model/candidate_laws/reciprocal_seam/"
J = "model/experiments/joined_seam/"
INPUTS = [L + "electric.py", L + "runs/manifest.json", L + "runs/level1-seed2026120113.npz",
          L + "runs/level2-seed2026120113.npz", L + "thermal_probes/work/work_probe.py",
          L + "openwave/row_02/tagged_energy.py", L + "openwave/row_02/common_port.py", L + "coupled/joint_structure.py",
          L + "openwave/premises/area_and_stress/pair_seam.py", J + "replay.py", J + "current_epoch.py",
          L + "openwave/premises/seam_field_on_matter/level1_chart.py",
          L + "openwave/premises/seam_field_on_matter/alternatives.py", L + "coupled/coupled_run.cpp",
          L + "coupled/electric_run.cpp", L + "engine.py", L + "candidate.py", L + "SPEC.md"]
COLLIDER_INPUTS = ["docs/LSS/work-meter.js", "docs/LSS/electric-field.js", "ENGINE.md", "FEATURES.md"]
ARMS = ["I, the pair as the registered strict write leaves it",
        "F, known sign reversal of the member at the lower address",
        "F, known sign reversal of the member at the higher address",
        "D, fair unread mixture of I and F (reversal on the lower address)"]


# Census of the registered operations and stores: (path from the RER root or from the collider checkout, line, text
# that the line has to contain). The run stops if a cited line has moved.
SOURCES = [
    ("strict write and quiet repair", L + "electric.py", 46, "def repair_terms"),
    ("quiet repair is the identity term", L + "electric.py", 52, "return (LinkTerm(left, right, flux, 1, None, flux),)"),
    ("booked full exchange with flux transport", L + "electric.py", 57, "def swap_term"),
    ("field object holds one sharp word", L + "electric.py", 69, "One sharp electric comparison"),
    ("face step", L + "electric.py", 128, "def step"),
    ("one strict write per owner", L + "electric.py", 152, "more than one strict write"),
    ("registered exchange is the pi exposure of the contact", L + "candidate.py", 23, "'contrast_coupling': 8, 'isolated_contact_exposure': 'pi'"),
    ("specification, quiet branch and joint reading", L + "SPEC.md", 20, "A connected measurement on the pair and its link reads the weak singlet"),
    ("specification, the hand", L + "SPEC.md", 23, "Staging parks the hand. Booked swaps and current pulses advance it."),
    ("specification, face step on values", L + "SPEC.md", 33, "reversible exact comparisons on the registered link and face values"),
    ("exposure between journal entries unspecified", L + "CLOCKS.md", 3, "leaves that exposure unspecified for the subsequent journal readout"),
    ("weight: assignment functions of loads", L + "thermal_probes/work/work_probe.py", 83, "def energy(loads, model)"),
    ("weight: strokes", L + "thermal_probes/work/work_probe.py", 92, "def step(reading, weight, move, energy, model)"),
    ("weight: no third stroke", L + "thermal_probes/work/work_probe.py", 104, "raise ValueError(move)"),
    ("weight: ledger rule", L + "thermal_probes/work/work_probe.py", 106, "new_weight = weight + energy(reading, model) - energy(proposed, model)"),
    ("archive holds no work-storage reading", L + "thermal_probes/work/README.md", 11, "contains no work-storage reading"),
    ("weight is an added instrument", L + "thermal_probes/work/README.md", 15, "The added instrument has a weight"),
    ("no native calorimeter", L + "thermal_probes/work/README.md", 17, "no native calorimeter or weight coupled to them"),
    ("weight follows the supplied model", L + "thermal_probes/work/README.md", 34, "For each model the weight changes by the energy difference across a stroke"),
    ("transducer: declared apparatus", L + "openwave/row_02/tagged_energy.py", 43, "orthogonal complement is assigned identity in this declared apparatus"),
    ("transducer: transposition", L + "openwave/row_02/tagged_energy.py", 44, "exchange = sp.eye(9) - (returned - written) * (returned - written).H"),
    ("known sign reversal is a control", L + "openwave/row_04/flux_phase.py", 80, "phase_flip = sp.diag(*(-1 if left == WEAK_DOWN else 1"),
    ("signed port pulse", L + "coupled/joint_structure.py", 84, "def pulse(projectors, exponent)"),
    ("signed port pulse, text", L + "coupled/ELECTRIC_READERS.md", 93, "The signed turn is"),
    ("the hand's exposure is set by the booking", L + "coupled/coupled_run.cpp", 231, "unsigned outbound=12*table.length[chart]+ticks+12;"),
    ("row schema: the hand's exposure", L + "coupled/row_schema.json", 195, '"name": "raw_exposure"'),
    ("face step on superposed terms is commissioned", L + "openwave/premises/seam_field_on_matter/README.md", 11, "No registered code and no line of the specification applies the face step to superposed terms"),
    ("area and stress record: the generator is declared", L + "openwave/premises/area_and_stress/README.md", 15, "The specification registers port generators and the booked exchange, not this sum"),
    ("meters of final records give zero contrast", L + "openwave/row_19/TWO_COLLAR_SOURCE.md", 34, "necessarily gives zero contrast on the matched readout"),
    ("prototype: written and blank form of the generator", "model/experiments/joined_seam/README.md", 23, "conjugates the written generator"),
    ("prototype: free generator of the cell", "model/experiments/joined_seam/replay.py", 262, "free += (identity - endpoint_swap) / 2 + KAPPA * contrast"),
    ("collider kernel: three material operations", "COLLIDER/docs/LSS/electric-field.js", 16, "const ops={repair:0,exchange:1,withhold:2};"),
    ("collider meter: one chosen branch of the write", "COLLIDER/docs/LSS/work-meter.js", 73, "const birth = materialTerms(kernel,'repair',6,0).findIndex"),
    ("collider meter: field budget", "COLLIDER/docs/LSS/work-meter.js", 79, "const fieldBudget"),
    ("collider meter: ledger rule", "COLLIDER/docs/LSS/work-meter.js", 125, "const rungChange = 2*(config.donorExcess-config.bankExcess+config.controllerWork)-fieldDelta72/36;"),
    ("collider meter: integral rung changes only", "COLLIDER/docs/LSS/work-meter.js", 128, "Transfer does not match an available weight spacing"),
    ("collider meter: commissioned", "COLLIDER/docs/LSS/work-meter.js", 167, "commissioned:"),
    ("collider meter: no native removal energy", "COLLIDER/docs/LSS/work-meter.js", 170, "nativeDonorRemovalEnergy:null"),
    ("collider engine guide", "COLLIDER/ENGINE.md", 77, "The commissioned weight has rungs 0 through 8"),
    ("collider feature guide", "COLLIDER/FEATURES.md", 11, "Commissioned apparatus"),
]


def checked_sources(collider):
    out = []
    for what, path, line, text in SOURCES:
        real = collider / path[len("COLLIDER/"):] if path.startswith("COLLIDER/") else RER / path
        lines = real.read_text().splitlines()
        require(text in lines[line - 1], f"citation moved: {path} line {line}: {text}")
        out.append({"what": what, "file": path, "line": line, "contains": text})
    return out


def require(test, why):
    if not test:
        raise SystemExit("FAILED: " + why)


def sha(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def frac(x):
    r = sp.Rational(x)
    return F(int(r.p), int(r.q))


def show(x):
    return str(F(x))


# ------------------------------------------------------------------ sharp words and registered operations
class Chart:
    """Owners, enrolled seams (lower address first) and faces. A word is (stocks, fluxes, face values, collars)."""

    def __init__(self, owners, seams, faces=()):
        self.owners = tuple(owners)
        self.oi = {o: i for i, o in enumerate(self.owners)}
        self.seams = tuple(tuple(sorted(s)) for s in seams)
        self.si = {s: i for i, s in enumerate(self.seams)}
        self.faces = tuple(tuple(f) for f in faces)

    def word(self, stocks):
        return (tuple(stocks[o] for o in self.owners), (F(0),) * len(self.seams), (F(0),) * len(self.faces),
                (None,) * len(self.seams))

    def repair(self, wave, seam):
        """The completed native comparison, electric.repair_terms: strict write or quiet identity."""
        i, (a, b) = self.si[seam], (self.oi[o] for o in seam)
        out = {}
        for (st, fl, mg, co), amp in wave.items():
            for t in repair_terms(st[a], st[b], fl[i]):
                s2, f2, c2 = list(st), list(fl), list(co)
                s2[a], s2[b], f2[i] = t.left, t.right, F(t.flux)
                if t.collar is not None:
                    require(co[i] is None, "a second strict write on one seam")
                    c2[i] = t.collar
                key = (tuple(s2), tuple(f2), mg, tuple(c2))
                out[key] = out.get(key, 0) + amp * frac(t.amplitude)
        return {k: v for k, v in out.items() if v != 0}

    def exchanged(self, key, seam):
        st, fl, mg, co = key
        i, (a, b) = self.si[seam], (self.oi[o] for o in seam)
        t = swap_term(st[a], st[b], fl[i])
        s2, f2 = list(st), list(fl)
        s2[a], s2[b], f2[i] = t.left, t.right, F(t.flux)
        return (tuple(s2), tuple(f2), mg, co)

    def exchange(self, wave, seam):
        """The booked full exchange with its flux transport, electric.swap_term. It is its own inverse."""
        return {self.exchanged(k, seam): v for k, v in wave.items()}

    def step(self, wave, inverse=False):
        """The registered face step on the sharp word of every term, amplitude unchanged (the unit-weight lift that
        the research record calls commissioned)."""
        out = {}
        for (st, fl, mg, co), amp in wave.items():
            field = ElectricField(self.seams, {s: fl[i] for s, i in self.si.items()}, faces=self.faces)
            for j, face in enumerate(self.faces):
                field._magnetic[face] = mg[j]
            field.step(H_STEP, inverse=inverse)
            key = (st, tuple(F(field.read(*s)) for s in self.seams),
                   tuple(F(field._magnetic[f]) for f in self.faces), co)
            require(key not in out, "the face step merged two words")
            out[key] = amp
        return out

    # ---- readers
    def odd(self, mix, seam, dressed=True):
        """Joint reading of both stocks of a seam and its link: probability of the odd outcome of the exchange."""
        total = F(0)
        a, b = (self.oi[o] for o in seam)
        for w, wave in mix:
            for key, amp in wave.items():
                if dressed:
                    other = self.exchanged(key, seam)
                else:                                   # changed law: the same exchange without flux transport
                    s2 = list(key[0])
                    s2[a], s2[b] = s2[b], s2[a]
                    other = (tuple(s2),) + key[1:]
                total += w * amp * wave.get(other, 0)
        return (1 - total) / 2

    def contrast(self, mix, seam):
        a, b = (self.oi[o] for o in seam)
        return sum(w * amp * amp * (LOADS[k[0][a]] - LOADS[k[0][b]]) ** 2 for w, wave in mix for k, amp in wave.items())

    def sharp_law(self, mix):
        law = {}
        for w, wave in mix:
            for k, amp in wave.items():
                law[k] = law.get(k, 0) + w * amp * amp
        return law

    def load_words(self, mix):
        return {tuple(LOADS[s] for s in k[0]) for _, wave in mix for k in wave}

    def field_budget(self, mix):
        """The collider meter's field budget, sum(E^2)/18 with E in thirds of e: law over the sharp words."""
        law = {}
        for w, wave in mix:
            for k, amp in wave.items():
                value = sum(x * x for x in k[1]) / 18
                law[value] = law.get(value, 0) + w * amp * amp
        return law

    def face_storage(self, key):
        """(E.E + B.B - h B.circ(E))/2, the quadratic form that the registered face step conserves."""
        st, fl, mg, co = key
        total = sum(x * x for x in fl) + sum(m * m for m in mg)
        for j, face in enumerate(self.faces):
            circ = F(0)
            for x, y in zip(face, face[1:] + face[:1]):
                s = tuple(sorted((x, y)))
                circ += fl[self.si[s]] if x < y else -fl[self.si[s]]
            total -= H_STEP * mg[j] * circ
        return total / 2

    def storage_law(self, mix):
        law = {}
        for w, wave in mix:
            for k, amp in wave.items():
                v = self.face_storage(k)
                law[v] = law.get(v, 0) + w * amp * amp
        return law


def z_on(wave, chart, owner):
    """The known sign reversal: sign -1 on every term whose stock at the owner is the lower weak level."""
    i = chart.oi[owner]
    return {k: (-v if k[0][i] == WEAK_DOWN else v) for k, v in wave.items()}


def arms_of(chart, wave, pair):
    a, b = pair
    fa, fb = z_on(wave, chart, a), z_on(wave, chart, b)
    return {"I": [(F(1), wave)], f"F, reversal on {a}": [(F(1), fa)], f"F, reversal on {b}": [(F(1), fb)],
            f"D, on {a}": [(F(1, 2), wave), (F(1, 2), fa)]}


def norm(mix):
    return sum(w * amp * amp for w, wave in mix for amp in wave.values())


def law_str(law):
    return {show(k): show(v) for k, v in sorted(law.items())}


# ------------------------------------------------------------------ A. the registered spheres
def part_a(level):
    n, bonds, births, home, settled, partner, run = first.sphere(level)       # archive checks of area_and_stress
    z = np.load(LAW / "runs" / run["archive"], allow_pickle=False)
    rows, nb = z["primary_rows"], z["neighbors"]
    history = wp.observed(lambda o: ([int(x) for x in nb[o]], rows[o]))
    peers = {o: sorted({y if x == o else x for x, y in bonds if o in (x, y)}) for o in range(n)}
    rank = {}
    for o in range(n):
        for depth, peer, _, _, outcome in history(o)[2]:
            rank[tuple(sorted((o, peer)))] = depth
    out = {"level": level, "owners": n, "enrolled_bonds": len(bonds), "births": [list(b) for b in births],
           "archive_sha256": run["archive_sha256"], "primary_rows_sha256": run["primary_rows_sha256"],
           "standard": [], "cases": []}
    tally = {"cases": 0, "sharp_law_equal_in_all_arms": 0, "load_word_sharp_and_equal_in_all_arms": 0,
             "inverse_restores_wave_and_weight": 0, "pair_seam_odd_before_I_F": set(), "pair_seam_odd_after": set(),
             "declared_generator_change_I_minus_F": set(), "weight_site_half_units": set(),
             "weight_bond_half_units": set(), "field_budget_mean_change": set(), "declared_generator_change_arm_I": []}

    def prepared(owners, seams, pairs, fine):
        chart = Chart(owners, seams)
        wave = {chart.word({o: (FINE[home[o]][0] if o in partner else fine[o]) for o in owners}): F(1)}
        for p in pairs:
            wave = chart.repair(wave, p)                 # the registered strict write of each birth
            require(len(wave) % 4 == 0, "expected a strict write")
        return chart, wave

    # control: the registered weight on the vacancy and double standard of each birth (work_probe.panel, L221-229)
    for a, b in births:
        vac, dbl = (a, b) if home[a] == 0 else (b, a)
        energy = wp.instrument(history, (vac, dbl), rank[(a, b)])
        require((wp.before(history, vac, rank[(a, b)]), wp.before(history, dbl, rank[(a, b)])) == (0, 2), "standard")
        trials = {m: wp.trial((0, 2), ("repair",), energy, m) for m in ("site", "bond")}
        disconnected = {m: wp.trial((0, 2), (), energy, m) for m in ("site", "bond")}
        out["standard"].append({"vacancy_double": [vac, dbl], "service_rank": rank[(a, b)],
                                "weight_half_units": {m: t["weight_half_units"] for m, t in trials.items()},
                                "net_gap_units": {m: t["net_gap_units"] for m, t in trials.items()},
                                "no_stroke_net_gap_units": {m: t["net_gap_units"] for m, t in disconnected.items()}})
        require(trials["site"]["net_gap_units"] == 1 and disconnected["site"]["net_gap_units"] == 0,
                "the registered weight does not read its standard")

    # the same standard on the declared bond generator: every enrolled bond that touches the pair, the pair unformed
    # (home vacancy and double, blank collar) against the pair formed, every other owner settled
    for row, pair in zip(out["standard"], births):
        a, b = pair
        total = {"unformed": F(0), "formed": F(0)}
        for bond in sorted({bd for bd in bonds if set(bd) & {a, b}}):
            owners = sorted({a, b, *bond} | {partner[o] for o in bond if o in partner})
            pairs = sorted({tuple(sorted((o, partner[o]))) for o in owners if o in partner})
            free = [o for o in owners if o not in partner]
            for fine in product(*(FINE[settled[o]] for o in free)):
                share = F(1, int(np.prod([len(FINE[settled[o]]) for o in free])) if free else 1)
                for name, formed_pairs in (("unformed", [p for p in pairs if p != pair]), ("formed", pairs)):
                    chart, wave = prepared(owners, sorted(set(pairs) | {bond}), formed_pairs, dict(zip(free, fine)))
                    mix = [(F(1), wave)]
                    total[name] += share * (KAPPA * chart.contrast(mix, bond) + chart.odd(mix, bond))
        row["declared_generator_released_by_the_standard_exchange_units"] = show(total["unformed"] - total["formed"])

    for pair in births:
        a, b = pair
        for m in pair:
            for c in peers[m]:
                if c in pair:
                    continue
                seam = tuple(sorted((m, c)))
                touching = sorted({bd for bd in bonds if set(bd) & {a, b, c}})
                energy = wp.instrument(history, (m, c))
                weights = {}
                for model in ("site", "bond"):
                    r1, w1 = wp.step((settled[m], settled[c]), wp.INITIAL_WEIGHT, "swap", energy, model)
                    r2, w2 = wp.step(r1, w1, "swap", energy, model)
                    require((r2, w2) == ((settled[m], settled[c]), wp.INITIAL_WEIGHT), "the stroke is no involution")
                    weights[model] = w1 - wp.INITIAL_WEIGHT
                # every enrolled bond touching a, b or c, on its own small cluster
                per_arm = {}
                sharp_equal = weight_equal = restores = True
                budget_change = None
                for bond in touching:
                    owners = sorted({a, b, c, *bond} | {partner[o] for o in (c, *bond) if o in partner})
                    pairs = sorted({tuple(sorted((o, partner[o]))) for o in owners if o in partner})
                    seams = sorted(set(pairs) | {seam, bond})
                    free = [o for o in owners if o not in partner]
                    arms = {}
                    for fine in product(*(FINE[settled[o]] for o in free)):
                        share = F(1, int(np.prod([len(FINE[settled[o]]) for o in free])) if free else 1)
                        chart, wave = prepared(owners, seams, pairs, dict(zip(free, fine)))
                        for name, mix in arms_of(chart, wave, pair).items():
                            arms.setdefault(name, []).extend((share * w, v) for w, v in mix)
                    for name, mix in arms.items():
                        require(norm(mix) == 1, "unnormalised arm")
                        after = [(w, chart.exchange(v, seam)) for w, v in mix]
                        back = [(w, chart.exchange(v, seam)) for w, v in after]
                        restores &= all(x[1] == y[1] for x, y in zip(back, mix))
                        entry = per_arm.setdefault(name, {"before": {}, "after": {}, "laws": {}})
                        entry["before"][bond] = (chart.contrast(mix, bond), chart.odd(mix, bond))
                        entry["after"][bond] = (chart.contrast(after, bond), chart.odd(after, bond))
                        if bond == pair:
                            entry["laws"] = (chart.sharp_law(mix), chart.sharp_law(after))
                            entry["loads"] = (chart.load_words(mix), chart.load_words(after))
                            b0, b1 = chart.field_budget(mix), chart.field_budget(after)
                            entry["budget"] = (b0, b1)
                ref = per_arm["I"]
                for name, entry in per_arm.items():
                    sharp_equal &= entry["laws"] == ref["laws"]
                    weight_equal &= entry["loads"] == ref["loads"] and len(entry["loads"][0]) == 1
                    require(entry["budget"] == ref["budget"], "the field budget law differs between arms")
                mean = lambda law: sum(k * v for k, v in law.items())   # noqa: E731
                budget_change = mean(ref["budget"][1]) - mean(ref["budget"][0])
                gen = {name: {when: sum(KAPPA * cz + od for cz, od in entry[when].values()) for when in ("before", "after")}
                       for name, entry in per_arm.items()}
                change = {name: g["after"] - g["before"] for name, g in gen.items()}
                fa, fb = f"F, reversal on {a}", f"F, reversal on {b}"
                require(change[fa] == change[fb], "the two reversed arms differ")
                other = {name: [bd for bd in touching if bd != pair and
                                (entry["before"][bd] != ref["before"][bd] or entry["after"][bd] != ref["after"][bd])]
                         for name, entry in per_arm.items()}
                require(not any(other.values()), "another bond reads the arm")
                case = {"pair": list(pair), "member": m, "neighbour": c, "neighbour_settled_load": settled[c],
                        "neighbour_in_a_pair": c in partner, "bonds_read": len(touching),
                        "pair_seam_odd_before": {k: show(v["before"][pair][1]) for k, v in per_arm.items()},
                        "pair_seam_odd_after": {k: show(v["after"][pair][1]) for k, v in per_arm.items()},
                        "registered_weight_change_half_units": weights,
                        "field_budget_mean_change_bench_units": show(budget_change),
                        "declared_generator_change_on_touching_bonds": {k: show(v) for k, v in change.items()},
                        "declared_generator_change_I_minus_F": show(change["I"] - change[fa]),
                        "every_sharp_record_law_equal_in_all_arms": bool(sharp_equal),
                        "load_word_sharp_and_equal_in_all_arms": bool(weight_equal),
                        "inverse_restores": bool(restores)}
                out["cases"].append(case)
                tally["cases"] += 1
                tally["sharp_law_equal_in_all_arms"] += sharp_equal
                tally["load_word_sharp_and_equal_in_all_arms"] += weight_equal
                tally["inverse_restores_wave_and_weight"] += restores
                tally["pair_seam_odd_before_I_F"].add((case["pair_seam_odd_before"]["I"], case["pair_seam_odd_before"][fa]))
                tally["pair_seam_odd_after"].add((case["pair_seam_odd_after"]["I"], case["pair_seam_odd_after"][fa]))
                tally["declared_generator_change_I_minus_F"].add(case["declared_generator_change_I_minus_F"])
                tally["weight_site_half_units"].add(weights["site"])
                tally["weight_bond_half_units"].add(weights["bond"])
                tally["field_budget_mean_change"].add(case["field_budget_mean_change_bench_units"])
                tally["declared_generator_change_arm_I"].append(change["I"])
    changes = tally.pop("declared_generator_change_arm_I")
    out["tally"] = {k: (sorted(map(list, v)) if v and isinstance(next(iter(v)), tuple) else sorted(v)) if isinstance(v, set) else v
                    for k, v in tally.items()}
    out["tally"]["declared_generator_change_arm_I_least_and_greatest"] = [show(min(changes)), show(max(changes))]
    return out


# ------------------------------------------------------------------ B. every short sequence on the declared chart
def part_b():
    chart = Chart((0, 1, 2), ((0, 1), (0, 2), (1, 2)), faces=((0, 1, 2),))
    pair = (0, 1)
    ops = [("exchange", s) for s in chart.seams] + [("repair", s) for s in chart.seams] + [("step", False), ("step", True)]

    def history_for(loads):
        def history(o):
            others = [x for x in chart.owners if x != o]
            return loads[o], loads[o], [(i + 1, x, loads[o], loads[x], 0) for i, x in enumerate(others)]
        return history

    def apply(op, wave):
        kind, arg = op
        if kind == "exchange":
            return chart.exchange(wave, arg)
        if kind == "repair":
            return chart.repair(wave, arg)
        return chart.step(wave, inverse=arg)

    stats = {"sequences": 0, "nodes_with_equal_sharp_law_in_all_arms": 0, "nodes_with_equal_registered_weight": 0,
             "nodes_with_conserved_face_storage_law_under_steps": 0, "step_nodes": 0,
             "pair_seam_odd_I_and_F": {}, "declared_generator_I_minus_F": {}, "registered_weight_site_half_units": set(),
             "registered_weight_bond_half_units": set(), "nodes_where_the_pair_seam_reads_the_arm": 0,
             "seam_whose_joint_reading_tells_the_arms_apart": {}}
    single = {}

    def visit(arm_waves, weights, depth, trace):
        for op in ops:
            new = {name: [(w, apply(op, v)) for w, v in mix] for name, mix in arm_waves.items()}
            neww = dict(weights)
            if op[0] == "exchange":
                x, y = op[1]
                for name, mix in arm_waves.items():
                    words = chart.load_words(mix)
                    require(len(words) == 1, "the load word is not sharp")
                    loads = dict(zip(chart.owners, next(iter(words))))
                    energy = wp.instrument(history_for(loads), (x, y))
                    for model in ("site", "bond"):
                        _, neww[(name, model)] = wp.step((loads[x], loads[y]), weights[(name, model)], "swap", energy, model)
            stats["sequences"] += 1
            laws = {name: chart.sharp_law(mix) for name, mix in new.items()}
            stats["nodes_with_equal_sharp_law_in_all_arms"] += all(v == laws["I"] for v in laws.values())
            stats["nodes_with_equal_registered_weight"] += all(
                neww[(name, model)] == neww[("I", model)] for name in new for model in ("site", "bond"))
            stats["registered_weight_site_half_units"].add(neww[("I", "site")] - wp.INITIAL_WEIGHT)
            stats["registered_weight_bond_half_units"].add(neww[("I", "bond")] - wp.INITIAL_WEIGHT)
            if op[0] == "step":
                stats["step_nodes"] += 1
                stats["nodes_with_conserved_face_storage_law_under_steps"] += all(
                    chart.storage_law(new[name]) == chart.storage_law(arm_waves[name]) for name in new)
            oi, of = chart.odd(new["I"], pair), chart.odd(new["F, reversal on 0"], pair)
            require(of == chart.odd(new["F, reversal on 1"], pair), "the two reversed arms differ")
            key = f"{show(oi)}, {show(of)}"
            stats["pair_seam_odd_I_and_F"][key] = stats["pair_seam_odd_I_and_F"].get(key, 0) + 1
            stats["nodes_where_the_pair_seam_reads_the_arm"] += oi != of
            readers = [f"{s[0]}-{s[1]}" for s in chart.seams
                       if chart.odd(new["I"], s) != chart.odd(new["F, reversal on 0"], s)]
            require(len(readers) <= 1, "two seams read the arm")
            where = readers[0] if readers else "no seam"
            stats["seam_whose_joint_reading_tells_the_arms_apart"][where] = \
                stats["seam_whose_joint_reading_tells_the_arms_apart"].get(where, 0) + 1
            gen = {name: sum(KAPPA * chart.contrast(mix, s) + chart.odd(mix, s) for s in chart.seams)
                   for name, mix in new.items()}
            d = show(gen["I"] - gen["F, reversal on 0"])
            stats["declared_generator_I_minus_F"][d] = stats["declared_generator_I_minus_F"].get(d, 0) + 1
            if depth == 1 and trace is not None:
                trace[f"{op[0]} {op[1]}"] = {
                    "pair_seam_odd": {name: show(chart.odd(mix, pair)) for name, mix in new.items()},
                    "registered_weight_change_half_units": {m: neww[("I", m)] - wp.INITIAL_WEIGHT for m in ("site", "bond")},
                    "field_budget_law": law_str(chart.field_budget(new["I"])),
                    "face_storage_law": law_str(chart.storage_law(new["I"])),
                    "declared_generator_three_bonds": {name: show(gen[name]) for name in new}}
            if depth < LMAX:
                visit(new, neww, depth + 1, None)

    for third in range(7):
        for left, right in ((DOUBLE, VACANT), (VACANT, DOUBLE)):
            wave = chart.repair({chart.word({0: left, 1: right, 2: third}): F(1)}, pair)
            require(len(wave) == 4, "expected the four-term strict write")
            arms = arms_of(chart, wave, pair)
            weights = {(name, model): wp.INITIAL_WEIGHT for name in arms for model in ("site", "bond")}
            trace = {} if (third, left) in ((VACANT, DOUBLE), (WEAK_UP, DOUBLE)) else None
            if trace is not None:
                gen0 = {name: sum(KAPPA * chart.contrast(mix, s) + chart.odd(mix, s) for s in chart.seams)
                        for name, mix in arms.items()}
                trace["before"] = {"pair_seam_odd": {name: show(chart.odd(mix, pair)) for name, mix in arms.items()},
                                   "field_budget_law": law_str(chart.field_budget(arms["I"])),
                                   "face_storage_law": law_str(chart.storage_law(arms["I"])),
                                   "declared_generator_three_bonds": {name: show(v) for name, v in gen0.items()}}
                single[f"third stock {third}, double at owner 0"] = trace
            visit(arms, weights, 1, trace)
    stats["registered_weight_site_half_units"] = sorted(stats["registered_weight_site_half_units"])
    stats["registered_weight_bond_half_units"] = sorted(stats["registered_weight_bond_half_units"])
    return {"chart": {"owners": [0, 1, 2], "seams": [list(s) for s in chart.seams], "faces": [[0, 1, 2]],
                      "step": str(H_STEP)}, "operations": [f"{k} {a}" for k, a in ops], "longest_sequence": LMAX,
            "third_stocks": list(range(7)), "orientations": 2, "census": stats, "single_operations": single}


# ------------------------------------------------------------------ C. registered signed port pulses on one member
def part_c():
    K, Z = js.FIELD, js.Z
    r3, r5 = Z ** 5 + Z ** -5, js.ROOT
    require(r3 * r3 == K(3) and r5 * r5 == K(5), "radicals")

    def conj(e):
        c = e.to_list()
        return sum((K(x) * Z ** ((60 - (len(c) - 1 - i)) % 60) for i, x in enumerate(c)), K.zero)

    generators, _ = js.turns()
    idx = {WEAK_UP: 3, WEAK_DOWN: 4}
    closed = {"0": K(0), "(2 - sqrt 3)(5 - sqrt 5)/40": (2 - r3) * (5 - r5) / 40,
              "(2 - sqrt 3)(5 + sqrt 5)/40": (2 - r3) * (5 + r5) / 40}
    floats = {"0": 0.0, "(2 - sqrt 3)(5 - sqrt 5)/40": float((2 - sp.sqrt(3)) * (5 - sp.sqrt(5)) / 40),
              "(2 - sqrt 3)(5 + sqrt 5)/40": float((2 - sp.sqrt(3)) * (5 + sp.sqrt(5)) / 40)}
    rows, values_i, values_f, equal_laws = [], set(), {}, 0
    for left, right in ((DOUBLE, VACANT), (VACANT, DOUBLE)):
        terms = [(t.left, t.right, t.flux, int(2 * t.amplitude)) for t in repair_terms(left, right, 0) if t.collar[0] == 0]
        for member in (0, 1):
            for p in range(12):
                for sign, exponent in (("+", 5), ("-", -5)):
                    U = js.pulse(generators[p], exponent).to_list()
                    require(all(U[i][j] == K.zero and U[j][i] == K.zero for i in range(3) for j in (3, 4)),
                            "the pulse mixes the colour and the weak block")
                    got, laws = {}, {}
                    for arm, flip in (("I", False), ("F", True)):
                        wave = {}
                        for x, y, f, amp in terms:
                            if flip and x == WEAK_DOWN:          # known sign reversal on the lower address
                                amp = -amp
                            old = (x, y)[member]
                            out_ = swap_term(x, y, f)             # registered exchange over the forming seam
                            for new in (WEAK_UP, WEAK_DOWN):
                                # pulse at the receiver on the stock that arrived, then the registered exchange back
                                held = (out_.left, new) if member == 0 else (new, out_.right)
                                back = swap_term(held[0], held[1], out_.flux)
                                key = (back.left, back.right, back.flux)
                                # the member's stock has turned and the seam keeps the charge change
                                # (coupled/ELECTRIC_READERS.md, "the booked gateway retains the change")
                                gain = Q[new] - Q[old]
                                require(key == ((new, y, f + gain) if member == 0 else (x, new, f - gain)),
                                        "the routed pulse does not keep the charge change on the seam")
                                wave[key] = wave.get(key, K.zero) + K(amp) * U[idx[new]][idx[old]]
                        total = sum((v * conj(v) for v in wave.values()), K.zero)
                        require(total == K(2), "the routed pulse is no isometry")
                        overlap = K.zero
                        for (x, y, f), v in wave.items():
                            t = swap_term(x, y, f)
                            overlap += conj(wave.get((t.left, t.right, t.flux), K.zero)) * v
                        got[arm] = (K(1) - overlap / 2) / 2
                        laws[arm] = {k: v * conj(v) for k, v in wave.items() if v != K.zero}
                    require(got["I"] == (2 + r3) / 4, "formed pair after a pulse")
                    require(laws["I"] == laws["F"], "a sharp record reads the arm after a pulse")
                    equal_laws += 1
                    name = next(k for k, v in closed.items() if v == got["F"])
                    values_i.add("(2 + sqrt 3)/4")
                    values_f[name] = values_f.get(name, 0) + 1
                    rows.append([left == DOUBLE, member, p, sign, name])
    return {"pulses": 24, "members": 2, "orientations": 2, "route": "exchange over the forming seam, pulse at the receiver, exchange back",
            "cases": len(rows), "cases_with_every_sharp_record_law_equal_in_both_arms": equal_laws,
            "pair_seam_odd_before_I_F": ["1", "0"], "pair_seam_odd_after_formed": sorted(values_i),
            "pair_seam_odd_after_formed_float": float((2 + sp.sqrt(3)) / 4),
            "pair_seam_odd_after_reversed_counts": values_f, "pair_seam_odd_after_reversed_floats": floats,
            "store_coupled_by_the_pulse": "none in the registered kernel; the hand's booked exposure is the same in both arms",
            "closed_form": "formed |tr U|^2/4, reversed |tr(sigma_z U)|^2/4 on the weak block U of the pulse"}


# ------------------------------------------------------------------ D. the strict-write adjoint and its gap weight
def part_d():
    exchange, written, blank = transducer()                 # registered: 9 x 9, link absent from its basis
    weak = (WEAK_UP, WEAK_DOWN)
    out = {}
    chart = Chart((0, 1), ((0, 1),))
    pair = (0, 1)
    b0 = chart.word({0: VACANT, 1: DOUBLE})                 # the registered orientation: candidate vacancy, reservoir double
    w = chart.repair({b0: F(1)}, pair)
    arms = arms_of(chart, w, pair)

    # link unread: the registered matrix on every sharp flux sector (the reading of area_and_stress)
    unread = {}
    for name, mix in arms.items():
        p = sp.Integer(0)
        for share, wave in mix:
            for flux in {k[1][0] for k in wave}:
                vec = sp.zeros(9, 1)
                for (st, fl, mg, co), amp in wave.items():
                    if fl[0] == flux:
                        vec[1 + 4 * co[0][0] + 2 * weak.index(st[0]) + weak.index(st[1])] += sp.Rational(amp.numerator, amp.denominator)
                p += sp.Rational(share.numerator, share.denominator) * (blank.H * exchange * vec)[0] ** 2
        unread[name] = str(p)
    out["gap_spent_link_unread_registered_transducer"] = unread

    # link coherent: transposition of the blank word and the registered electric write image (declared lift)
    coherent = {}
    for name, mix in arms.items():
        coherent[name] = show(sum(share * sum(w.get(k, 0) * amp for k, amp in wave.items()) ** 2 for share, wave in mix))
    out["gap_spent_link_coherent_lift"] = coherent
    # the lift with the flux label dropped is the registered matrix
    vec = sp.zeros(9, 1)
    for (st, fl, mg, co), amp in w.items():
        vec[1 + 4 * co[0][0] + 2 * weak.index(st[0]) + weak.index(st[1])] += sp.Rational(amp.numerator, amp.denominator)
    lifted = sp.eye(9) - (blank - vec) * (blank - vec).H
    require(vec == written and lifted == exchange, "the lift differs from the registered transducer")
    out["lift_with_flux_label_dropped_equals_registered_matrix"] = True
    # orthogonal collar control of the registered record: opposite coin phase
    anti = {k: (v if k[3][0][0] == 0 else -v) for k, v in w.items()}
    out["gap_spent_orthogonal_collar_control"] = show(sum(w.get(k, 0) * amp for k, amp in anti.items()) ** 2)

    # operator balances on the closure of the support, weight on two levels (empty, full)
    sb0 = chart.exchanged(b0, pair)
    flipped = {(k[0], k[1], k[2], ((k[3][0][0], -k[3][0][1]),)): v for k, v in w.items()}   # collar contrast reversed
    basis = [b0, sb0] + sorted(w, key=str) + sorted(flipped, key=str)
    index = {k: i for i, k in enumerate(basis)}
    n = len(basis)
    S = sp.zeros(n)
    for k in basis:
        S[index[chart.exchanged(k, pair)], index[k]] = 1
    require(S * S == sp.eye(n), "the registered exchange does not close on the basis")
    loads = [tuple(LOADS[s] for s in k[0]) for k in basis]
    contrast = sp.diag(*[(x - y) ** 2 for x, y in loads])
    site = sp.diag(*[(x - 1) ** 2 + (y - 1) ** 2 for x, y in loads])                 # half-units, as work_probe
    blankform = (sp.eye(n) - S) / 2 + KAPPA * contrast                               # declared bond generator
    R = sp.zeros(n)                                                                  # written reversal R'
    for k in basis:
        if k[3][0] is None:
            R[index[k], index[k]] = 1
        else:
            R[index[(k[0], k[1], k[2], ((k[3][0][0], -k[3][0][1]),))], index[k]] = 1
    collar_sq = sp.diag(*[0 if k[3][0] is None else k[3][0][1] ** 2 for k in basis])
    is_blank = sp.diag(*[1 if k[3][0] is None else 0 for k in basis])
    writtenform = is_blank * blankform * is_blank + (sp.eye(n) - is_blank) * ((sp.eye(n) - R) / 2 + KAPPA * collar_sq) * (sp.eye(n) - is_blank)
    col = lambda wave: sp.Matrix([sp.Rational(wave.get(k, 0).numerator, wave.get(k, 0).denominator) if k in wave else 0 for k in basis])  # noqa: E731
    vb, vw = col({b0: F(1)}), col(w)
    vf = col(z_on(w, chart, 0))
    require((S * vw == -vw) and (S * vf == vf), "the written pair and its reversal are not exchange eigenvectors")
    # the prototype's identity W* G_w W = H on the blank words, with flux included
    wsb = col(chart.repair({sb0: F(1)}, pair))
    Wm = sp.Matrix.hstack(vw, wsb)
    Bm = sp.Matrix.hstack(vb, col({sb0: F(1)}))
    Gw = (sp.eye(n) - R) / 2 + KAPPA * collar_sq
    require(Wm.T * Gw * Wm == Bm.T * blankform * Bm, "written generator is not the conjugate of the blank form")
    e0, e1 = sp.Matrix([1, 0]), sp.Matrix([0, 1])
    x, y = sp.kronecker_product(vb, e0), sp.kronecker_product(vw, e1)
    T = sp.eye(2 * n) - (x - y) * (x - y).T
    require(T * T == sp.eye(2 * n) and T * x == y, "the transposition is no involution")
    g = sp.Symbol("g", real=True)
    full = sp.diag(0, 1)

    xp, yp = sp.kronecker_product(vw, e0), sp.kronecker_product(vf, e1)        # planted: |I, rung 0> <-> |F, rung 1>
    Tp = sp.eye(2 * n) - (xp - yp) * (xp - yp).T
    require(Tp * Tp == sp.eye(2 * n) and Tp * xp == yp, "the planted transposition is no involution")

    def planted_balance(material, name):
        total = sp.kronecker_product(material, sp.eye(2)) + g * sp.kronecker_product(sp.eye(n), full)
        residual = (Tp * total * Tp - total).applyfunc(sp.expand)
        nonzero = [e for e in residual if e != 0]
        return {"assignment": name, "rung_spacing_at_which_the_operator_identity_holds":
                str(sp.solve(nonzero, [g], dict=True)) if nonzero else "every g"}

    def balance(material, name, unit):
        total = sp.kronecker_product(material, sp.eye(2)) + g * sp.kronecker_product(sp.eye(n), full)
        residual = (T * total * T - total).applyfunc(sp.expand)
        solutions = sp.solve([e for e in residual if e != 0], [g], dict=True) if any(e != 0 for e in residual) else "every g"
        mean_blank = (x.T * total * x)[0]
        mean_written = sp.expand((y.T * total * y)[0])
        mean_gap = sp.solve(sp.Eq(mean_blank, mean_written), g)
        spread = sp.Matrix([(vb.T * material * material * vb)[0] - (vb.T * material * vb)[0] ** 2,
                            (vw.T * material * material * vw)[0] - (vw.T * material * vw)[0] ** 2])
        return {"assignment": name, "unit": unit,
                "mean_on_blank_vacancy_double": str((vb.T * material * vb)[0]),
                "mean_on_formed_I": str((vw.T * material * vw)[0]), "mean_on_reversed_F": str((vf.T * material * vf)[0]),
                "variance_on_blank_and_on_formed": [str(v) for v in spread],
                "gap_at_which_the_operator_identity_holds": str(solutions) if solutions != "every g" else solutions,
                "gap_at_which_the_means_balance": [str(v) for v in mean_gap]}

    out["balance_of_the_transposition"] = [
        balance(site, "work meter, site assignment sum (q - 1)^2", "half-units of the gap"),
        balance(blankform, "declared bond generator (I - S)/2 + 8 (n_a - n_b)^2", "exchange units"),
        balance(writtenform, "written form of the declared bond generator, (I - R')/2 + 8 D^2 on a written collar "
                             "(model/experiments/joined_seam/README.md L23-27)", "exchange units")]
    out["balance_of_the_planted_transposition"] = [
        planted_balance(site, "work meter, site assignment"), planted_balance(blankform, "declared bond generator"),
        planted_balance(writtenform, "written form of the declared bond generator")]
    out["blank_vacancy_double_exchange_parity_components"] = {
        "odd_probability": str((vb.T * (sp.eye(n) - S) / 2 * vb)[0]),
        "declared_generator_eigenvalues_on_the_vacancy_double_sector": sorted(
            {str(v) for v in (Bm.T * blankform * Bm).eigenvals()})}
    # the registered weight strokes on the load records (work_probe.step): both directions
    def site_energy(loads_, model):
        return sum((q - 1) ** 2 for q in loads_)
    fwd = wp.trial((0, 2), ["repair"], site_energy, "site", initial=0)
    rev = wp.trial((1, 1), ["repair"], site_energy, "site")
    out["registered_weight_on_load_records"] = {
        "vacancy_double_to_two_singles_weight_half_units": fwd["weight_half_units"],
        "two_singles_to_vacancy_double_weight_half_units": rev["weight_half_units"],
        "note": "work_probe.step reads loads only: the reverse stroke takes any two singles, formed or reversed"}
    return out


# ------------------------------------------------------------------ E. planted control and F. changed law
def part_e_f():
    chart = Chart((0, 1), ((0, 1),))
    pair = (0, 1)
    out = {}
    for label, (left, right) in (("double at owner 0", (DOUBLE, VACANT)), ("double at owner 1", (VACANT, DOUBLE))):
        w = chart.repair({chart.word({0: left, 1: right}): F(1)}, pair)
        wf = z_on(w, chart, 0)
        arms = arms_of(chart, w, pair)
        # planted: transposition |I, rung 0> <-> |F, rung 1>, identity on the complement (same kind as the registered
        # transducer); the store's rung spacing is one exchange unit
        def planted(mix, rung):
            gained = F(0)
            parity = F(0)
            for share, wave in mix:
                ci = sum(w.get(k, 0) * v for k, v in wave.items())       # component on the formed pair
                cf = sum(wf.get(k, 0) * v for k, v in wave.items())      # component on the reversed pair
                rest = 1 - ci * ci - cf * cf
                require(rest == 0, "the arm leaves the span of the two pairs")
                if rung == 0:      # I -> (F, 1); F stays
                    gained += share * ci * ci
                    parity += share * 0
                else:              # F -> (I, 0); I stays
                    gained -= share * cf * cf
                    parity += share * 1
            return gained, parity
        rows = {}
        for name, mix in arms.items():
            up, _ = planted(mix, 0)
            down, _ = planted(mix, 1)
            rows[name] = {"store_on_rung_0_gains_exchange_units": show(up),
                          "store_on_rung_1_gains_exchange_units": show(down),
                          "pair_seam_odd_before": show(chart.odd(mix, pair)),
                          "pair_seam_odd_after_from_rung_0": show(chart.odd(mix, pair) - up),
                          "pair_seam_odd_after_from_rung_1": show(chart.odd(mix, pair) - down),
                          "controller_work_if_the_site_assignment_is_the_energy": show(up)}
        out[label] = {"planted_two_rung_store": rows,
                      "planted_two_rung_store_read_by": "projection onto the formed and the reversed pair; "
                                                        "independent_check.py reads the rung as a sharp record",
                      "changed_law_exchange_without_flux_transport_pair_seam_odd":
                          {name: show(chart.odd(mix, pair, dressed=False)) for name, mix in arms.items()},
                      "known_sign_reversal_as_a_process": {
                          "pair_seam_odd": {
                              "I to F": [show(chart.odd([(F(1), w)], pair)), show(chart.odd([(F(1), z_on(w, chart, 0))], pair))],
                              "F to I": [show(chart.odd([(F(1), wf)], pair)), show(chart.odd([(F(1), z_on(wf, chart, 0))], pair))]},
                          "every_sharp_record_law_unchanged": chart.sharp_law([(F(1), w)]) == chart.sharp_law([(F(1), wf)]),
                          "store_of_the_census_coupled": "none",
                          "booked_controller_work_exchange_units": {
                              "site and bond assignment": ["0", "0"], "declared bond generator": ["-1", "1"],
                              "written form of the declared bond generator": ["0", "0"]}}}
    return out


# ------------------------------------------------------------------ G. the face step on the registered Level 1 births
def part_g():
    """The declared Level 1 chart of the premise record seam_field_on_matter (every closed route of five or six
    enrolled gateways is a face). One registered face step on the sharp word of every term, and its inverse."""
    folder = LAW / "openwave/premises/seam_field_on_matter"
    sys.path.insert(0, str(folder))
    import level1_chart                                    # noqa: E402  (asserts the archive and manifest digests)
    level1 = level1_chart.load()
    n, bonds, births, home, settled, partner, run = first.sphere(1)
    rows = []
    for pair in births:
        faces = [f for f in level1["faces"] if any(tuple(sorted(e)) == pair for e in zip(f, f[1:] + f[:1]))]
        owners = sorted({*pair} | {o for f in faces for o in f})
        seams = sorted({pair} | {tuple(sorted(e)) for f in faces for e in zip(f, f[1:] + f[:1])})
        chart = Chart(owners, seams, faces=faces)
        start = {o: FINE[home[o]][0] if o in pair else FINE[settled[o]][0] for o in owners}
        wave = chart.repair({chart.word(start): F(1)}, pair)
        require(len(wave) == 4, "expected the registered strict write")
        arms = arms_of(chart, wave, pair)
        after = {name: [(w, chart.step(v)) for w, v in mix] for name, mix in arms.items()}
        back = {name: [(w, chart.step(v, inverse=True)) for w, v in mix] for name, mix in after.items()}
        require(all(back[name][i][1] == arms[name][i][1] for name in arms for i in range(len(arms[name]))), "inverse step")
        require(all(chart.sharp_law(after[name]) == chart.sharp_law(after["I"]) for name in after), "sharp law after a step")
        require(all(chart.storage_law(after[name]) == chart.storage_law(arms["I"]) for name in after), "face storage")
        rows.append({"pair": list(pair), "declared_faces_through_the_seam": [list(f) for f in faces],
                     "pair_seam_odd_before": {k: show(chart.odd(v, pair)) for k, v in arms.items()},
                     "pair_seam_odd_after_one_step": {k: show(chart.odd(v, pair)) for k, v in after.items()},
                     "face_storage_law_before_and_after_in_every_arm": law_str(chart.storage_law(after["I"])),
                     "inverse_step_restores": True})
    return {"chart": "declaration of the premise record seam_field_on_matter: every closed route of five or six "
                     "enrolled gateways of Level 1 is a face",
            "faces_in_the_chart": len(level1["faces"]), "births": rows}


CASE_COLUMNS = ["pair", "member", "neighbour", "neighbour_settled_load", "neighbour_in_a_pair", "bonds_read",
                "pair_seam_odd_before", "pair_seam_odd_after", "registered_weight_change_half_units",
                "field_budget_mean_change_bench_units", "declared_generator_change_on_touching_bonds",
                "declared_generator_change_I_minus_F", "every_sharp_record_law_equal_in_all_arms",
                "load_word_sharp_and_equal_in_all_arms", "inverse_restores"]
STANDARD_COLUMNS = ["vacancy_double", "service_rank", "weight_half_units", "net_gap_units", "no_stroke_net_gap_units",
                    "declared_generator_released_by_the_standard_exchange_units"]
PER_ARM = ("pair_seam_odd_before", "pair_seam_odd_after", "declared_generator_change_on_touching_bonds")
SITE_BOND = ("registered_weight_change_half_units", "weight_half_units", "net_gap_units", "no_stroke_net_gap_units")
WIDTH, ROW, SHORT = 150, 400, 40


def row_of(record, columns):
    """One record as a list in column order. A reading per arm becomes a list in the order of ARMS, a reading per
    assignment of the work meter a list in the order site, bond."""
    out = []
    for name in columns:
        value = record[name]
        if name in PER_ARM:
            a, b = record["pair"]
            names = ["I", f"F, reversal on {a}", f"F, reversal on {b}", f"D, on {a}"]
            require(a < b and list(value) == names, "unexpected arms in a case")
            value = [value[k] for k in names]
        elif name in SITE_BOND:
            require(list(value) == ["site", "bond"], "unexpected assignments in a row")
            value = [value["site"], value["bond"]]
        out.append(value)
    return out


def layout(value, depth=0):
    """Compact JSON. A value of at most WIDTH characters stays on one line, an object opens one key per line,
    plain values and items of at most SHORT characters share a line, and a row of a table has its own line."""
    text = json.dumps(value)
    if len(text) <= WIDTH or not isinstance(value, (dict, list)):
        return text
    pad, close = " " * (depth + 1), " " * depth
    if isinstance(value, dict):
        body = [f"{json.dumps(key)}: {layout(item, depth + 1)}" for key, item in value.items()]
        return "{\n" + ",\n".join(pad + part for part in body) + "\n" + close + "}"
    items = [json.dumps(item) for item in value]
    if all(not isinstance(item, (dict, list)) or len(one) <= SHORT for item, one in zip(value, items)):
        body, line = [], ""
        for item in items:
            if line and len(line) + len(item) + 2 > WIDTH:
                body.append(line)
                line = ""
            line += (", " if line else "") + item
        body.append(line)
    elif all(len(item) <= ROW for item in items):
        body = items
    else:
        body = [layout(item, depth + 1) for item in value]
    return "[\n" + ",\n".join(pad + part for part in body) + "\n" + close + "]"


def main():
    cli = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    cli.add_argument("--collider", default=str(RER.parent / "large-defect-collider"),
                     help="checkout of the Large Defect Collider (default: large-defect-collider beside the RER checkout)")
    collider = Path(cli.parse_args().collider)
    started = time.time()
    require(json.loads((LAW / "runs/manifest.json").read_text())["release"] == RELEASE, "another release")
    result = {"release": RELEASE, "seed": SEED, "generated_by": "pay_census.py",
              "declared_chart_seed": "none: part B to F use a declared chart and no drawn number",
              "inputs_sha256": {name: sha(RER / name) for name in INPUTS},
              "collider_inputs_sha256": {name: sha(collider / name) for name in COLLIDER_INPUTS},
              "census_citations_checked": checked_sources(collider),
              "units": "weight in half-units of the vacancy and double gap; declared bond generator in exchange units "
                       "(odd exchange 1, squared load contrast 8); field budget in bench units sum(E^2)/18",
              "arms": ARMS,
              "tables": "rows list the values of their columns in order; a reading per arm is a list in the order of "
                        "arms, a reading per assignment of the work meter a list in the order site, bond",
              "A_registered_spheres": [part_a(1), part_a(2)]}
    print(f"census: {len(result['census_citations_checked'])} cited lines hold their text", flush=True)
    for part in result["A_registered_spheres"]:
        t = part["tally"]
        print(f"A level {part['level']}: {len(part['births'])} births, {t['cases']} outside exchanges; sharp law equal "
              f"{t['sharp_law_equal_in_all_arms']}, load word sharp and equal {t['load_word_sharp_and_equal_in_all_arms']}, "
              f"inverse restores {t['inverse_restores_wave_and_weight']}; pair seam odd (I, F) before "
              f"{t['pair_seam_odd_before_I_F']} after {t['pair_seam_odd_after']}; declared generator change I minus F "
              f"{t['declared_generator_change_I_minus_F']}; weight site {t['weight_site_half_units']} bond "
              f"{t['weight_bond_half_units']}; standard gaps {sorted({(s['net_gap_units']['site'], s['net_gap_units']['bond']) for s in part['standard']})}; "
              f"standard on the declared generator {sorted({s['declared_generator_released_by_the_standard_exchange_units'] for s in part['standard']})}; "
              f"declared generator change in arm I from {t['declared_generator_change_arm_I_least_and_greatest']}", flush=True)
    result["B_declared_chart_sequences"] = part_b()
    c = result["B_declared_chart_sequences"]["census"]
    print(f"B: {c['sequences']} sequences; equal sharp law {c['nodes_with_equal_sharp_law_in_all_arms']}; equal "
          f"weight {c['nodes_with_equal_registered_weight']}; storage conserved on steps "
          f"{c['nodes_with_conserved_face_storage_law_under_steps']} of {c['step_nodes']}; pair seam odd (I, F): "
          f"{c['pair_seam_odd_I_and_F']}; declared generator I minus F: {c['declared_generator_I_minus_F']}; seam whose "
          f"joint reading tells the arms apart: {c['seam_whose_joint_reading_tells_the_arms_apart']}", flush=True)
    result["C_port_pulses"] = part_c()
    print("C:", result["C_port_pulses"]["pair_seam_odd_after_formed"], result["C_port_pulses"]["pair_seam_odd_after_reversed_counts"],
          "| sharp law equal", result["C_port_pulses"]["cases_with_every_sharp_record_law_equal_in_both_arms"], "of",
          result["C_port_pulses"]["cases"], flush=True)
    result["D_strict_write_adjoint"] = part_d()
    d = result["D_strict_write_adjoint"]
    print("D: gap spent, link unread", d["gap_spent_link_unread_registered_transducer"], "| link coherent",
          d["gap_spent_link_coherent_lift"], "| orthogonal collar", d["gap_spent_orthogonal_collar_control"], flush=True)
    for row in d["balance_of_the_transposition"]:
        print("D balance:", row, flush=True)
    print("D planted balance:", d["balance_of_the_planted_transposition"], flush=True)
    result["E_F_planted_and_changed_law"] = part_e_f()
    print("E/F:", json.dumps(result["E_F_planted_and_changed_law"]["double at owner 0"])[:600], flush=True)
    result["G_face_step_on_level1_births"] = part_g()
    for row in result["G_face_step_on_level1_births"]["births"]:
        print("G:", row["pair"], row["declared_faces_through_the_seam"], row["pair_seam_odd_before"],
              row["pair_seam_odd_after_one_step"], row["face_storage_law_before_and_after_in_every_arm"], flush=True)
    kernels = ["coupled/coupled_run.cpp", "coupled/electric_run.cpp", "electric.py", "engine.py"]
    words = re.compile("weight|work|energy|battery|calorimeter", re.I)
    lines = {L + name: (LAW / name).read_text().splitlines() for name in kernels}
    result["registered_kernels"] = {
        "words_searched_in_any_case": ["weight", "work", "energy", "battery", "calorimeter"],
        "lines": {name: len(text) for name, text in lines.items()},
        "lines_in_all": sum(len(text) for text in lines.values()),
        "lines_naming_one_of_the_words": {name: sum(bool(words.search(line)) for line in text) for name, text in lines.items()}}
    cases = [c for part in result["A_registered_spheres"] for c in part["cases"]]
    standards = [x for part in result["A_registered_spheres"] for x in part["standard"]]
    released = sorted(F(x["declared_generator_released_by_the_standard_exchange_units"]) for x in standards)
    isolated = F(d["balance_of_the_transposition"][1]["gap_at_which_the_means_balance"][0])
    kind = lambda c: ("member of another pair" if c["neighbour_in_a_pair"] else   # noqa: E731
                      ("vacancy", "unformed single", "double")[c["neighbour_settled_load"]])
    by_kind = {}
    for c in cases:
        key = f"{kind(c)}: {c['pair_seam_odd_after']['I']}"
        by_kind[key] = by_kind.get(key, 0) + 1
    readers = result["B_declared_chart_sequences"]["census"]["seam_whose_joint_reading_tells_the_arms_apart"]
    result["summary"] = {
        "census_citations_checked": len(result["census_citations_checked"]),
        "births": len(standards), "outside_exchanges": len(cases),
        "standard_site_gain_gaps": sorted({x["net_gap_units"]["site"] for x in standards}),
        "standard_bond_gain_gaps_counts": {str(v): sum(x["net_gap_units"]["bond"] == v for x in standards) for v in (0.5, 1.0, 1.5)},
        "standard_on_declared_generator_least_and_greatest_exchange_units": [show(released[0]), show(released[-1])],
        "standard_on_declared_generator_isolated_seam_exchange_units": show(isolated),
        "outside_exchanges_with_every_sharp_record_law_equal_in_all_arms": sum(c["every_sharp_record_law_equal_in_all_arms"] for c in cases),
        "outside_exchanges_with_a_sharp_load_word_equal_in_all_arms": sum(c["load_word_sharp_and_equal_in_all_arms"] for c in cases),
        "outside_exchanges_whose_inverse_restores_word_and_weight": sum(c["inverse_restores"] for c in cases),
        "outside_exchanges_with_one_pair_seam_odd_after_in_all_arms": sum(len(set(c["pair_seam_odd_after"].values())) == 1 for c in cases),
        "outside_exchanges_by_pair_seam_odd_after": {v: sum(c["pair_seam_odd_after"]["I"] == v for c in cases) for v in ("1/2", "2/5", "1/4")},
        "outside_exchanges_by_neighbour_and_pair_seam_odd_after": dict(sorted(by_kind.items())),
        "outside_exchanges_by_field_budget_mean_change": {v: sum(c["field_budget_mean_change_bench_units"] == v for c in cases)
                                                          for v in sorted({c["field_budget_mean_change_bench_units"] for c in cases})},
        "registered_weight_site_change_counts": {str(v): sum(c["registered_weight_change_half_units"]["site"] == v for c in cases) for v in (0,)},
        "registered_weight_bond_change_counts": {str(v): sum(c["registered_weight_change_half_units"]["bond"] == v for c in cases) for v in (0, -1)},
        "declared_generator_change_I_minus_F_counts": {v: sum(c["declared_generator_change_I_minus_F"] == v for c in cases) for v in ("-1",)},
        "sequences_after_which_a_seam_other_than_the_pair_seam_tells_the_arms_apart":
            sum(n for seam, n in readers.items() if seam not in ("0-1", "no seam")),
        "one_exchange_unit_as_a_share_of_the_isolated_standard": show(1 / isolated)}
    for part in result["A_registered_spheres"]:
        part["weight"] = ("the weight change of a case is computed once, from the settled loads; its equality in the "
                          "arms follows from their equal sharp load words and is no reading per arm")
        part["controller_work_booked"] = ("under the site and the bond assignment, with the weight as their ledger: 0 "
                                          "in every case; under the declared bond generator, which no store of this "
                                          "census books: its change on the touching bonds, listed per arm")
        part["standard"] = {"columns": STANDARD_COLUMNS, "rows": [row_of(x, STANDARD_COLUMNS) for x in part["standard"]]}
        part["cases"] = {"columns": CASE_COLUMNS, "rows": [row_of(c, CASE_COLUMNS) for c in part["cases"]]}
    plain = json.loads(json.dumps(result, default=str))
    text = layout(plain) + "\n"
    require(json.loads(text) == plain, "the layout changed a value")
    (HERE / "pay-census.json").write_text(text)
    print("wrote pay-census.json in", round(time.time() - started, 1), "s")


if __name__ == "__main__":
    main()
