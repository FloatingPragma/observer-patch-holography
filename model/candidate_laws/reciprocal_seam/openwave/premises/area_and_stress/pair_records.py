"""Sign test, independent recomputation: the records of one formed pair, register by register, and every birth.

From the RER root:

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/area_and_stress/pair_records.py

Shares no code with pair_seam.py or pair_seam_kernel.mjs. Sources: electric.repair_terms and electric.swap_term,
compared with a transcription of step 2 and of "Electric seams" in the specification; electric.primary_comparisons
as the registered reader of the archived rows. Exact arithmetic (SymPy rationals and Python fractions).

Registers of one formed pair: A, the stock at the lower address; B, the stock at the higher address; L, the
oriented seam flux in thirds of e; C, the collar coin; K, the collar contrast. Arms: I (as written), D (a fair
idle-or-Z on one member, the command unread), F (Z applied and known).

1. The strict write equals the specification text in both orientations.
2. For all 31 subsets of the five registers, the reduced density matrix of arm D (either member) and of arm F
   (either member) against arm I; every sharp joint law; every load.
3. Arm D against three other preparations: an unread half-period phase kick on L, and the preparations left by a
   sharp reading of L and by a sharp charge reading of one member, each with its outcome unread.
4. The joint reading of both stocks and the link through the registered full exchange with its flux transport
   (the odd-exchange probability), and the changed law in which the exchange carries no flux; the exchange as an
   explicit involution and the written and reversed pairs as its eigenvectors.
5. The regional entropy of the five registers in each arm and the mean of the modular reading -ln(rho_D).
6. Every strict birth of the complete Level 1 and Level 2 spheres, either member, arms D and F: the whole
   neighbourhood (both members, every enrolled neighbour of either member, their birth partners, every seam flux
   and coin) enumerated exactly. Every one-register reduced density matrix, the sharp joint law and every other
   bond that touches the pair equal arm I; the pair's own seam reads 1, 1/2, 0.
7. Both spheres in closed form from one-owner laws: the declared bond generator H = (I - S)/2 + 8 (n_a - n_b)^2
   summed over the enrolled bonds in arms I, D and F, and the work meter's site and bond assignments.
Writes pair-records.json beside this file.
"""
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import json
import os
import re
import sys

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
RER = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(RER))

from model.candidate_laws.reciprocal_seam.electric import (  # noqa: E402
    CHARGE_THIRDS, primary_comparisons, repair_terms, swap_term)

RUNS = RER / "model/candidate_laws/reciprocal_seam/runs"
RELEASE, SEED = "20261203-electric-seams-v1", 2026120113
VAC, UP, DN, DBL = 0, 4, 5, 6
Q = (0, 1, 1, 1, 0, -3, -3)            # specification, "Electric seams": vacuum, three colours, two weak levels, double
LOAD = (0, 1, 1, 1, 1, 1, 2)
FINE = {0: (VAC,), 1: (1, 2, 3, 4, 5), 2: (DBL,)}
R = sp.Rational
REG = ("A", "B", "L", "C", "K")


def check(test, why):
    if not test:
        raise SystemExit("FAILED: " + why)


def file_sha(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def compact(text):
    return re.sub(r"\[\s+([^\[\]{}]*?)\s+\]", lambda m: "[" + re.sub(r",\s+", ", ", m.group(1)) + "]", text)


# ------------------------------------------------------------------ 1. the strict write
def spec_write(left, right):
    """Step 2 and 'Electric seams': two weak terms per coin, amplitudes +1/2 and -1/2; the flux shifts by the
    charge entering the lower-address end in the same term; the collar keeps the sign of the load contrast."""
    contrast = LOAD[left] - LOAD[right]
    return {(x, y, Q[x] - Q[left], coin, contrast): amp
            for coin in (0, 1) for x, y, amp in ((UP, DN, R(1, 2)), (DN, UP, R(-1, 2)))}


def registered_write(left, right):
    return {(t.left, t.right, t.flux, t.collar[0], t.collar[1]): sp.nsimplify(t.amplitude)
            for t in repair_terms(left, right, 0)}


ORIENTATIONS = {"double at the lower address": (DBL, VAC), "double at the higher address": (VAC, DBL)}
check(tuple(CHARGE_THIRDS) == Q, "charge calibration differs from the specification")
for pair in ORIENTATIONS.values():
    check(spec_write(*pair) == registered_write(*pair), "the registered write differs from the specification text")
out = {"release": RELEASE, "seed": SEED, "generated_by": "pair_records.py",
       "inputs": {"run_manifest_sha256": file_sha(RUNS / "manifest.json")},
       "strict_write_equals_specification_text_both_orientations": True}


# ------------------------------------------------------------------ 2. and 3. records of one pair
def phase_on(wave, register, level, factor):
    i = REG.index(register)
    return {k: (factor * v if k[i] == level else v) for k, v in wave.items()}


def arms_for(left, right):
    psi = spec_write(left, right)
    flux_with_a_down = next(k[2] for k in psi if k[0] == DN)
    return psi, {
        "I": [(R(1), psi)],
        "D, Z on A": [(R(1, 2), psi), (R(1, 2), phase_on(psi, "A", DN, -1))],
        "D, Z on B": [(R(1, 2), psi), (R(1, 2), phase_on(psi, "B", DN, -1))],
        "F, Z on A": [(R(1), phase_on(psi, "A", DN, -1))],
        "F, Z on B": [(R(1), phase_on(psi, "B", DN, -1))],
        "unread half-period phase kick on L": [(R(1, 2), psi), (R(1, 2), phase_on(psi, "L", flux_with_a_down, -1))],
        "unread sharp reading of L": [(R(1), {k: v for k, v in psi.items() if k[2] == f}) for f in sorted({k[2] for k in psi})],
        "unread sharp charge reading of A": [(R(1), {k: v for k, v in psi.items() if Q[k[0]] == q})
                                             for q in sorted({Q[k[0]] for k in psi})],
    }


def reduced(mixture, keep):
    idx = [REG.index(r) for r in keep]
    rest = [i for i in range(len(REG)) if i not in idx]
    rho = {}
    for weight, wave in mixture:
        for k1, a1 in wave.items():
            for k2, a2 in wave.items():
                if all(k1[i] == k2[i] for i in rest):
                    key = (tuple(k1[i] for i in idx), tuple(k2[i] for i in idx))
                    rho[key] = rho.get(key, 0) + weight * a1 * sp.conjugate(a2)
    return {k: sp.nsimplify(v) for k, v in rho.items() if sp.nsimplify(v) != 0}


def matrix(mixture, basis):
    index = {k: i for i, k in enumerate(basis)}
    rho = sp.zeros(len(basis))
    for weight, wave in mixture:
        for k1, a1 in wave.items():
            for k2, a2 in wave.items():
                rho[index[k1], index[k2]] += weight * a1 * sp.conjugate(a2)
    return rho


def dressed(k):       # the registered full exchange with its flux transport (checked against swap_term below)
    return (k[1], k[0], k[2] + Q[k[1]] - Q[k[0]], k[3], k[4])


def undressed(k):     # changed law: the same exchange without flux transport
    return (k[1], k[0], k[2], k[3], k[4])


def odd_probability(mixture, op):
    total = 0
    for weight, wave in mixture:
        for k, a in wave.items():
            total += weight * sp.conjugate(wave.get(op(k), 0)) * a
    return sp.nsimplify((1 - total) / 2)


SUBSETS = [c for n in range(1, len(REG) + 1) for c in combinations(REG, n)]
records = {}
for name, (left, right) in ORIENTATIONS.items():
    psi, arms = arms_for(left, right)
    for k in psi:
        t = swap_term(k[0], k[1], k[2])
        check((t.left, t.right, t.flux) == dressed(k)[:3], "the exchange differs from the registered swap_term")
    ref = {s: reduced(arms["I"], s) for s in SUBSETS}
    differs = {}
    for arm in ("D, Z on A", "D, Z on B", "F, Z on A", "F, Z on B"):
        rows = [s for s in SUBSETS if reduced(arms[arm], s) != ref[s]]
        check(all({"A", "B", "L"} <= set(s) for s in rows) and len(rows) == sum({"A", "B", "L"} <= set(s) for s in SUBSETS),
              f"{arm}: a reduced record on fewer registers differs")
        sharp = {k[0]: v for k, v in reduced(arms[arm], REG).items() if k[0] == k[1]}
        check(sharp == {k[0]: v for k, v in ref[REG].items() if k[0] == k[1]}, f"{arm}: a sharp joint record differs")
        check(all(LOAD[k[0]] == 1 and LOAD[k[1]] == 1 for k in sharp), "a load differs from one")
        differs[arm] = ["".join(s) for s in rows]
    full = {arm: reduced(mix, REG) for arm, mix in arms.items()}
    same_as_D = [arm for arm in full if full[arm] == full["D, Z on A"] and arm != "D, Z on A"]
    check(set(same_as_D) == {"D, Z on B", "unread half-period phase kick on L", "unread sharp reading of L",
                             "unread sharp charge reading of A"}, "the randomizations are not one preparation")
    # explicit exchange on the closure of the support
    basis = sorted(set(psi) | {dressed(k) for k in psi})
    index = {k: i for i, k in enumerate(basis)}
    S = sp.zeros(len(basis))
    for k in basis:
        S[index[dressed(k)], index[k]] = 1
    check(S * S == sp.eye(len(basis)), "the registered exchange is not an involution")
    vec = lambda wave: sp.Matrix([wave.get(k, 0) for k in basis])  # noqa: E731
    check(S * vec(psi) == -vec(psi) and S * vec(phase_on(psi, "A", DN, -1)) == vec(phase_on(psi, "A", DN, -1)),
          "the written pair and its known reversal are not eigenvectors of the exchange")
    # regional entropy of the five registers and the modular reading -ln(rho_D) on the randomized preparation
    rho = {arm: matrix(arms[arm], basis) for arm in ("I", "D, Z on A", "F, Z on A")}
    entropy = {}
    for arm, m in rho.items():
        entropy[arm] = sp.nsimplify(sum(-mult * lam * sp.log(lam, 2) for lam, mult in m.eigenvals().items() if lam != 0))
    modular = sp.zeros(len(basis))
    for lam, mult, vectors in rho["D, Z on A"].eigenvects():
        if lam != 0:
            for v in sp.GramSchmidt(vectors, True):
                modular += -sp.log(lam) * v * v.H
    support = sum((v * v.H for lam, mult, vs in rho["D, Z on A"].eigenvects() if lam != 0 for v in sp.GramSchmidt(vs, True)),
                  sp.zeros(len(basis)))
    for arm, m in rho.items():
        check((m * support).trace() == 1, "an arm leaves the support of the randomized preparation")
    records[name] = {
        "register_subsets": len(SUBSETS),
        "register_subsets_equal_to_arm_I_in_arms_D_and_F": len(SUBSETS) - len(differs["D, Z on A"]),
        "subsets_whose_reduced_density_matrix_differs_from_arm_I": differs,
        "every_sharp_joint_law_and_every_load_equal_in_every_arm": True,
        "preparations_equal_to_arm_D": same_as_D,
        "odd_exchange_probability_registered_exchange_with_flux_transport": {
            arm: str(odd_probability(arms[arm], dressed)) for arm in ("I", "D, Z on A", "D, Z on B", "F, Z on A", "F, Z on B")},
        "odd_exchange_probability_changed_law_without_flux_transport": {
            arm: str(odd_probability(arms[arm], undressed)) for arm in ("I", "D, Z on A", "D, Z on B", "F, Z on A", "F, Z on B")},
        "exchange_eigenvalue_of_the_written_pair_and_of_the_known_reversal": [-1, 1],
        "regional_entropy_of_the_five_registers_bits": {arm: str(v) for arm, v in entropy.items()},
        "mean_of_the_modular_reading_of_the_randomized_preparation_nats": {
            arm: str(sp.nsimplify((m * modular).trace())) for arm, m in rho.items()},
    }
    check(records[name]["odd_exchange_probability_registered_exchange_with_flux_transport"] ==
          {"I": "1", "D, Z on A": "1/2", "D, Z on B": "1/2", "F, Z on A": "0", "F, Z on B": "0"}, "pair seam values")
out["one_pair"] = records


# ------------------------------------------------------------------ 6. every birth, whole neighbourhood
def write_terms(left, right):
    """(stock at the lower address, stock at the higher address, flux, coin) -> amplitude in halves."""
    terms = {}
    for t in repair_terms(left, right, 0):
        amp = 2 * t.amplitude
        check(amp in (1, -1), "unexpected amplitude")
        terms[(t.left, t.right, t.flux, t.collar[0])] = int(amp)
    check(len(terms) == 4, "not a strict write")
    return terms


def sphere(level):
    manifest = json.loads((RUNS / "manifest.json").read_text())
    check(manifest["release"] == RELEASE, "the run manifest names another release")
    run = next(r for r in manifest["runs"] if r["level"] == level)
    check(run["seed"] == SEED and file_sha(RUNS / run["archive"]) == run["archive_sha256"], "archive differs from the manifest")
    z = np.load(RUNS / run["archive"], allow_pickle=False)
    graph, reverse, rows = z["neighbors"], z["reverse"], z["primary_rows"]
    check(sha256(np.ascontiguousarray(rows, dtype=np.uint8)).hexdigest() == run["primary_rows_sha256"], "rows differ")
    summary, ports, home = primary_comparisons(graph, reverse, rows)      # registered reader, validates the rows
    decisions = rows[:, 4:7] >> 4
    partner = {int(a): int(graph[a, s]) for a, s in zip(*np.nonzero(decisions == 1))}
    bonds = sorted({(min(a, int(p)), max(a, int(p))) for a in range(len(rows)) for _, p in ports[a]})
    births = sorted({(min(a, b), max(a, b)) for a, b in partner.items()})
    check(len(births) == summary["strict_seams"] and len(bonds) == summary["strict_seams"] + summary["quiet_seams"],
          "the bond list differs from the registered comparison count")
    check(len(partner) == 2 * len(births), "an owner is in two births")
    settled = [1 if a in partner else int(home[a]) for a in range(len(rows))]
    check(settled == [int(x) for x in rows[:, 1]], "settled loads differ from the archive")
    return run, rows, ports, home, partner, bonds, births, settled


def every_birth(level):
    run, rows, ports, home, partner, all_bonds, births, settled = sphere(level)
    report = {"level": level, "births": len(births), "cases_checked": 0, "pure_components_enumerated": 0}
    for pair in births:
        bonds = sorted({(min(a, p), max(a, p)) for a in pair for _, p in ports[a]})
        owners = sorted({x for b in bonds for x in b} | {partner[x] for b in bonds for x in b if x in partner})
        pairs = sorted({(min(x, partner[x]), max(x, partner[x])) for x in owners if x in partner})
        free = [x for x in owners if x not in partner]
        terms = {p: write_terms(DBL if home[p[0]] == 2 else VAC, DBL if home[p[1]] == 2 else VAC) for p in pairs}
        scale = 4 ** len(pairs)

        def components(mode, member):
            fine = [FINE[settled[x]] for x in free]
            weight = F(1, int(np.prod([len(f) for f in fine])) if fine else 1)
            signs = {"I": [(F(1), 1)], "D": [(F(1, 2), 1), (F(1, 2), -1)], "F": [(F(1), -1)]}[mode]
            for stocks in product(*fine):
                for share, sign in signs:
                    wave = {(tuple(zip(free, stocks)), (), ()): 1}
                    for p in pairs:
                        grown = {}
                        for (st, fl, co), amp in wave.items():
                            for (x, y, f, coin), a in terms[p].items():
                                if p == pair and sign == -1 and (x, y)[member] == DN:
                                    a = -a
                                grown[(st + ((p[0], x), (p[1], y)), fl + ((p, f),), co + ((p, coin),))] = amp * a
                        wave = grown
                    yield weight * share, wave

        def records_of(mode, member):
            one, sharp, count = {}, {}, 0
            contrast = {b: F(0) for b in bonds}
            odd = {b: F(0) for b in bonds}
            for weight, wave in components(mode, member):
                count += 1
                check(sum(a * a for a in wave.values()) == scale, "unnormalised component")
                keys = list(wave.items())
                for (st, fl, co), amp in keys:
                    sharp[(st, fl, co)] = sharp.get((st, fl, co), 0) + weight * F(amp * amp, scale)
                st0, fl0, co0 = keys[0][0]
                registers = [(0, i) for i in range(len(st0))] + [(1, i) for i in range(len(fl0))] + [(2, i) for i in range(len(co0))]
                for part, i in registers:
                    buckets = {}
                    for key, amp in keys:
                        rest = tuple(tuple(v for j, v in enumerate(key[q]) if not (q == part and j == i)) for q in range(3))
                        buckets.setdefault(rest, []).append((key[part][i], amp))
                    for group in buckets.values():
                        for v1, a1 in group:
                            for v2, a2 in group:
                                k = (part, v1[0], v1[1], v2[1])
                                one[k] = one.get(k, 0) + weight * F(a1 * a2, scale)
                for x, y in bonds:
                    overlap = 0
                    for (st, fl, co), amp in keys:
                        s, f = dict(st), dict(fl)
                        contrast[(x, y)] += weight * F(amp * amp, scale) * (LOAD[s[x]] - LOAD[s[y]]) ** 2
                        change = Q[s[y]] - Q[s[x]]
                        s[x], s[y] = s[y], s[x]
                        if (x, y) in f:
                            f[(x, y)] += change
                        elif change:
                            continue                           # the bond's own sharp flux leaves its reference
                        other = wave.get((tuple((o, s[o]) for o, _ in st), tuple((g, f[g]) for g, _ in fl), co))
                        if other is not None:
                            overlap += amp * other
                    odd[(x, y)] += weight * F(scale - overlap, 2 * scale)
            return {k: v for k, v in one.items() if v != 0}, sharp, contrast, odd, count

        ref_one, ref_sharp, ref_contrast, ref_odd, count = records_of("I", 0)
        report["pure_components_enumerated"] += count
        check(ref_odd[pair] == 1 and ref_contrast[pair] == 0, f"arm I at {pair}")
        for (st, fl, co) in ref_sharp:
            check(all(LOAD[v] == settled[o] for o, v in st), "a load differs from the settled load")
        for member in (0, 1):
            for mode, expected in (("D", F(1, 2)), ("F", F(0))):
                one, sharp, contrast, odd, count = records_of(mode, member)
                report["pure_components_enumerated"] += count
                check(one == ref_one, f"a one-register record differs: level {level} pair {pair} {mode}")
                check(sharp == ref_sharp, f"a sharp joint law differs: level {level} pair {pair} {mode}")
                check(contrast == ref_contrast, f"a load contrast differs: level {level} pair {pair} {mode}")
                check(odd[pair] == expected, f"pair seam: level {level} pair {pair} {mode}")
                check(all(odd[b] == ref_odd[b] for b in bonds if b != pair), f"another bond changed at {pair}")
                report["cases_checked"] += 1
    return report


# ------------------------------------------------------------------ 7. both spheres in closed form
def closed_form(level):
    run, rows, ports, home, partner, bonds, births, settled = sphere(level)
    law = {}
    for a in range(len(rows)):
        if a in partner:
            law[a] = {UP: R(1, 2), DN: R(1, 2)}
        elif int(home[a]) == 1:
            law[a] = {s: R(1, 5) for s in FINE[1]}                    # the declared closed preparation
        else:
            law[a] = {FINE[int(home[a])][0]: R(1)}
    total = 0
    for x, y in bonds:
        if (x, y) in births:
            total += 1                                                # contrast 0, odd probability 1 in arm I
        else:
            contrast = sum(px * py * (LOAD[i] - LOAD[j]) ** 2 for i, px in law[x].items() for j, py in law[y].items())
            same = sum(px * law[y].get(i, 0) for i, px in law[x].items())
            total += 8 * contrast + (1 - same) / 2
    return {"level": level, "owners": len(rows), "enrolled_bonds": len(bonds), "births": [list(b) for b in births],
            "archive_sha256": run["archive_sha256"], "primary_rows_sha256": run["primary_rows_sha256"],
            "declared_generator_whole_sphere_I_D_F": [str(total), str(total - R(1, 2)), str(total - 1)],
            "work_meter_site_half_units_all_arms": int(sum((v - 1) ** 2 for v in settled)),
            "work_meter_bond_all_arms": int(sum({settled[x], settled[y]} == {0, 2} for x, y in bonds))}


out["every_birth"] = [every_birth(1), every_birth(2)]
out["whole_spheres_closed_form"] = [closed_form(1), closed_form(2)]
(HERE / "pair-records.json").write_text(compact(json.dumps(out, indent=1)) + "\n")
for name, r in records.items():
    print(name, "| subsets that differ from arm I:", r["subsets_whose_reduced_density_matrix_differs_from_arm_I"]["D, Z on A"],
          "| odd exchange I, D, F:", list(r["odd_exchange_probability_registered_exchange_with_flux_transport"].values()),
          "| entropy bits:", list(r["regional_entropy_of_the_five_registers_bits"].values()))
for r in out["every_birth"]:
    print(f"level {r['level']}: {r['births']} births, {r['cases_checked']} cases, {r['pure_components_enumerated']} pure components")
for r in out["whole_spheres_closed_form"]:
    print(f"level {r['level']}: declared generator I, D, F = {r['declared_generator_whole_sphere_I_D_F']}; "
          f"work meter site {r['work_meter_site_half_units_all_arms']}, bond {r['work_meter_bond_all_arms']}")
