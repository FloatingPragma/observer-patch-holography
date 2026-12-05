"""Sign test, method 1: every strict birth of the complete Level 1 and Level 2 spheres, with the registered law.

From the RER root:

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/area_and_stress/pair_seam.py

Registered code only: electric.repair_terms (the strict write) and electric.swap_term (the full exchange with its
flux transport), the archived rows of the release for the settled records, the work meter's site and bond
assignments (thermal_probes/work/work_probe.py) and the row 2 transducer (openwave/row_02/tagged_energy.py).
Exact fractions.

Arm I: a formed pair as the strict write leaves it (stocks, collar coin and contrast, and seam flux in one
coherent term list). Arm D: the same pair after a fair idle-or-Z on one member with the command unread
(Z = sign -1 on the lower weak level). Arm F: Z applied and known. Both members are tested.

Readings per arm: the squared load contrast and the odd-exchange probability of every enrolled bond that touches
the pair (the joint reading of both stocks and the link through the registered exchange), the declared bond
generator H = (I - S)/2 + 8 (n_a - n_b)^2 summed over those bonds, the joint law of every sharp record of the pair,
two material readers on the transverse weak axis with the link unread, and the row 2 transducer with the link
unread. Owners outside the formed pairs keep their settled sharp load; a single that never formed is an equal
mixture of its five fine levels (a declaration of this test). Writes pair-seam.json beside this file.
"""
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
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

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, repair_terms, swap_term  # noqa: E402
from model.experiments.joined_seam.replay import DOUBLE, KAPPA, LOADS, VACANT, WEAK_DOWN, WEAK_UP  # noqa: E402

RUNS = RER / "model/candidate_laws/reciprocal_seam/runs"
RELEASE, SEED = "20261203-electric-seams-v1", 2026120113
FINE = {0: (VACANT,), 1: (1, 2, 3, 4, 5), 2: (DOUBLE,)}     # the ordinary sharp refinement of a load


def require(test, why):
    if not test:
        raise SystemExit("FAILED: " + why)


def file_sha(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def compact(text):
    return re.sub(r"\[\s+([^\[\]{}]*?)\s+\]", lambda m: "[" + re.sub(r",\s+", ", ", m.group(1)) + "]", text)


def sphere(level):
    manifest = json.loads((RUNS / "manifest.json").read_text())
    require(manifest["release"] == RELEASE, "the run manifest names another release")
    run = next(r for r in manifest["runs"] if r["level"] == level)
    require(run["seed"] == SEED and file_sha(RUNS / run["archive"]) == run["archive_sha256"],
            "the archive differs from the run manifest")
    z = np.load(RUNS / run["archive"], allow_pickle=False)
    rows = z["primary_rows"].astype(int)
    require(sha256(np.ascontiguousarray(z["primary_rows"], dtype=np.uint8)).hexdigest() == run["primary_rows_sha256"],
            "archive rows differ from the run manifest")
    nb, rev = z["neighbors"].astype(int), z["reverse"].astype(int)
    n = len(rows)
    bonds, births = [], []
    for a in range(n):
        for s in range(3):
            b, t = int(nb[a, s]), int(rev[a, s])
            if a < b and (rows[a, 7] >> s) & 1 and (rows[b, 7] >> t) & 1:
                bonds.append((a, b))
                if rows[a, 4 + s] >> 4 == 1:
                    births.append((a, b))
    home = [int(x) for x in rows[:, 0]]
    settled = [int(x) for x in rows[:, 1]]
    partner = {}
    for a, b in births:
        require({home[a], home[b]} == {0, 2} and settled[a] == settled[b] == 1, "a birth is not a double and a vacancy")
        partner[a], partner[b] = b, a
    return n, bonds, births, home, settled, partner, run


def pair_wave(a, b, home):
    """The registered strict write on the seam (a, b), a < b. Keys: (stock at a, stock at b, flux a->b, collar)."""
    left = DOUBLE if home[a] == 2 else VACANT
    right = DOUBLE if home[b] == 2 else VACANT
    wave = {}
    for term in repair_terms(left, right, 0):
        require(term.collar is not None and term.prior_flux == 0, "expected a strict term")
        amplitude = sp.Rational(term.amplitude)
        wave[(term.left, term.right, term.flux, term.collar)] = F(int(amplitude.p), int(amplitude.q))
    require(len(wave) == 4 and sum(x * x for x in wave.values()) == 1, "the strict write is not four terms of weight 1/4")
    return wave


def z_on(wave, member):
    """Sign -1 on every term whose stock at the member (0 = lower address, 1 = higher) is the lower weak level."""
    return {k: (-v if k[member] == WEAK_DOWN else v) for k, v in wave.items()}


def arm_parts(wave, mode, member):
    return {"I": [(F(1), wave)], "D": [(F(1, 2), wave), (F(1, 2), z_on(wave, member))],
            "F": [(F(1), z_on(wave, member))]}[mode]


def bond_reading(x, y, settled, partner, home, arm):
    """Squared load contrast and odd-exchange probability of the enrolled bond (x, y) on the closed preparation.
    arm = None, or (birth, member, mode) with mode 'D' (unread fair idle-or-Z) or 'F' (Z applied)."""
    owners = [x, y] + [partner[o] for o in (x, y) if o in partner and partner[o] not in (x, y)]
    pairs = sorted({tuple(sorted((o, partner[o]))) for o in owners if o in partner})
    free = [o for o in owners if o not in partner]
    total_odd, total_contrast = F(0), F(0)
    branches = [(F(1), None)]
    if arm is not None and tuple(arm[0]) in pairs:
        birth, member, mode = arm
        branches = [(F(1, 2), None), (F(1, 2), member)] if mode == "D" else [(F(1), member)]
    for fine in product(*(FINE[settled[o]] for o in free)):
        weight = F(1)
        for o in free:
            weight /= len(FINE[settled[o]])
        fixed = dict(zip(free, fine))
        for share, flipped in branches:
            waves = []
            for p in pairs:
                w = pair_wave(*p, home)
                if flipped is not None and p == tuple(arm[0]):
                    w = z_on(w, flipped)
                waves.append(w)
            joint = {}
            for combo in product(*(w.items() for w in waves)):
                stocks, marks, amp = dict(fixed), [], F(1)
                for p, (key, a) in zip(pairs, combo):
                    stocks[p[0]], stocks[p[1]] = key[0], key[1]
                    marks.append((p, key[2], key[3]))
                    amp *= a
                joint[(tuple(sorted(stocks.items())), tuple(marks))] = amp
            own_birth = tuple(sorted((x, y))) in pairs
            odd = contrast = F(0)
            for (stocks, marks), amp in joint.items():
                s = dict(stocks)
                contrast += amp * amp * (LOADS[s[x]] - LOADS[s[y]]) ** 2
                lo, hi = sorted((x, y))
                flux = next(m[1] for m in marks if m[0] == (lo, hi)) if own_birth else 0
                term = swap_term(s[lo], s[hi], flux)            # registered full exchange with its flux transport
                s[lo], s[hi] = term.left, term.right
                if own_birth:
                    new_marks = tuple((m[0], term.flux, m[2]) if m[0] == (lo, hi) else m for m in marks)
                    overlap = amp * joint.get((tuple(sorted(s.items())), new_marks), 0)
                else:
                    overlap = amp * joint.get((tuple(sorted(s.items())), marks), 0) if term.flux == 0 else F(0)
                odd += (amp * amp - overlap) / 2
            total_odd += weight * share * odd
            total_contrast += weight * share * contrast
    return total_contrast, total_odd


def generator(bonds, settled, partner, home, arm=None, only=None):
    total, detail = F(0), {}
    for x, y in bonds:
        if only is not None and (x, y) not in only:
            continue
        contrast, odd = bond_reading(x, y, settled, partner, home, arm)
        detail[(x, y)] = (contrast, odd)
        total += KAPPA * contrast + odd
    return total, detail


def sharp_records(a, b, home, mode, member):
    """Joint law of every sharp record of the pair: stocks at both ends, flux, coin and collar contrast."""
    law = {}
    for share, w in arm_parts(pair_wave(a, b, home), mode, member):
        for k, v in w.items():
            law[k] = law.get(k, 0) + share * v * v
    return law


def transverse_material(a, b, home, mode, member):
    """Probability of opposite signs when both members are read on the transverse weak axis, the link unread."""
    opposite = F(0)
    for share, w in arm_parts(pair_wave(a, b, home), mode, member):
        sectors = {}
        for (sa, sb, flux, collar), amp in w.items():
            vec = sectors.setdefault((collar, flux), {})
            vec[(sa, sb)] = vec.get((sa, sb), 0) + amp
        for vec in sectors.values():
            ud, du = vec.get((WEAK_UP, WEAK_DOWN), 0), vec.get((WEAK_DOWN, WEAK_UP), 0)
            opposite += share * (ud * ud + du * du - 2 * ud * du) / 2
    return opposite


def transducer_gap_spent(a, b, home, mode, member):
    """Probability that the registered row 2 transducer spends its preloaded gap on the pair, the link unread."""
    from model.candidate_laws.reciprocal_seam.openwave.row_02.tagged_energy import transducer
    exchange, written, blank = transducer()
    require(exchange * blank == written, "the registered transducer does not write its column")
    weak = (WEAK_UP, WEAK_DOWN)
    probability = sp.Integer(0)
    for share, w in arm_parts(pair_wave(a, b, home), mode, member):
        for flux in {k[2] for k in w}:                     # the unread link: sum over its sharp sectors
            vec = sp.zeros(9, 1)
            for (sa, sb, f, (coin, contrast)), amp in w.items():
                if f == flux:
                    vec[1 + 4 * coin + 2 * weak.index(sa) + weak.index(sb)] += sp.Rational(amp.numerator, amp.denominator)
            probability += sp.Rational(share.numerator, share.denominator) * (blank.H * exchange * vec)[0] ** 2
    return F(int(sp.Rational(probability).p), int(sp.Rational(probability).q))


def registered_small_case():
    """The bond reading against the registered resident_spectrum of row 26 on the same three-bond preparation."""
    from model.candidate_laws.reciprocal_seam.openwave.row_26.guard_reconstruction.work import resident_spectrum
    global FINE
    out = []
    for word in ((2, 0), (0, 2)):
        owners, bonds = (10, 11), [(10, 11), (10, 12), (11, 13)]
        spectra = resident_spectrum(word, owners, bonds, schedule=[(10, 11)])
        # the registered function keeps every owner outside `owners` as an upper single (stock 4)
        home = {10: word[0], 11: word[1], 12: 1, 13: 1}
        settled = {10: 1, 11: 1, 12: 1, 13: 1}
        saved, FINE = FINE, {0: (VACANT,), 1: (WEAK_UP,), 2: (DOUBLE,)}
        try:
            mine = [bond_reading(x, y, settled, {10: 11, 11: 10}, home, None) for x, y in bonds]
        finally:
            FINE = saved
        theirs = [(F(s[2] + s[3]), F(s[1] + s[3])) for s in spectra]   # outcomes (contrast, odd): 00, 01, 10, 11
        require([tuple(m) for m in mine] == theirs, f"bond reading differs from the registered one: {mine} {theirs}")
        out.append({"home_word": list(word), "bonds": [list(b) for b in bonds],
                    "contrast_and_odd": [[str(c), str(o)] for c, o in mine]})
    return out


def main():
    result = {"release": RELEASE, "seed": SEED, "generated_by": "pair_seam.py",
              "units": "declared bond generator in exchange units (odd exchange 1, squared load contrast 8); "
                       "work meter site assignment in half-units",
              "kappa": KAPPA, "charge_thirds": list(CHARGE_THIRDS),
              "inputs": {"run_manifest_sha256": file_sha(RUNS / "manifest.json")},
              "registered_reader_small_case": registered_small_case(), "levels": []}
    for level in (1, 2):
        n, bonds, births, home, settled, partner, run = sphere(level)
        result["inputs"][f"level{level}_archive_sha256"] = run["archive_sha256"]
        result["inputs"][f"level{level}_primary_rows_sha256"] = run["primary_rows_sha256"]
        base, _ = generator(bonds, settled, partner, home)
        row = {"level": level, "owners": n, "enrolled_bonds": len(bonds), "births": [list(b) for b in births],
               "declared_generator_whole_sphere_arm_I": str(base),
               "work_meter_site_half_units_all_arms": sum((q - 1) ** 2 for q in settled),
               "work_meter_bond_all_arms": sum({settled[a], settled[b]} == {0, 2} for a, b in bonds),
               "pairs": []}
        for a, b in births:
            near = [bd for bd in bonds if a in bd or b in bd]
            ref, ref_detail = generator(bonds, settled, partner, home, None, only=set(near))
            entry = {"pair": [a, b], "home_loads": [home[a], home[b]], "bonds_touching_the_pair": [list(x) for x in near],
                     "arm_I_pair_seam_contrast_and_odd": [str(v) for v in ref_detail[(a, b)]],
                     "arm_I_transverse_material_readers_opposite": str(transverse_material(a, b, home, "I", 0)),
                     "arm_I_transducer_gap_spent_link_unread": str(transducer_gap_spent(a, b, home, "I", 0)),
                     "arms": {}}
            for member in (0, 1):
                for mode in ("D", "F"):
                    got, got_detail = generator(bonds, settled, partner, home, ((a, b), member, mode), only=set(near))
                    changed = {f"{x}-{y}": [str(got_detail[(x, y)][1] - ref_detail[(x, y)][1]),
                                            str(got_detail[(x, y)][0] - ref_detail[(x, y)][0])]
                               for x, y in near if got_detail[(x, y)] != ref_detail[(x, y)]}
                    entry["arms"][f"{mode}, Z on owner {(a, b)[member]}"] = {
                        "generator_minus_arm_I": str(got - ref),
                        "bonds_that_changed_odd_and_contrast": changed,
                        "every_sharp_record_law_equal_to_arm_I":
                            sharp_records(a, b, home, "I", member) == sharp_records(a, b, home, mode, member),
                        "transverse_material_readers_opposite": str(transverse_material(a, b, home, mode, member)),
                        "transducer_gap_spent_link_unread": str(transducer_gap_spent(a, b, home, mode, member)),
                    }
            row["pairs"].append(entry)
            print(f"level {level} pair {a}-{b}: pair seam (contrast, odd) in arm I = {entry['arm_I_pair_seam_contrast_and_odd']}; "
                  f"generator, arm D minus arm I = {entry['arms'][f'D, Z on owner {a}']['generator_minus_arm_I']} (Z on {a}), "
                  f"{entry['arms'][f'D, Z on owner {b}']['generator_minus_arm_I']} (Z on {b}); arm F minus arm I = "
                  f"{entry['arms'][f'F, Z on owner {a}']['generator_minus_arm_I']}", flush=True)
        result["levels"].append(row)
    (HERE / "pair-seam.json").write_text(compact(json.dumps(result, indent=1)) + "\n")


if __name__ == "__main__":
    main()
