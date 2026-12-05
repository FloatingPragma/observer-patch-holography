"""Exchange sign of two stocks on the registered junction, by exact enumeration over the code basis (first method).

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/spin_and_exchange/exchange.py

Uses the registered swap_term, repair_terms, ElectricField and charged_write, the Level 202 camera of row 4 and the
route words of row 7. Checks every booked full exchange and every material amplitude, replays the reference and
exchange words for all 36 ordered code-basis inputs (colour 1-3, weak upper 4, weak lower 5, double 6) with the
field held and with one field update per booking, on the tree junction and on both rings, and reads the overlap of
the final records. A generalized replay is checked against the registered exchange_routes.replay. Writes
exchange.json beside this file.
"""
import hashlib
import json
import os
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))
from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, ElectricField, swap_term, repair_terms  # noqa: E402
from model.experiments.joined_seam.replay import charged_write, VACANT, WEAK_UP, WEAK_DOWN, DOUBLE  # noqa: E402
from model.candidate_laws.reciprocal_seam.openwave.row_04.local_visibility import aperture  # noqa: E402
from model.candidate_laws.reciprocal_seam.openwave.row_07 import exchange_routes as XR  # noqa: E402

RELEASE = "20261203-electric-seams-v1"
RELEASE_MANIFEST_SHA256 = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
INPUTS = ["model/candidate_laws/reciprocal_seam/openwave/row_04/phase-aperture.json",
          "model/candidate_laws/reciprocal_seam/electric.py",
          "model/experiments/joined_seam/replay.py",
          "model/candidate_laws/reciprocal_seam/openwave/row_07/exchange_routes.py",
          "model/candidate_laws/reciprocal_seam/openwave/row_04/local_visibility.py"]
LABELS = range(1, 7)          # colour 1-3, weak upper 4, weak lower 5, double 6 (VACANT = 0)
LOAD = {label: (0 if label == VACANT else 2 if label == DOUBLE else 1) for label in range(7)}   # SPEC step 1


def swap_census():
    """Every booked full exchange: unit amplitude, labels exchanged, no collar, flux shift = charge entering."""
    rows = 0
    for left, right in product(range(7), repeat=2):
        for flux in (0, 1, -3, Fraction(17, 3), Fraction(-1, 3)):
            t = swap_term(left, right, flux)
            assert t.amplitude == 1 and (t.left, t.right) == (right, left) and t.collar is None
            assert t.flux - flux == CHARGE_THIRDS[right] - CHARGE_THIRDS[left]
            rows += 1
    return rows


def amplitude_census():
    """Signs of every registered material amplitude: quiet repair, strict write, booked swap."""
    negatives, values, quiet_single = [], set(), []
    for left, right in product(range(7), repeat=2):
        terms = list(repair_terms(left, right))
        if len(terms) == 1:
            quiet_single.append(terms[0].amplitude == 1)
        for t in terms:
            values.add(str(t.amplitude))
            if t.amplitude < 0:
                negatives.append({"input": [left, right], "output": [t.left, t.right], "amplitude": str(t.amplitude),
                                  "collar": list(t.collar) if t.collar else None, "flux": str(t.flux)})
        for amp in charged_write(left, right).values():
            values.add(str(amp))
    both_lower = [(l, r) for l, r in product(range(7), repeat=2)
                  for (_, _, x, y) in charged_write(l, r) if (x, y) == (WEAK_DOWN, WEAK_DOWN)]
    return {"distinct_amplitudes": sorted(values), "negative_repair_terms": negatives,
            "input_pairs_with_one_repair_term": len(quiet_single),
            "of_which_amplitude_one": sum(quiet_single),
            "inputs_writing_lower_lower": [list(p) for p in sorted(set(both_lower))]}


def run_word(chart, start, word, ticks):
    """Generalized replay: same commands as exchange_routes.replay, any labels, zero reference field."""
    stocks = dict.fromkeys(chart.sites, VACANT)
    stocks.update(start)
    field = ElectricField(chart.edges, faces=chart.faces)
    amp = sp.S.One
    for p, q in word:
        assert stocks[q] == VACANT and stocks[p] != VACANT
        term = swap_term(stocks[p], stocks[q], field.read(p, q))
        field.apply_term(p, q, term)
        stocks[p], stocks[q] = term.left, term.right
        amp *= term.amplitude
        if ticks:
            field.step()
    record = (tuple(sorted((s, x) for s, x in stocks.items() if x != VACANT)),
              tuple(field.read(*e) for e in chart.edges), tuple(field._magnetic[f] for f in chart.faces))
    return record, amp


def overlap_kernels(chart):
    words = XR.route_words()
    a, b = XR.RING[0], XR.RING[2]
    basis = list(product(LABELS, repeat=2))
    out = {}
    for name in ("tree", "ring_cw", "ring_ccw"):
        for ticks in (0, 1):
            ref = {xy: run_word(chart, {a: xy[0], b: xy[1]}, words["reference"], ticks) for xy in basis}
            ex = {xy: run_word(chart, {a: xy[0], b: xy[1]}, words[name], ticks) for xy in basis}
            M = sp.zeros(len(basis))
            for i, xy2 in enumerate(basis):
                for j, xy in enumerate(basis):
                    (r1, a1), (r2, a2) = ref[xy2], ex[xy]
                    if r1 == r2:
                        M[i, j] = sp.conjugate(a1) * a2
            swap_eq = sp.zeros(len(basis))
            for j, (x, y) in enumerate(basis):
                if CHARGE_THIRDS[x] == CHARGE_THIRDS[y]:
                    swap_eq[basis.index((y, x)), j] = 1
            nonzero = [(basis[i], basis[j]) for i in range(len(basis)) for j in range(len(basis)) if M[i, j] != 0]
            label = f"{name}, {'one field update per booking' if ticks else 'field held'}"
            out[label] = {"kernel_equals_swap_restricted_to_equal_charges": M == swap_eq,
                          "nonzero_entries": len(nonzero), "entries": sorted({str(v) for v in M if v != 0}),
                          "lower_lower_coherence": str(M[basis.index((5, 5)), basis.index((5, 5))])}
            if ticks == 1 or name != "tree":
                out[label]["nonzero_at"] = [[list(u), list(x)] for u, x in nonzero]
            if name == "tree" and ticks == 0:
                tree_kernel = M
    return out, tree_kernel, basis


def registered_replay_check(chart):
    """The generalized replay equals the registered replay on the registered weak heralds."""
    words = XR.route_words()
    checks = 0
    for herald in XR.HERALDS:
        stocks, field = XR.prepare(chart, herald)
        start = {XR.RING[0]: stocks[XR.RING[0]], XR.RING[2]: stocks[XR.RING[2]]}
        for name in ("reference", "tree", "ring_cw", "ring_ccw"):
            arm = XR.replay(chart, stocks, field, words[name], 0)
            mine, amp = run_word(chart, start, words[name], 0)
            moving_final = {s: arm.stocks[s] for s in (XR.RING + (XR.SPUR,))}
            mine_final = dict.fromkeys(XR.RING + (XR.SPUR,), VACANT)
            mine_final.update(dict(mine[0]))
            assert moving_final == mine_final and arm.amplitude == amp
            assert tuple(arm.field.read(*e) - field.read(*e) for e in chart.edges) == mine[1]
            checks += 1
    return checks


def coherence_formula(M, basis):
    """c(psi, phi) = <reference arm | exchange arm> on product inputs = sum over charge sectors |<phi_q|psi_q>|^2."""
    psi, phi = sp.symbols('p1:7'), sp.symbols('f1:7')
    vec = sp.Matrix([psi[x - 1] * phi[y - 1] for x, y in basis])
    cvec = sp.Matrix([sp.conjugate(psi[x - 1]) * sp.conjugate(phi[y - 1]) for x, y in basis])
    c = sp.expand((cvec.T * M * vec)[0])
    sectors = {}
    for x in LABELS:
        sectors.setdefault(CHARGE_THIRDS[x], []).append(x)
    pred = sum(sp.expand(sum(sp.conjugate(phi[x - 1]) * psi[x - 1] for x in xs) *
                         sum(sp.conjugate(psi[x - 1]) * phi[x - 1] for x in xs)) for xs in sectors.values())
    assert sp.expand(c - pred) == 0
    e = lambda k: [1 if i == k else 0 for i in range(1, 7)]
    values = {}
    for name, (u, f) in {"lower,lower": (e(5), e(5)), "upper,upper": (e(4), e(4)), "lower,upper": (e(5), e(4)),
                         "double,double": (e(6), e(6)), "lower,double": (e(5), e(6)),
                         "colour1,colour1": (e(1), e(1)), "colour1,colour2": (e(1), e(2))}.items():
        values[name] = str(c.subs(dict(zip(psi, u))).subs(dict(zip(phi, f))))
    return {str(k): v for k, v in sectors.items()}, values


def sign_sources():
    """Where a sign could enter: the weak determinant of the strict write and the oriented collar."""
    det = []
    for left, right in ((DOUBLE, VACANT), (VACANT, DOUBLE)):
        by_collar = {}
        for (coin, contrast, x, y), amp in charged_write(left, right).items():
            by_collar.setdefault((coin, contrast), {})[(x, y)] = amp
        for collar, amps in by_collar.items():
            assert set(amps) == {(WEAK_UP, WEAK_DOWN), (WEAK_DOWN, WEAK_UP)}
            assert amps[(WEAK_UP, WEAK_DOWN)] == -amps[(WEAK_DOWN, WEAK_UP)]
            det.append({"input": [left, right], "collar": list(collar),
                        "amplitudes": {f"{x},{y}": str(a) for (x, y), a in sorted(amps.items())}})
    collars = {}
    for t in repair_terms(DOUBLE, VACANT):
        collars.setdefault(str(t.collar), []).append([t.left, t.right, str(t.amplitude), str(t.flux)])
    load_one_minus_e = [x for x in range(7) if LOAD[x] == 1 and CHARGE_THIRDS[x] == -3]
    return {"strict_write_terms_per_collar": det, "repair_terms_of_double_vacancy_by_collar": collars,
            "load_one_labels_at_charge_minus_e": load_one_minus_e}


def main():
    chart = aperture()
    out = {"release": RELEASE, "release_manifest_sha256": RELEASE_MANIFEST_SHA256, "seed": None,
           "inputs_sha256": {p: hashlib.sha256((ROOT / p).read_bytes()).hexdigest() for p in INPUTS},
           "swap_terms_checked": swap_census(), "material_amplitude_census": amplitude_census(),
           "registered_replay_equivalence_checks": registered_replay_check(chart)}
    out["junction_sites"] = {"ring": list(XR.RING), "spur": XR.SPUR, "sources": [XR.RING[0], XR.RING[2]],
                             "hub": XR.RING[1]}
    kernels, M, basis = overlap_kernels(chart)
    out["ordered_code_basis_inputs"] = len(basis)
    out["overlap_kernels"] = kernels
    sectors, values = coherence_formula(M, basis)
    out["charge_sectors_thirds"] = sectors
    out["tree_field_held_coherence_on_basis_products"] = values
    out["sign_sources"] = sign_sources()
    (HERE / "exchange.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
