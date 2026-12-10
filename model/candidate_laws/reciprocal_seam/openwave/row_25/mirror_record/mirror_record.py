"""Row 25: mirror record of one strict birth under the field's own ticks, and the registered joint meter.

From the RER root (about two minutes):

    python -B model/candidate_laws/reciprocal_seam/openwave/row_25/mirror_record/mirror_record.py --verify

--verify recomputes every number and compares it with mirror-record.json; it writes nothing.
--write regenerates mirror-record.json. --summary prints the tables of the README.

The pre-registration is prereg.json; its SHA-256 is held below. The construction, the mirrors, the analyzers
and the readers of the mirror record are imported from experiments/mirror_birth (common.py, outcome_law.py)
without modification. The registered joint meter is joint_sign_effects of row_04/flux_phase.py.

Process: the registered strict write, then n ticks. One tick multiplies a completed term whose seam flux reads
E thirds of e by exp(-i (h/kappa) E^2 / 2), the electric factor of declaration c4 with h = 1/3 and kappa = 18.
With z = exp(i chi) on the term (lower at A, upper at B), every entry of an outcome law is
a + b cos chi + c sin chi. The coefficients are exact (laws at z = 1, -1, i, checked at z = -i), and chi after
n ticks is an exact rational number of radians.
"""
import sys

sys.dont_write_bytecode = True

import argparse
import json
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
MIRROR_BIRTH = HERE.parents[1] / "experiments" / "mirror_birth"
for _path in (str(ROOT), str(MIRROR_BIRTH)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

import mpmath  # noqa: E402
import sympy as sp  # noqa: E402

import common as C  # noqa: E402  (experiments/mirror_birth)
import outcome_law as O  # noqa: E402  (experiments/mirror_birth)
from common import DOWN, KR, UP, Cx, repair_terms, swap_term  # noqa: E402

if Path(C.__file__).resolve().parent != MIRROR_BIRTH or Path(O.__file__).resolve().parent != MIRROR_BIRTH:
    raise ImportError("Another module named common or outcome_law was imported before the mirror record")
from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS  # noqa: E402
from model.candidate_laws.reciprocal_seam.openwave.receipts import matches  # noqa: E402
from model.candidate_laws.reciprocal_seam.openwave.row_04 import flux_phase as FP  # noqa: E402
from model.candidate_laws.reciprocal_seam.openwave.row_04.address_reference.experiment import (  # noqa: E402
    sign_effects,
)

OUT = HERE / "mirror-record.json"
PREREG = HERE / "prereg.json"
PREREG_SHA256 = "afdd84afbe55cd8aed08ede42241c6a9cb4b678b7209af9918633623afedaf0d"
RELEASE = "20261203-electric-seams-v1"
RS = "model/candidate_laws/reciprocal_seam"
INPUTS = (
    f"{RS}/electric.py",
    "model/experiments/joined_seam/replay.py",
    "model/experiments/joined_seam/current_epoch.py",
    "model/executable_model/carrier.py",
    f"{RS}/coupled/make_tables.py",
    f"{RS}/openwave/experiments/mirror_birth/common.py",
    f"{RS}/openwave/experiments/mirror_birth/outcome_law.py",
    f"{RS}/openwave/experiments/mirror_birth/outcome-law.json",
    f"{RS}/openwave/experiments/mirror_birth/planted-terms.json",
    f"{RS}/openwave/row_04/flux_phase.py",
    f"{RS}/openwave/row_04/free_meter.py",
    f"{RS}/openwave/row_04/address_reference/experiment.py",
    f"{RS}/runs/manifest.json",
)
# The sentences of the specification that the process rests on. The run stops if one is missing.
SPEC_CLAUSES = (
    "The step `h = 1/3`",
    "One field step per comparison round",
    "`exp(−i(h/κ)E_s²/2)`, bridge seams included",
    "`κ = 18` where a number is printed",
    "One tick of an observer is one committed record of that observer.",
)
H_STEP, KAPPA = Fraction(1, 3), 18
TICKS = (0, 1, 2, 3, 6, 12, 24)
FLUXES = (0, 3, -3, 17)
BALANCED = {"DV": Fraction(-3, 2), "VD": Fraction(3, 2)}
OTHER = {"DV": "VD", "VD": "DV"}
MIRRORS = ("mirror x", "mirror y")
PHASES = {"1": None, "-1": Cx(-1), "i": Cx(0, 1), "-i": Cx(0, -1)}
MODES = ("sharp", "matter", "connected")
PORT = 24                                     # index of port-frame analyzer 0 in the menu of 36
NAMED = (1, 4)                                # port-frame analyzers of the named reading, at A and at B
ZERO3 = (KR.zero, KR.zero, KR.zero)
mpmath.mp.dps = 50


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def mp(a):
    """50-digit value of an element of K_R."""
    acc = mpmath.mpf(0)
    for coeff in a.to_list():
        acc = acc * C._THETA + mpmath.mpf(int(coeff.numerator)) / mpmath.mpf(int(coeff.denominator))
    return acc


def number(x):
    return round(float(x), 12)


def text(q):
    return str(Fraction(q))


# ------------------------------------------------------------------ the tick


def term_fluxes(orientation, flux):
    """Seam flux of the two weak orderings of a strict birth, from the registered write."""
    out = {}
    for a, b, f, _, _ in O.birth(orientation, flux):
        out[(a, b)] = Fraction(f)
    require(set(out) == {(UP, DOWN), (DOWN, UP)}, "Unexpected strict terms")
    return out


def chi_per_tick(orientation, flux):
    """Phase of the term (lower at A, upper at B) relative to (upper at A, lower at B) after one tick."""
    fluxes = term_fluxes(orientation, flux)
    return -(H_STEP / KAPPA) * (fluxes[(DOWN, UP)] ** 2 - fluxes[(UP, DOWN)] ** 2) / 2


# ------------------------------------------------------------------ analyzers of the two groups


def native_blocks(proj=None):
    return [{lam: O.weak_block(P) for lam, P in O.spectral(B).items()} for _, B in O.analyzer_menu(proj)]


def mirror_blocks(name, proj=None):
    """Images of the 36 analyzers under the antiunitary code map of a mirror."""
    g, colour, weak = O.CODE_MAP[name]
    require(O.verify_code_map(g, colour, weak, proj), "The code map does not carry the generators")
    out = []
    for index, (label, B) in enumerate(O.analyzer_menu(proj)):
        image = O.reflect(B, colour, weak)
        if label.startswith("port-frame"):
            require(C.meq(image, C.generator(g[index - PORT], proj)), "A port-frame analyzer has another image")
        out.append({lam: O.weak_block(P) for lam, P in O.spectral(image).items()})
    return out


def half_turn_blocks():
    """Images of the 36 analyzers under the unitary code map of the half turn about the electric axis."""
    g = C.HALF_TURN_Z
    require(O.verify_half_turn(g), "The half turn has another code map")
    X = C.block(C.mat([[1, 0, 0], [0, 1, 0], [0, 0, -1]]), C.mat([[1, 0], [0, -1]]))
    out = []
    for index, (label, B) in enumerate(O.analyzer_menu()):
        image = C.mm(X, C.mm(B, C.dag(X)))
        if label.startswith("port-frame"):
            require(C.meq(image, C.generator(g[index - PORT])), "A port-frame analyzer has another image")
        out.append({lam: O.weak_block(P) for lam, P in O.spectral(image).items()})
    return out


# ------------------------------------------------------------------ exact coefficient laws


class Laws:
    """Outcome laws and their coefficients a, b, c, memoized on the distinct weak blocks of the analyzers."""

    def __init__(self):
        self.bank = O.Bank()
        self.memo = {}

    def ids(self, blocks):
        return [self.bank.add(b) for b in blocks]

    def terms(self, key, terms):
        """Register a list of completed terms at the four unit phases on the term (lower at A, upper at B)."""
        for name, phase in PHASES.items():
            self.bank.terms[(key, name)] = [
                (a, b, f, amp * phase if phase is not None and (a, b) == (DOWN, UP) else amp, collar)
                for a, b, f, amp, collar in terms]

    def law(self, key, mode, ua, ub, phase="1"):
        return self.bank.law((key, phase), mode, ua, ub)

    def coefficients(self, key, mode, ua, ub):
        memo_key = (key, mode, ua, ub)
        if memo_key not in self.memo:
            laws = {name: self.law(key, mode, ua, ub, name) for name in PHASES}
            out = {}
            for k in set().union(*laws.values()):
                p1, pm, pi, pmi = (laws[name].get(k, KR.zero) for name in ("1", "-1", "i", "-i"))
                a, b = (p1 + pm) / 2, (p1 - pm) / 2
                c = pi - a
                require(pmi == a - c, "An entry is no first-order trigonometric polynomial in the phase")
                out[k] = (a, b, c)
            self.memo[memo_key] = out
        return self.memo[memo_key]


def exchanged_key(mode):
    """Key of an entry in the copy with the owners exchanged: contrast and flux sign reversed, outcomes swapped."""
    if mode == "sharp":
        return lambda k: ((k[0][0], -k[0][1]), -k[1], k[3], k[2])
    return lambda k: ((k[0][0], -k[0][1]), k[2], k[1])


class Tally:
    """Counts over entries of the differences (Da, Db, Dc) between the two groups."""

    def __init__(self):
        self.entries = self.da = self.db = self.dc = 0
        self.tick0 = self.sine_only = self.reversed_clock = 0
        self.mixed = []                         # entries with Da or Db nonzero, as 50-digit triples
        self.largest_dc = KR.zero

    @staticmethod
    def differences(native, mirror, sign=1, key_map=None):
        """Per entry (Da, Db, Dc, Dc of the reversed-clock arm). `sign`: the copy's own phase is sign * chi
        (seam ends kept: 1; ends exchanged: -1)."""
        if key_map is not None:
            native = {key_map(k): v for k, v in native.items()}
        out = []
        for k in set(native) | set(mirror):
            a, b, c = native.get(k, ZERO3)
            a2, b2, c2 = mirror.get(k, ZERO3)
            out.append((a - a2, b - b2, c - sign * c2, c + sign * c2))
        return out

    def add(self, differences):
        for da, db, dc, dc_reversed in differences:
            self.entries += 1
            self.da += bool(da)
            self.db += bool(db)
            self.dc += bool(dc)
            self.tick0 += bool(da + db)
            if da or db:
                self.mixed.append((mp(da), mp(db), mp(dc)))
            elif dc:
                self.sine_only += 1
            self.reversed_clock += bool(da or db or dc_reversed)
            if dc:
                magnitude = dc if mp(dc) >= 0 else -dc
                if mp(magnitude) > mp(self.largest_dc):
                    self.largest_dc = magnitude

    def differ(self, chi):
        """Entries that differ at phase chi (a Fraction), and how many were decided numerically."""
        if chi == 0:
            return self.tick0, 0
        cos, sin = mpmath.cos(mpmath.mpf(chi.numerator) / chi.denominator), mpmath.sin(
            mpmath.mpf(chi.numerator) / chi.denominator)
        numeric = sum(1 for da, db, dc in self.mixed if abs(da + db * cos + dc * sin) > mpmath.mpf(10) ** -40)
        return self.sine_only + numeric, len(self.mixed)

    def largest(self, chi):
        angle = mpmath.mpf(chi.numerator) / chi.denominator
        cos, sin = mpmath.cos(angle), mpmath.sin(angle)
        best = abs(mp(self.largest_dc) * sin)
        for da, db, dc in self.mixed:
            best = max(best, abs(da + db * cos + dc * sin))
        return number(best)

    def report(self):
        return {"entries": self.entries, "entries_with_Da": self.da, "entries_with_Db": self.db,
                "entries_with_Dc": self.dc, "entries_that_differ_at_phase_0": self.tick0,
                "largest_Dc": C.show(self.largest_dc), "largest_Dc_float": number(mp(self.largest_dc)),
                "reversed_clock_arm_entries_that_differ_at_a_nonzero_phase": self.reversed_clock}


def compare_groups(laws, native_key, mirror_key, mode, un, um, exchanged=False, pairs=None):
    """Tally of group 1 against group 2 over analyzer pairs. Seam ends kept: same preparation key. Ends
    exchanged: the copy holds the other preparation with the owners exchanged, and its own phase is -chi."""
    tally, memo = Tally(), {}
    key_map = exchanged_key(mode) if exchanged else None
    for a, b in pairs or product(range(36), repeat=2):
        ids = (un[a], un[b], um[b], um[a]) if exchanged else (un[a], un[b], um[a], um[b])
        if ids not in memo:
            memo[ids] = Tally.differences(laws.coefficients(native_key, mode, ids[0], ids[1]),
                                          laws.coefficients(mirror_key, mode, ids[2], ids[3]),
                                          -1 if exchanged else 1, key_map)
        tally.add(memo[ids])
    return tally


def static_counts(laws, native_key, mirror_key, mode, un, um):
    """Entries and differing entries at phase 0 with the seam ends kept, counted as the mirror record counts."""
    entries = differ = 0
    for a, b in product(range(36), repeat=2):
        n, d = O.compare(laws.law(native_key, mode, un[a], un[b]), laws.law(mirror_key, mode, um[a], um[b]))
        entries += n
        differ += d
    return entries, differ


# ------------------------------------------------------------------ the registered joint meter R


def joint_effects(single, residual, charges):
    """The lines of flux_phase.joint_sign_effects, with the single-owner effects as an argument."""
    size = len(charges)
    labels = []
    for left, right in product(range(size), repeat=2):
        label = (left, right, charges[left] - residual[0])
        if FP.gauss_residual(label, charges) == residual:
            labels.append(label)
    indices = [left * size + right for left, right, _ in labels]
    readings = {}
    for axis, (minus, _, plus) in single.items():
        opposite = sp.kronecker_product(minus, plus) + sp.kronecker_product(plus, minus)
        equal = sp.kronecker_product(minus, minus) + sp.kronecker_product(plus, plus)
        opposite, equal = opposite.extract(indices, indices), equal.extract(indices, indices)
        readings[axis] = {"opposite": opposite, "equal": equal,
                          "outside_weak": sp.eye(len(labels)) - opposite - equal}
    return labels, readings


def stock_map(name):
    """The code map of a mirror on the seven stock labels: vacancy, colour block, weak block, and the double
    with the determinant of the weak block."""
    _, colour, weak = O.CODE_MAP[name]
    X = sp.zeros(7)
    X[0, 0] = 1
    for i in range(3):
        for j in range(3):
            X[1 + i, 1 + j] = sp.nsimplify(complex(colour[i][j]).real)
    for i in range(2):
        for j in range(2):
            X[4 + i, 4 + j] = sp.nsimplify(complex(weak[i][j]).real)
    X[6, 6] = X[4:6, 4:6].det()
    require(X * X.T == sp.eye(7), "The stock map is no real orthogonal matrix")
    return X


def registered_meter():
    """Reader R in group 1 and in the mirror copy with the seam ends kept, on both preparations."""
    single = sign_effects()
    planted = {"1": sp.Integer(1), "-1": sp.Integer(-1), "i": sp.I, "-i": -sp.I,
               "pi/6": sp.sqrt(3) / 2 + sp.I / 2}
    out = {"preparations": {}}
    for orientation, left, right in (("DV", FP.DOUBLE, FP.VACANT), ("VD", FP.VACANT, FP.DOUBLE)):
        residual = FP.gauss_residual((left, right, 0), CHARGE_THIRDS)
        labels, native = joint_effects(single, residual, CHARGE_THIRDS)
        registered_labels, registered = FP.joint_sign_effects(residual, CHARGE_THIRDS)
        require(labels == registered_labels and all(native[x][o] == registered[x][o] for x in native
                                                    for o in native[x]), "Reader R differs from flux_phase.py")
        positions = {label: index for index, label in enumerate(labels)}

        def density(z):
            columns = {}
            for term in repair_terms(left, right, 0):
                column = columns.setdefault(term.collar, sp.zeros(len(labels), 1))
                amplitude = term.amplitude * (z if (term.left, term.right) == (DOWN, UP) else 1)
                column[positions[(term.left, term.right, term.flux)]] += amplitude
            return sum((column * column.H for column in columns.values()), sp.zeros(len(labels)))

        def read(effects, z):
            rho = density(z)
            return {axis: {o: sp.simplify(sp.expand((effect * rho).trace())) for o, effect in outcomes.items()}
                    for axis, outcomes in effects.items()}

        base = read(native, planted["1"])
        reversed_phase = read(native, planted["-1"])
        require([str(base[x]["opposite"]) for x in "XYZ"] == ["1", "1", "1"]
                and [str(reversed_phase[x]["opposite"]) for x in "XYZ"] == ["0", "0", "1"],
                "Reader R does not return the registered replay")
        quarter, back = read(native, planted["i"]), read(native, planted["-i"])
        coefficients = {}
        for axis in "XYZ":
            for outcome in ("opposite", "equal", "outside_weak"):
                a = (base[axis][outcome] + reversed_phase[axis][outcome]) / 2
                b = (base[axis][outcome] - reversed_phase[axis][outcome]) / 2
                c = quarter[axis][outcome] - a
                require(sp.simplify(back[axis][outcome] - (a - c)) == 0, "Reader R is no first-order polynomial")
                coefficients[f"{axis} {outcome}"] = [str(a), str(b), str(c)]
        row = {"a_b_c_of_a_plus_b_cos_chi_plus_c_sin_chi": coefficients, "mirrors": {}}
        for name in MIRRORS:
            X = stock_map(name)
            reflected = {axis: [X * effect.conjugate() * X.T for effect in meters] for axis, meters in single.items()}
            _, mirror = joint_effects(reflected, residual, CHARGE_THIRDS)
            same = all((mirror[x][o] - native[x][o]).applyfunc(sp.expand) == sp.zeros(len(labels)) for x in native
                       for o in native[x])
            readings = differ = 0
            for z in ("pi/6", "i"):
                ours, theirs = read(native, planted[z]), read(mirror, planted[z])
                for axis in "XYZ":
                    for outcome in ours[axis]:
                        readings += 1
                        differ += sp.simplify(ours[axis][outcome] - theirs[axis][outcome]) != 0
            row["mirrors"][name] = {"joint_effects_of_the_copy_equal_the_native_effects": bool(same),
                                    "planted_phase_readings_compared": readings,
                                    "planted_phase_readings_that_differ": int(differ)}
        planted_sixth = read(native, planted["pi/6"])
        row["opposite_signs_X_Y_Z_at_chi_pi_over_6"] = [str(planted_sixth[x]["opposite"]) for x in "XYZ"]
        out["preparations"][orientation] = row
    cos_only = all(row["a_b_c_of_a_plus_b_cos_chi_plus_c_sin_chi"][k][2] == "0"
                   for row in out["preparations"].values() for k in row["a_b_c_of_a_plus_b_cos_chi_plus_c_sin_chi"])
    blind = all(m["planted_phase_readings_that_differ"] == 0
                for row in out["preparations"].values() for m in row["mirrors"].values())
    out["every_reading_is_even_in_chi"] = cos_only
    out["positive_control_passes"] = not blind
    chi1 = chi_per_tick("DV", 0)
    table = out["preparations"]["DV"]["a_b_c_of_a_plus_b_cos_chi_plus_c_sin_chi"]

    def value(axis, n):
        a, b, c = (mpmath.mpf(Fraction(x).numerator) / Fraction(x).denominator for x in table[f"{axis} opposite"])
        angle = mpmath.mpf(n) * chi1.numerator / chi1.denominator
        return number(a + b * mpmath.cos(angle) + c * mpmath.sin(angle))
    out["ticks_double_at_A_flux_0_opposite_signs_in_both_groups"] = [
        {"tick": n, "X": value("X", n), "Y": value("Y", n), "Z": value("Z", n)} for n in TICKS]
    return out


# ------------------------------------------------------------------ the report


def fold(coefficients, lam=-1, mu=-1):
    """Coefficients of the outcome (lam at A, mu at B), summed over the collar."""
    out = [KR.zero, KR.zero, KR.zero]
    for (_, l, m), triple in coefficients.items():
        if (l, m) == (lam, mu):
            out = [x + y for x, y in zip(out, triple)]
    return out


def at(triple, chi, sign=1):
    angle = mpmath.mpf(chi.numerator) / chi.denominator
    return mp(triple[0]) + mp(triple[1]) * mpmath.cos(angle) + sign * mp(triple[2]) * mpmath.sin(angle)


def report():
    require(digest(PREREG) == PREREG_SHA256, "The pre-registration text changed")
    spec = (ROOT / RS / "SPEC.md").read_text(encoding="utf-8")
    require(all(clause in spec for clause in SPEC_CLAUSES),
            "The specification lacks a clause of c2 to c6 that the process rests on")
    filed = json.loads((MIRROR_BIRTH / "outcome-law.json").read_text())
    planted_filed = json.loads((MIRROR_BIRTH / "planted-terms.json").read_text())

    laws = Laws()
    for orientation in ("DV", "VD"):
        laws.terms(orientation, O.birth(orientation))
    native = native_blocks()
    un = laws.ids(native)
    mirrors = {name: mirror_blocks(name) for name in MIRRORS}
    um = {name: laws.ids(blocks) for name, blocks in mirrors.items()}

    # ---- the phase per tick
    phase = {"h": text(H_STEP), "kappa": KAPPA, "phase_per_tick_radians": {}}
    for orientation in ("DV", "VD"):
        row = {str(f): text(chi_per_tick(orientation, f)) for f in FLUXES}
        row["balanced " + text(BALANCED[orientation])] = text(chi_per_tick(orientation, BALANCED[orientation]))
        phase["phase_per_tick_radians"][orientation] = row
        for f in (*FLUXES, BALANCED[orientation]):
            require(chi_per_tick(OTHER[orientation], -f) == -chi_per_tick(orientation, f),
                    "The copy with the owners exchanged carries another phase")
    require(chi_per_tick("DV", 0) == Fraction(1, 12) and chi_per_tick("DV", BALANCED["DV"]) == 0,
            "The tick phase differs from n (3 + 2f) / 36")

    # ---- I1: tick 0 reproduces the mirror record
    i1 = {"rows": [], "filed_ends_kept_entries": {"sharp": 12544, "matter": 9952, "connected": 9848}}
    filed_rows = {(name, c["preparation"], c["reader"]): c
                  for name in MIRRORS for c in filed["1_static_record"][name]["comparisons"]}
    i1_pass = True
    for name in MIRRORS:
        for orientation in ("DV", "VD"):
            for mode in MODES:
                entries, differ = static_counts(laws, orientation, orientation, mode, un, um[name])
                exchanged = compare_groups(laws, orientation, OTHER[orientation], mode, un, um[name], True)
                row = filed_rows[(name, orientation, mode)]
                ok = (differ == 0 and exchanged.tick0 == 0 and entries == row["ends_kept_entries"]
                      and entries == i1["filed_ends_kept_entries"][mode])
                i1_pass &= ok
                i1["rows"].append({"mirror": name, "preparation": orientation, "reader": mode,
                                   "ends_kept_entries": entries, "ends_kept_entries_that_differ": differ,
                                   "ends_exchanged_entries_that_differ": exchanged.tick0})
    i1["pass"] = bool(i1_pass)

    # ---- I2: the decomposition returns the filed planted phase
    sixth = Cx(C.T3 / 2, KR.one / 2)
    laws.bank.terms[("DV pi/6", "1")] = O.birth("DV", phase=sixth)
    cos6, sin6 = C.T3 / 2, KR.one / 2
    entries = differ = mismatch = 0
    largest = mpmath.mpf(0)
    for a, b in product(range(36), repeat=2):
        pair = {}
        for group, ids in (("native", un), ("mirror", um["mirror x"])):
            direct = laws.law("DV pi/6", "connected", ids[a], ids[b])
            rebuilt = {k: v[0] + v[1] * cos6 + v[2] * sin6
                       for k, v in laws.coefficients("DV", "connected", ids[a], ids[b]).items()}
            mismatch += sum(1 for k in set(direct) | set(rebuilt)
                            if direct.get(k, KR.zero) != rebuilt.get(k, KR.zero))
            pair[group] = direct
        n, d = O.compare(pair["native"], pair["mirror"])
        entries += n
        differ += d
        for k in set(pair["native"]) | set(pair["mirror"]):
            largest = max(largest, abs(mp(pair["native"].get(k, KR.zero) - pair["mirror"].get(k, KR.zero))))
    filed_c2 = filed["4_controls"]["C2_planted_phase"]["chi = pi/6"]["connected"]
    i2 = {"entries": entries, "entries_that_differ": differ, "largest_difference": number(largest),
          "entries_where_the_decomposition_differs_from_the_direct_law": mismatch,
          "filed": {k: filed_c2[k] for k in ("entries", "entries_that_differ", "largest_difference")}}
    i2["pass"] = bool(mismatch == 0 and entries == filed_c2["entries"] == 9952
                      and differ == filed_c2["entries_that_differ"] == 1104
                      and number(largest) == filed_c2["largest_difference"] == 0.125)

    # ---- I3: a weakened mirror arm is flagged
    weakened = list(mirrors["mirror x"])
    weakened[PORT + 1], weakened[PORT + 5] = weakened[PORT + 5], weakened[PORT + 1]
    uw = laws.ids(weakened)
    entries, differ = static_counts(laws, "DV", "DV", "connected", un, uw)
    filed_p3 = planted_filed["mirror x"]["P3_images_of_port_frame_1_and_5_exchanged"]["connected"]
    i3 = {"entries": entries, "entries_that_differ": differ, "filed": filed_p3,
          "pass": bool(entries == filed_p3["entries"] == 9864 and differ == filed_p3["entries_that_differ"] == 896)}

    # ---- I4: a proper relabelling reads no difference
    uh = laws.ids(half_turn_blocks())
    half = compare_groups(laws, "DV", "DV", "connected", un, uh)
    i4 = {**half.report(), "pass": bool(half.da == half.db == half.dc == 0)}

    # ---- the two groups on the three readers
    tallies, coefficient_rows = {}, []
    for name in MIRRORS:
        for orientation in ("DV", "VD"):
            for mode in MODES:
                for exchanged in (False, True):
                    key = (name, orientation, mode, exchanged)
                    tallies[key] = compare_groups(laws, orientation, OTHER[orientation] if exchanged else orientation,
                                                  mode, un, um[name], exchanged)
                    coefficient_rows.append({"mirror": name, "preparation": orientation, "reader": mode,
                                             "end_class": "ends exchanged" if exchanged else "ends kept",
                                             **tallies[key].report()})

    def over(mode, pick):
        return [pick(t) for (name, orientation, m, exchanged), t in tallies.items() if m == mode]

    # ---- ticks on reader M
    tick_rows, any_difference, numeric_decisions = [], False, 0
    for orientation in ("DV", "VD"):
        for f in FLUXES:
            chi1 = chi_per_tick(orientation, f)
            for n in TICKS:
                chi = n * chi1
                angle = mpmath.mpf(chi.numerator) / chi.denominator
                row = {"preparation": orientation, "incident_flux_thirds": f, "tick": n, "chi_radians": text(chi),
                       "sin_chi": number(mpmath.sin(angle)), "cos_chi": number(mpmath.cos(angle))}
                for name in MIRRORS:
                    for exchanged in (False, True):
                        tally = tallies[(name, orientation, "connected", exchanged)]
                        differ, numeric = tally.differ(chi)
                        numeric_decisions += numeric
                        any_difference |= n >= 1 and differ > 0
                        label = f"{name}, {'ends exchanged' if exchanged else 'ends kept'}"
                        row[label] = {"entries_that_differ": differ, "largest_difference": tally.largest(chi)}
                tick_rows.append(row)

    # ---- the named reading and the port-frame pairs (mirror x, double at A, ends kept, reader M)
    g = O.CODE_MAP["mirror x"][0]
    a, b = PORT + NAMED[0], PORT + NAMED[1]
    ours = fold(laws.coefficients("DV", "connected", un[a], un[b]))
    theirs = fold(laws.coefficients("DV", "connected", um["mirror x"][a], um["mirror x"][b]))
    chi1 = chi_per_tick("DV", 0)
    named = {"group_1": f"port-frame {NAMED[0]} at A and {NAMED[1]} at B, both weak lines click",
             "group_2": f"port-frame {g[NAMED[0]]} at A and {g[NAMED[1]]} at B, both weak lines click",
             "group_1_a_b_c": [C.show(x) for x in ours], "group_2_a_b_c": [C.show(x) for x in theirs],
             "ticks": [{"tick": n, "chi_radians": text(n * chi1), "group_1": number(at(ours, n * chi1)),
                        "group_2": number(at(theirs, n * chi1)),
                        "group_2_reversed_clock": number(at(theirs, n * chi1, -1))} for n in TICKS]}
    port_pairs = [(PORT + p, PORT + q) for p in range(12) for q in range(12)]
    both, settings = {}, 0
    largest_both = mpmath.mpf(0)
    for p in range(12):
        for q in range(12):
            mine = fold(laws.coefficients("DV", "connected", un[PORT + p], un[PORT + q]))
            other = fold(laws.coefficients("DV", "connected", um["mirror x"][PORT + p], um["mirror x"][PORT + q]))
            require(mine[0] == other[0] and mine[1] == other[1], "A port-frame pair differs at phase 0 or pi")
            both[(p, q)] = mine[2] - other[2]
            settings += bool(both[(p, q)])
            largest_both = max(largest_both, abs(mp(both[(p, q)])))
    port_frames = {"port_frame_pairs": 144, "pairs_whose_both_lines_reading_differs_at_a_nonzero_phase": settings,
                   "largest_Dc_of_the_both_lines_reading": number(largest_both),
                   "largest_difference_of_the_both_lines_reading_by_tick":
                       [{"tick": n, "largest_difference":
                           number(largest_both * abs(mpmath.sin(mpmath.mpf(n) * chi1.numerator / chi1.denominator)))}
                        for n in TICKS]}
    port_tally = compare_groups(laws, "DV", "DV", "connected", un, um["mirror x"], False, port_pairs)

    # ---- K1 to K5
    k1 = {"entries_with_b_or_c_nonzero_in_either_group": 0, "entries_that_differ_at_any_tick": 0}
    for (name, orientation, mode, exchanged), tally in tallies.items():
        if mode in ("sharp", "matter"):
            k1["entries_that_differ_at_any_tick"] += tally.tick0 + tally.sine_only + len(tally.mixed)
    for orientation in ("DV", "VD"):
        for mode in ("sharp", "matter"):
            for ids in (un, *um.values()):
                for a, b in product(sorted(set(ids)), repeat=2):
                    k1["entries_with_b_or_c_nonzero_in_either_group"] += sum(
                        1 for v in laws.coefficients(orientation, mode, a, b).values() if v[1] or v[2])
    k1["pass"] = k1 == {"entries_with_b_or_c_nonzero_in_either_group": 0, "entries_that_differ_at_any_tick": 0}

    k2 = {"rows": []}
    for orientation in ("DV", "VD"):
        f = BALANCED[orientation]
        fluxes = term_fluxes(orientation, f)
        differ = sum(tallies[(name, orientation, "connected", exchanged)].differ(n * chi_per_tick(orientation, f))[0]
                     for name in MIRRORS for exchanged in (False, True) for n in TICKS)
        k2["rows"].append({"preparation": orientation, "incident_flux_thirds": text(f),
                           "flux_of_the_two_placements": sorted(text(x) for x in fluxes.values()),
                           "phase_per_tick": text(chi_per_tick(orientation, f)),
                           "entries_that_differ_summed_over_ticks_mirrors_and_end_classes": differ})
    k2["pass"] = all(r["entries_that_differ_summed_over_ticks_mirrors_and_end_classes"] == 0 for r in k2["rows"])

    k3 = {"reversed_clock_arm_entries_that_differ_at_a_nonzero_phase":
          sum(over("connected", lambda t: t.reversed_clock)),
          "mirror_arm_entries_that_differ_at_a_nonzero_phase": sum(over("connected", lambda t: t.sine_only))}
    k3["pass"] = k3["reversed_clock_arm_entries_that_differ_at_a_nonzero_phase"] == 0

    singles = {"quiet service on (upper at A, lower at B)": repair_terms(UP, DOWN, 0),
               "quiet service on (lower at A, upper at B)": repair_terms(DOWN, UP, 0),
               "booked exchange of (upper at A, lower at B)": (swap_term(UP, DOWN, 0),)}
    k4 = {"processes": {}}
    k4_pass = True
    for label, written in singles.items():
        require(len(written) == 1, "A control process has more than one completed term")
        t = written[0]
        # the n ticks multiply the one term by a unit phase; it is planted here on the whole term
        for name, z in PHASES.items():
            laws.bank.terms[(label, name)] = [(t.left, t.right, t.flux, C.cx(t.amplitude) * (z or Cx(1)), t.collar)]
        row = {"completed_terms": 1, "stocks_after": [t.left, t.right], "outward_flux_of_A_thirds": t.flux}
        phase_dependent = differ = flagged = 0
        for mode in MODES:
            for name in MIRRORS:
                tally = compare_groups(laws, label, label, mode, un, um[name])
                differ += tally.tick0 + tally.sine_only + len(tally.mixed)
            phase_dependent += sum(1 for a, b in product(sorted(set(un)), repeat=2)
                                   for v in laws.coefficients(label, mode, a, b).values() if v[1] or v[2])
            flagged += compare_groups(laws, label, label, mode, un, uw).tick0
        row.update({"entries_that_depend_on_the_tick": phase_dependent,
                    "entries_that_differ_at_any_tick_both_mirrors_three_readers": differ,
                    "weakened_arm_entries_that_differ_three_readers": flagged})
        k4_pass &= phase_dependent == 0 and differ == 0 and flagged > 0
        k4["processes"][label] = row
    k4["pass"] = bool(k4_pass)

    registered_dc = {}
    for p in range(12):
        for q in range(12):
            mine = laws.coefficients("DV", "connected", un[PORT + p], un[PORT + q])
            other = laws.coefficients("DV", "connected", um["mirror x"][PORT + p], um["mirror x"][PORT + q])
            for k in set(mine) | set(other):
                registered_dc[(p, q, k)] = mine.get(k, ZERO3)[2] - other.get(k, ZERO3)[2]
    k5 = {}
    for label, proj in (("conjugate_projectors", C.law_frames(conjugate=True)),
                        ("exchanged_frames", C.law_frames(exchange=True))):
        changed = Laws()
        changed.terms("DV", O.birth("DV"))
        cn, cm = changed.ids(native_blocks(proj)), changed.ids(mirror_blocks("mirror x", proj))
        counts = {"entries": 0, "Da_or_Db_nonzero": 0, "Dc_nonzero": 0, "Dc_equal_to_registered": 0,
                  "Dc_exact_negative_of_registered": 0, "Dc_other": 0, "zero_in_both": 0}
        for p in range(12):
            for q in range(12):
                mine = changed.coefficients("DV", "connected", cn[PORT + p], cn[PORT + q])
                other = changed.coefficients("DV", "connected", cm[PORT + p], cm[PORT + q])
                for k in set(mine) | set(other) | {key[2] for key in registered_dc if key[:2] == (p, q)}:
                    a1, b1, c1 = mine.get(k, ZERO3)
                    a2, b2, c2 = other.get(k, ZERO3)
                    dc, reference = c1 - c2, registered_dc.get((p, q, k), KR.zero)
                    counts["entries"] += 1
                    counts["Da_or_Db_nonzero"] += bool(a1 - a2 or b1 - b2)
                    counts["Dc_nonzero"] += bool(dc)
                    if not dc and not reference:
                        counts["zero_in_both"] += 1
                    elif dc == reference:
                        counts["Dc_equal_to_registered"] += 1
                    elif dc == -reference:
                        counts["Dc_exact_negative_of_registered"] += 1
                    else:
                        counts["Dc_other"] += 1
        k5[label] = counts
    k5["registered_law_entries_with_Dc"] = sum(1 for v in registered_dc.values() if v)
    conj = k5["conjugate_projectors"]
    k5["pass"] = bool(conj["Da_or_Db_nonzero"] == 0 and conj["Dc_equal_to_registered"] == 0 and conj["Dc_other"] == 0
                      and conj["Dc_exact_negative_of_registered"] == k5["registered_law_entries_with_Dc"] > 0)

    reader_r = registered_meter()

    # ---- verdict and grade rule, as fixed in prereg.json
    checks = {"I1": i1["pass"], "I2": i2["pass"], "I3": i3["pass"], "I4": i4["pass"]}
    verdict = "VOID" if not all(checks.values()) else ("ODD" if any_difference else "EVEN")
    write_itself = {
        "entries_that_differ_at_tick_0": sum(t.tick0 for t in tallies.values()),
        "entries_that_differ_at_the_balanced_flux": sum(
            r["entries_that_differ_summed_over_ticks_mirrors_and_end_classes"] for r in k2["rows"])}
    partial = verdict == "ODD" and any(write_itself.values())
    grade = {"reading_of_the_weak_write_itself": write_itself,
             "proposed_local_grade": "Partial" if partial else "Open",
             "expected_openwave_mark": "🚧"}

    return {
        "experiment": "Row 25: mirror record of one strict birth under the field's own ticks, and the registered joint meter",
        "release": RELEASE,
        "prereg_sha256": PREREG_SHA256,
        "inputs_sha256": {path: digest(ROOT / path) for path in INPUTS},
        "specification_clauses_found": list(SPEC_CLAUSES),
        "construction": "two owners, one seam; registered strict write; n ticks of the electric factor of c4",
        "menus": {"ticks": list(TICKS), "incident_flux_thirds": list(FLUXES),
                  "balanced_flux_thirds": {k: text(v) for k, v in BALANCED.items()}, "mirrors": list(MIRRORS)},
        "phase": phase,
        "distinct_weak_blocks_among_the_analyzers": len(laws.bank.unique),
        "instrument_checks": {"I1_tick_0_reproduces_the_mirror_record": i1,
                              "I2_decomposition_returns_the_filed_planted_phase": i2,
                              "I3_weakened_mirror_arm_is_flagged": i3,
                              "I4_proper_half_turn_reads_no_difference": i4},
        "groups_compared": coefficient_rows,
        "numeric_decisions": numeric_decisions,
        "ticks_reader_M_summary": {
            "cells_with_a_tick_of_at_least_1": sum(1 for row in tick_rows if row["tick"] >= 1
                                                   for key in row if key.startswith("mirror")),
            "differing_entries_in_those_cells": sorted({row[key]["entries_that_differ"] for row in tick_rows
                                                        if row["tick"] >= 1 for key in row
                                                        if key.startswith("mirror")})},
        "ticks_reader_M": tick_rows,
        "named_reading": named,
        "port_frame_pairs_mirror_x_double_at_A": {**port_frames, **port_tally.report()},
        "controls": {"K1_readers_that_resolve_no_phase": k1, "K2_balanced_flux": k2,
                     "K3_reversed_clock_arm": k3, "K4_one_term_processes": k4, "K5_changed_laws": k5,
                     "K6_registered_meter_positive_control": {
                         "positive_control_passes": reader_r["positive_control_passes"],
                         "recorded_as": "blind to a reflection" if not reader_r["positive_control_passes"]
                         else "resolves a reflection-odd phase"}},
        "reader_R": reader_r,
        "instrument_checks_pass": checks,
        "verdict": verdict,
        "grade_rule": grade,
    }


def dumps(result):
    return json.dumps(result, indent=1, ensure_ascii=False)


def summary(result):
    lines = [f"verdict {result['verdict']}; proposed local grade {result['grade_rule']['proposed_local_grade']}; "
             f"expected mark {result['grade_rule']['expected_openwave_mark']}", "",
             "| Mirror | Preparation | Reader | End class | Entries | Da | Db | Dc | Largest Dc | Reversed clock |",
             "| --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: |"]
    for r in result["groups_compared"]:
        lines.append(f"| {r['mirror']} | {r['preparation']} | {r['reader']} | {r['end_class']} | {r['entries']} | "
                     f"{r['entries_with_Da']} | {r['entries_with_Db']} | {r['entries_with_Dc']} | {r['largest_Dc']} | "
                     f"{r['reversed_clock_arm_entries_that_differ_at_a_nonzero_phase']} |")
    lines += ["", "| Tick | chi | Group 1 | Group 2 | Group 2, reversed clock |", "| ---: | --- | ---: | ---: | ---: |"]
    for r in result["named_reading"]["ticks"]:
        lines.append(f"| {r['tick']} | {r['chi_radians']} | {r['group_1']:.6f} | {r['group_2']:.6f} | "
                     f"{r['group_2_reversed_clock']:.6f} |")
    return "\n".join(lines)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    choice = cli.add_mutually_exclusive_group(required=True)
    choice.add_argument("--write", action="store_true")
    choice.add_argument("--verify", action="store_true")
    choice.add_argument("--summary", action="store_true")
    args = cli.parse_args()
    result = report()
    if args.summary:
        print(summary(result))
        return
    if args.write:
        OUT.write_text(dumps(result) + "\n", encoding="utf-8")
    require(matches(OUT, json.loads(dumps(result))), "Different mirror record")
    print(f"{'Wrote' if args.write else 'Verified'} the pre-registered verdict: {result['verdict']}. "
          f"The record proposes {result['grade_rule']['proposed_local_grade']}, expected mark "
          f"{result['grade_rule']['expected_openwave_mark']}.")


if __name__ == "__main__":
    main()
