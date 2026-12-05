"""E06, link 5 of row 06: the sky turn at fixed charge. First method, exact arithmetic. Writes sky-turn.json.

    python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/sky_turn/sky_turn.py

The tested operation is the booked transport of the stocks of one cell by a proper port map g: the registered word
compile_rotation(G_cell, g, 0) (row 2) of booked full exchanges, each applied by the registered swap_term and
ElectricField.apply_term. It moves the stock at each of the twelve ports of R's cell to the port the map names and
writes the moved charge on the flux of the 30 internal seams. It is the registered implementation of a coordinate
turn. No port pulse acts on the code. R's analyzers and the parked arm stay fixed in readings (a), (b) and (b');
R's labelling enters only in the covariant filters of reading (d) and as the compensator phases of control C3.

Parts: 1 the operation on every sharp charge -e record of one cell (address, amplitude, code labels, closed cut,
flux); 2 words that are the identity port map (opposite orders of perpendicular half-turns, the certificate word of
the central element, and three readings that are unable to fail: two half-turns about one axis, full turns about
one axis, the k-series from the arrival port); 3 census of the address record, a diagnostic of the address register
under the field-held reader; 4 readings (a) and (b) on address doublets; 5 filter phases (d) on covariant families
of rank-one address filters, and the loop phases (e); 6 the 43-unit chamber; 7 controls C1 (planted type 2), C2
(declared weak lift), C3 (planted unit of face flux, through the booked words alone and with compensator phases that
R applies, a commissioned operation); 8 reader checks: which readings register a planted link sign and a truncated
word. Needs NetworkX (the registered route compiler of row 2 imports it), NumPy and SymPy.
"""
import gzip
import hashlib
import json
import os
import sys
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from re import findall

HERE = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
assert (ROOT / "model/candidate_laws/reciprocal_seam/electric.py").is_file(), "set RER_ROOT to the repository root"
SPIN_RECORD = ROOT / "model/candidate_laws/reciprocal_seam/openwave/premises/spin_and_exchange"
for p in (SPIN_RECORD, HERE, ROOT):
    sys.path.insert(0, str(p))

import networkx as nx  # noqa: E402
import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402

import lifts as L  # noqa: E402  (premises/spin_and_exchange: the 120 exact lifts of the certificate words)
from cyc20 import C, I as IM, LEN_V, LEN_W, OMEGA, ONE, SQRT5, ZERO, phase_exponent, q5, selftest  # noqa: E402
from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, ElectricField, swap_term  # noqa: E402
from model.candidate_laws.reciprocal_seam.openwave.row_02.compact_lepton_tag import compile_rotation, enact  # noqa: E402
from model.candidate_laws.reciprocal_seam_history.inputs import TILE, tile_bytes  # noqa: E402
from model.executable_model.carrier import CELL_SEAMS, cell  # noqa: E402
from model.experiments.joined_seam.replay import DOUBLE, KAPPA, VACANT, WEAK_DOWN, WEAK_UP  # noqa: E402

RELEASE = "20261203-electric-seams-v1"
MANIFEST_SHA256 = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
RS = "model/candidate_laws/reciprocal_seam/"
DECISION = RS + "openwave/row_02/defect_comparison/electron_decision/"
TILE_PATH = RS + "openwave/row_12/submission_preparation/source/compact-cells.json.gz"
assert (ROOT / TILE_PATH).resolve() == TILE.resolve()
INPUTS = [RS + "coupled/gauge/atomic-rechart.json", RS + "electric.py", RS + "coupled/make_tables.py",
          RS + "openwave/row_02/compact_lepton_tag.py", "model/executable_model/carrier.py",
          "model/experiments/joined_seam/current_epoch.py", "model/experiments/joined_seam/replay.py",
          RS + "openwave/premises/spin_and_exchange/lifts.py", DECISION + "chamber.json",
          DECISION + "spin_measurement/weak-lift.json", DECISION + "spin_measurement/radial.json",
          DECISION + "spin_measurement/orbital.json", DECISION + "spin_measurement/transport.json",
          TILE_PATH, "Lean/SourceLaw/MagneticVacancy.lean"]
FOOTPRINT, SOURCE, RECEIVER, ARRIVAL = 4293383343, 1431127786, 1431127787, 1
REF = 15
IDENT = tuple(range(12))


# ---------------------------------------------------------------- small exact helpers
def conv(x):
    """Exact element of Q(sqrt5, i) (sympy) -> C."""
    s, j = sp.symbols("s j")
    poly = sp.Poly(sp.expand(sp.sympify(x)).xreplace({L.S5: s, sp.I: j}), s, j)
    acc = [F(0)] * 4
    for (ds, dj), c in poly.terms():
        acc[2 * (dj % 2) + ds % 2] += F(int(c.p), int(c.q)) * 5 ** (ds // 2) * (-1) ** (dj // 2)
    return q5(acc[0], acc[1]) + IM * q5(acc[2], acc[3])


def mat2(m):
    return [[conv(m[i, k]) for k in range(2)] for i in range(2)]


def mm(a, b):
    return [[sum((a[i][k] * b[k][j] for k in range(len(b))), ZERO) for j in range(len(b[0]))] for i in range(len(a))]


def dag(a):
    return [[a[j][i].conj() for j in range(len(a))] for i in range(len(a[0]))]


def mpow(a, k):
    out = [[ONE if i == j else ZERO for j in range(len(a))] for i in range(len(a))]
    for _ in range(k):
        out = mm(a, out)
    return out


def scal(a, s):
    return [[x * s for x in row] for row in a]


def eqm(a, b):
    return all(x == y for ra, rb in zip(a, b) for x, y in zip(ra, rb))


def inner(a, b):
    return sum((x.conj() * y for x, y in zip(a, b)), ZERO)


def re(x):
    return (x + x.conj()) * F(1, 2)


def absq(x):
    return x * x.conj()


def perm_apply(g, vec):
    out = [ZERO] * 12
    for p in range(12):
        out[g[p]] = vec[p]
    return out


def compose(g, h):
    """First h, then g."""
    return tuple(g[h[p]] for p in range(12))


def order(g):
    x, n = g, 1
    while x != IDENT:
        x, n = compose(g, x), n + 1
    return n


def frac_rank(rows):
    A = [[F(x) for x in r] for r in rows]
    rank, ncol = 0, len(A[0])
    for col in range(ncol):
        piv = next((r for r in range(rank, len(A)) if A[r][col]), None)
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        d = A[rank][col]
        A[rank] = [x / d for x in A[rank]]
        for r in range(len(A)):
            if r != rank and A[r][col]:
                f = A[r][col]
                A[r] = [x - f * y for x, y in zip(A[r], A[rank])]
        rank += 1
        if rank == len(A):
            break
    return rank


def frac_nullspace(rows, n):
    A = [[F(x) for x in r] for r in rows]
    piv_cols, rank = [], 0
    for col in range(n):
        piv = next((r for r in range(rank, len(A)) if A[r][col]), None)
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        d = A[rank][col]
        A[rank] = [x / d for x in A[rank]]
        for r in range(len(A)):
            if r != rank and A[r][col]:
                f = A[r][col]
                A[r] = [x - f * y for x, y in zip(A[r], A[rank])]
        piv_cols.append(col)
        rank += 1
    out = []
    for free in (c for c in range(n) if c not in piv_cols):
        x = [F(0)] * n
        x[free] = F(1)
        for r, pc in enumerate(piv_cols):
            x[pc] = -A[r][free]
        out.append(x)
    return out


def text(x):
    return x.text()


def sha(path):
    return hashlib.sha256((ROOT / path).read_bytes()).hexdigest()


def compact(value, depth=0):
    """JSON with one key per line; a list without objects stays on one line."""
    pad, close = " " * (depth + 1), " " * depth
    if isinstance(value, dict) and value:
        body = ",\n".join(f"{pad}{json.dumps(str(key))}: {compact(item, depth + 1)}" for key, item in value.items())
        return "{\n" + body + "\n" + close + "}"
    if isinstance(value, list) and any(isinstance(item, dict) for item in value):
        return "[\n" + ",\n".join(pad + json.dumps(item) for item in value) + "\n" + close + "]"
    return json.dumps(value)


# ---------------------------------------------------------------- the registered construction
CAR = cell()
GRAPH = nx.Graph()
GRAPH.add_nodes_from(range(12))
GRAPH.add_edges_from(CELL_SEAMS)
SEAMS = sorted(CAR.seams)
CERT = json.loads((ROOT / RS / "coupled/gauge/atomic-rechart.json").read_bytes())
MAPS = [tuple(r["map"]) for r in CERT["port_maps_and_native_word_witnesses"]]
TILE_DATA = json.loads(tile_bytes())
CASE = next(c for c in TILE_DATA["cases"] if c["id"] == FOOTPRINT)
assert (CASE["formation"]["source_offset"], CASE["formation"]["receiver_offset"]) == (SOURCE, RECEIVER)
R_CELL = next(c for c in CASE["cells"] if c["offset"] == RECEIVER)
MOUTHS = list(R_CELL["mouths"])
STUB = {m: 12 + i for i, m in enumerate(MOUTHS)}
WORDS = {g: compile_rotation(GRAPH, g, 0) for g in MAPS}


def prepared(stock=WEAK_DOWN, background=VACANT, port=ARRIVAL):
    """Gauss-calibrated delivery through the stub at the arrival port, then a declared route to `port`."""
    edges = list(CELL_SEAMS) + [(m, s) for m, s in STUB.items()] + [(STUB[ARRIVAL], REF)]
    field = ElectricField(edges, initial={(STUB[ARRIVAL], REF): CHARGE_THIRDS[stock]}, faces=CAR.faces())
    stocks = [background] * 12 + [VACANT] * 4
    stocks[STUB[ARRIVAL]] = stock
    route = [STUB[ARRIVAL]] + nx.shortest_path(GRAPH, ARRIVAL, port)
    amp = run(list(zip(route, route[1:])), stocks, field)
    assert amp == 1 and stocks[port] == stock
    return stocks, field


def run(word, stocks, field, planted=None):
    """Apply booked full exchanges with the registered swap_term. Returns the product of amplitudes.

    `planted` (control C3 and the reader checks of part 8 only) maps a directed seam to the exponent of a twentieth
    root of unity that multiplies the amplitude when the charge -e stock crosses that seam in that direction. The
    registered run has planted=None.
    """
    amp, exponent = 1, 0
    for p, q in word:
        before = sorted((stocks[p], stocks[q]))
        t = swap_term(stocks[p], stocks[q], field.read(p, q))
        field.apply_term(p, q, t)
        if planted is not None and CHARGE_THIRDS[stocks[p]] != CHARGE_THIRDS[stocks[q]]:
            src, dst = (p, q) if CHARGE_THIRDS[stocks[p]] == -3 else (q, p)
            exponent += planted[src, dst]
        stocks[p], stocks[q] = t.left, t.right
        assert sorted((stocks[p], stocks[q])) == before and t.collar is None      # labels exchanged, never altered
        amp *= t.amplitude
    return amp if planted is None else (amp, exponent % 20)


def flux_word(field):
    return tuple(field.read(a, b) for a, b in SEAMS)


def cut(field):
    return field.enclosed(range(12))


def gauss(stocks, field):
    div = field.divergence()
    return all(div.get(n, 0) == CHARGE_THIRDS[stocks[n]] for n in range(15))


def part1():
    """Every sharp charge -e record of one cell under the booked transport by each of the sixty port maps."""
    table, checks = {}, Counter()
    for stock in (WEAK_DOWN, DOUBLE):
        for background in (VACANT, WEAK_UP):
            for g in MAPS:
                for p in range(12):
                    stocks, field = prepared(stock, background, p)
                    labels, cut0, flux0 = sorted(stocks), cut(field), flux_word(field)
                    assert gauss(stocks, field)
                    amp = run(WORDS[g], stocks, field)
                    end = stocks.index(stock)
                    shift = tuple(a - b for a, b in zip(flux_word(field), flux0))
                    key = (g, p)
                    if key in table:
                        assert table[key] == (end, amp, shift)        # same for both stocks and both backgrounds
                    table[key] = (end, amp, shift)
                    checks["records"] += 1
                    checks["address_equals_port_map"] += end == g[p]
                    checks["amplitude_one"] += amp == 1
                    checks["code_labels_unchanged"] += sorted(stocks) == labels
                    checks["code_charge_reads_minus_3_thirds"] += CHARGE_THIRDS[stocks[end]] == -3
                    checks["closed_cut_reads_minus_3_thirds_before_and_after"] += cut0 == -3 and cut(field) == -3
                    checks["gauss_calibrated_after"] += gauss(stocks, field)
                    checks["gateway_seams_unchanged"] += all(
                        field.read(m, s) == (-3 if m == ARRIVAL else 0) for m, s in STUB.items())
    n = checks["records"]
    assert all(v == n for v in checks.values()), checks
    # the registered booked exchange on all 49 ordered label pairs: labels exchanged, amplitude one, no collar,
    # flux shift equal to the charge that enters the left end, for two incident flux values
    pairs49 = 0
    for a in range(7):
        for b in range(7):
            for flux in (0, F(5, 3)):
                t = swap_term(a, b, flux)
                assert (t.left, t.right, t.amplitude, t.collar) == (b, a, 1, None)
                assert t.flux - flux == CHARGE_THIRDS[b] - CHARGE_THIRDS[a] and t.prior_flux == flux
            pairs49 += 1
    assert all(enact(12, WORDS[g], GRAPH) == list(g) for g in MAPS)
    return table, {"sharp_records_run": n, **{k: v for k, v in checks.items() if k != "records"},
                   "stocks": ["lower weak single (level 5)", "determinant double (level 6)"],
                   "backgrounds": ["vacancies", "neutral upper singles"],
                   "swaps_per_word": dict(sorted(Counter(len(w) for w in WORDS.values()).items())),
                   "registered_calls_in_a_word": ["swap_term", "ElectricField.apply_term"],
                   "swap_term_label_pairs_with_amplitude_one_and_labels_exchanged": pairs49}


def run_sequence(words, port, planted=None):
    stocks, field = prepared(WEAK_DOWN, VACANT, port)
    flux0 = flux_word(field)
    amp, exponent = 1, 0
    for w in words:
        r = run(w, stocks, field, planted)
        if planted is None:
            amp *= r
        else:
            amp, exponent = amp * r[0], (exponent + r[1]) % 20
    home = stocks.index(WEAK_DOWN)
    same_flux = flux_word(field) == flux0
    code_ok = CHARGE_THIRDS[stocks[home]] == -3 and cut(field) == -3
    return home, amp, same_flux, code_ok, flux_word(field), exponent


def part2():
    """Words that are the identity port map: path meter against the parked arm, readers (H) and (S).

    The order comparisons and the certificate word register a planted link sign (part 8). Two half-turns about one
    axis, full turns about one axis and the k-series from the arrival port are unable to fail and are reported
    under that label.
    """
    out, blind = {}, {}
    # (i) full turns about one axis
    rows, two_fold = Counter(), Counter()
    for g in MAPS:
        if g == IDENT:
            continue
        n = order(g)
        for p in range(12):
            home, amp, same, ok, _, _ = run_sequence([WORDS[g]] * n, p)
            rows["words_x_ports"] += 1
            rows["address_home_amplitude_one"] += home == p and amp == 1
            rows["flux_word_home"] += same
            rows["code_and_cut_minus_e"] += ok
            if n == 2:
                two_fold["axes_x_ports"] += 1
                two_fold["complete_sharp_record_home_amplitude_one"] += home == p and amp == 1 and same and ok
    blind["why_two_half_turns_and_full_turns"] = (
        "compile_rotation books every transposition along one route and back, so each stock retraces its route and "
        "every link phase cancels: with a planted link sign and with a planted unit of face flux both readings stay "
        "the same (part 8)")
    blind["two_half_turns_about_one_axis"] = {**two_fold, "path_meter_bright_under_both_readers": "1"}
    blind["full_turns_about_one_axis"] = {
        **rows, "axes": {"72_and_144_degrees": 24, "120_degrees": 20, "180_degrees": 15},
        "path_meter_bright_reader_H": "1", "path_meter_bright_reader_S": "1 where the flux word is home"}
    # (ii) opposite orders of perpendicular half-turns
    halves = [g for g in MAPS if order(g) == 2]
    pairs = [(x, y) for x, y in combinations(halves, 2) if compose(x, y) == compose(y, x)]
    assert len(halves) == 15 and len(pairs) == 15
    rows, at_arrival = Counter(), []
    for x, y in pairs:
        for p in range(12):
            a = run_sequence([WORDS[y], WORDS[x]], p)          # first y, then x
            b = run_sequence([WORDS[x], WORDS[y]], p)
            loop = run_sequence([WORDS[y], WORDS[x], WORDS[y][::-1], WORDS[x][::-1]], p)
            if p == ARRIVAL and a[4] == b[4] and a[0] == b[0] and a[1] == b[1] == 1:
                at_arrival.append({"half_turns": [list(x), list(y)], "both_orders_end_at_port": a[0]})
            rows["pairs_x_ports"] += 1
            rows["same_address_both_orders_amplitudes_one"] += a[0] == b[0] and a[1] == b[1] == 1
            rows["same_flux_word_both_orders"] += a[4] == b[4]
            rows["commutator_loop_address_home_amplitude_one"] += loop[0] == p and loop[1] == 1
            rows["commutator_loop_flux_word_home"] += loop[2]
            rows["code_and_cut_minus_e"] += a[3] and b[3] and loop[3]
    out["opposite_orders_of_perpendicular_half_turns"] = {
        **rows, "perpendicular_pairs": len(pairs), "path_meter_bright_reader_H": "1",
        "from_the_sharp_arrival_port_pairs_whose_two_orders_leave_identical_records": at_arrival,
        "path_meter_bright_reader_S_on_a_sharp_address": "1 where both orders leave the same flux word, else 1/2"}
    # (iii) the certificate word of the central element, executed as booked turns about ports 2 and 6
    gen = {p: next(tuple(r["map"]) for r in CERT["port_maps_and_native_word_witnesses"]
                   if [p] in r["vertex_generator_words"]) for p in (2, 6)}
    zword = next(r["vertex_generator_words"][1] for r in CERT["port_maps_and_native_word_witnesses"]
                 if tuple(r["map"]) == IDENT)
    assert zword == [2, 2, 6, 2, 2, 6]
    rows, flux_home_ports = Counter(), []
    for p in range(12):
        home, amp, same, ok, _, _ = run_sequence([WORDS[gen[q]] for q in zword], p)
        rows["ports"] += 1
        rows["address_home_amplitude_one"] += home == p and amp == 1
        rows["flux_word_home"] += same
        rows["code_and_cut_minus_e"] += ok
        if same:
            flux_home_ports.append(p)
    out["certificate_word_of_the_central_element"] = {"word_in_vertex_turns": zword, **rows,
                                                       "ports_where_the_flux_word_is_home": flux_home_ports,
                                                       "from_the_sharp_arrival_port_bright_under_both_readers":
                                                           "1" if ARRIVAL in flux_home_ports else "1 (H), 1/2 (S)",
                                                       "each_generator_occurs_an_even_number_of_times": True,
                                                       "path_meter_bright_reader_H": "1"}
    # (iv) registered preparation: k turns of 72 degrees about the arrival bearing
    g2 = gen[2]
    assert g2[ARRIVAL] == ARRIVAL and order(g2) == 5
    series = []
    for k in range(1, 11):
        home, amp, same, ok, _, _ = run_sequence([WORDS[g2]] * k, ARRIVAL)
        series.append({"k": k, "address": home, "amplitude": str(amp), "flux_word_equals_parked_arm": same,
                       "code_and_cut_minus_e": ok, "path_meter_bright": "1" if (home == ARRIVAL and amp == 1 and same) else "?"})
    identical = all(r["address"] == ARRIVAL and r["amplitude"] == "1" and r["flux_word_equals_parked_arm"] for r in series)
    blind["registered_preparation_k_turns_about_the_arrival_bearing"] = {
        "why": "the arrival port is a fixed point of the turn, so the charged stock stays at its port whatever the "
               "word; with the last term of the word dropped the record stays the same (part 8)",
        "turn": list(g2), "fixed_ports": [p for p in range(12) if g2[p] == p], "series": series,
        "record_after_every_turn_identical_to_the_record_before": identical,
        "a_flip_of_any_fixed_analyzer_after_one_and_two_turns": ["0", "0"] if identical else "?",
        "b_bright_k_1_to_10": ["1"] * 10 if identical else "?"}
    out["readings_unable_to_fail"] = blind
    return out, gen, pairs, zword


# ---------------------------------------------------------------- census
def characters():
    """The five characters of the sixty rotations from the exact colour block of the imported lifts."""
    _, _, _, lifts = L.lifts()
    by_map = {}
    for e in lifts:
        by_map.setdefault(e["map"], []).append(e)
    chi = {}
    for g in MAPS:
        c3 = conv(by_map[g][0]["colour"].trace())
        c3p = conv(L.galois(by_map[g][0]["colour"].trace()))
        c5 = c3 * c3 - c3 - ONE
        chi[g] = {"1": ONE, "3": c3, "3'": c3p, "4": c3 * c3p - c5, "5": c5}
    return chi, by_map


def part3(chi, gen):
    names, dims = ["1", "3", "3'", "4", "5"], {"1": 1, "3": 3, "3'": 3, "4": 4, "5": 5}
    for a in names:
        for b in names:
            s = sum((chi[g][a] * chi[g][b] for g in MAPS), ZERO) * F(1, 60)
            assert s == (ONE if a == b else ZERO)
    fixed = {g: sum(g[p] == p for p in range(12)) for g in MAPS}
    mult = {a: sum((chi[g][a] * fixed[g] for g in MAPS), ZERO) * F(1, 60) for a in names}
    mult = {a: int(m.q5()[0]) for a, m in mult.items()}
    # the sixty permutation matrices span the full block algebra of the components that occur
    span = frac_rank([[1 if g[q] == p else 0 for p in range(12) for q in range(12)] for g in MAPS])
    assert span == sum(dims[a] ** 2 for a in names if mult[a])
    assert len({compose(g, h) for g in MAPS for h in MAPS}) == 60
    # exact projectors on the components
    proj = {}
    for a in names:
        if not mult[a]:
            continue
        P = [[ZERO] * 12 for _ in range(12)]
        for g in MAPS:
            for q in range(12):
                P[g[q]][q] = P[g[q]][q] + chi[g][a] * F(dims[a], 60)
        assert eqm(mm(P, P), P)
        tr = sum((P[i][i] for i in range(12)), ZERO)
        assert tr == C.rat(dims[a] * mult[a])
        proj[a] = P
    present = [a for a in names if mult[a]]
    subspaces = sorted(sum(dims[a] for a in sub) for r in range(len(present) + 1) for sub in combinations(present, r))
    # turn about the arrival bearing: characters of the cyclic group it generates
    g2 = gen[2]
    cycles, seen = [], set()
    for p in range(12):
        if p not in seen:
            cyc = [p]
            while g2[cyc[-1]] != p:
                cyc.append(g2[cyc[-1]])
            seen.update(cyc)
            cycles.append(cyc)
    cyc_mult = {m: sum(1 for c in cycles if len(c) == 5) + (sum(1 for c in cycles if len(c) == 1) if m == 0 else 0)
                for m in range(5)}
    return {"label": "a diagnostic of the address register under the field-held reader H; no finding about spin",
            "address_record_under_the_sixty_turns": {
                "decomposition": {a: mult[a] for a in present}, "group_closed_order": 60,
                "rank_of_the_span_of_the_sixty_permutation_matrices": span,
                "commutant_dimension": sum(mult[a] ** 2 for a in present),
                "subspaces_mapped_into_themselves": len(subspaces), "their_dimensions": subspaces,
                "two_dimensional_among_them": subspaces.count(2)},
            "with_the_second_charge_minus_e_level": {
                "record": "span{lower single, determinant double} x address; every turn acts as the identity on the level",
                "decomposition": {a: 2 * mult[a] for a in present},
                "two_dimensional_invariant_subspaces": "one, span{lower, double} x uniform pattern: a sum of components "
                                                       "W_a x V_a has dimension 2 only with W_1 of dimension 2",
                "turn_on_them": "identity"},
            "turn_about_the_arrival_bearing": {
                "cycles": cycles, "eigenvalue_exp(2 pi i m/5)_multiplicity": cyc_mult}}, proj, cycles


def fourier(cycle, m):
    """Eigenvector of the turn on one 5-cycle with eigenvalue omega^m, norm one."""
    vec = [ZERO] * 12
    s5inv = SQRT5.inv()
    w = ONE
    step = mpow([[OMEGA]], (-m) % 5)[0][0]
    for p in cycle:
        vec[p] = w * s5inv
        w = w * step
    return vec


def part4(gen, cycles):
    """Readings (a) and (b) on address doublets of the turn about the arrival bearing, reader (H)."""
    g2 = gen[2]
    near = next(c for c in cycles if len(c) == 5 and c[0] in CAR.neighbours[ARRIVAL])
    port = [ONE if p == ARRIVAL else ZERO for p in range(12)]
    for m in range(5):
        v = fourier(near, m)
        assert perm_apply(g2, v) == [x * mpow([[OMEGA]], m)[0][0] for x in v] and inner(v, v) == ONE
    doublets = {
        "arrival port (m=0) with m=1 on the five neighbours": (port, fourier(near, 1), 0, 1),
        "m=0 with m=1 on the five neighbours": (fourier(near, 0), fourier(near, 1), 0, 1),
        "m=0 with m=2 on the five neighbours": (fourier(near, 0), fourier(near, 2), 0, 2),
        "m=1 with m=-1 on the five neighbours": (fourier(near, 1), fourier(near, 4), 1, 4),
        "m=2 with m=-2 on the five neighbours": (fourier(near, 2), fourier(near, 3), 2, 3),
    }
    out = {"reader": "H: each turn acts on address amplitudes by the port map, with amplitude one on every sharp "
                     "address as part 1 found with the registered words"}
    v, _ = L.oriented_cell_frames()
    vhat = [[conv(v[k, p]) * LEN_V.inv() for k in range(3)] for p in range(12)]

    def bearing(vec):
        w = [absq(x) for x in vec]
        tot = sum(w, ZERO)
        return [sum((w[p] * vhat[p][k] for p in range(12)), ZERO) * tot.inv() for k in range(3)]

    def dot3(x, y):
        return sum((a * b for a, b in zip(x, y)), ZERO)
    a0, b0 = fourier(near, 0), fourier(near, 1)
    plus, minus = [x + y for x, y in zip(a0, b0)], [x - y for x, y in zip(a0, b0)]
    diff = [x - y for x, y in zip(bearing(plus), bearing(minus))]
    turned = [x - y for x, y in zip(bearing(perm_apply(g2, plus)), bearing(perm_apply(g2, minus)))]
    out["analyzer_of_the_doublet_m=0_with_m=1"] = {
        "difference_of_the_mean_bearings_of_its_two_outcomes_along_the_arrival_bearing": text(dot3(diff, vhat[ARRIVAL])),
        "length_squared_of_that_difference": text(dot3(diff, diff)),
        "cosine_between_the_difference_before_and_after_one_turn": text(dot3(diff, turned) * dot3(diff, diff).inv()),
        "cos_72_degrees": text(q5(F(-1, 4), F(1, 4)))}
    for name, (a, b, m1, m2) in doublets.items():
        assert inner(a, b) == ZERO and inner(a, a) == ONE and inner(b, b) == ONE
        psi = [x - y for x, y in zip(a, b)]          # analyzer outcome "minus", norm^2 = 2
        chi = [x + y for x, y in zip(a, b)]          # analyzer outcome "plus"
        flips, bright, vec = [], [], psi
        for k in range(1, 11):
            vec = perm_apply(g2, vec)
            flips.append(absq(inner(chi, vec)) * F(1, 4))
            bright.append((ONE + re(inner(psi, vec)) * F(1, 2)) * F(1, 2))
        out[name] = {"characters_m": [m1, m2 if m2 < 3 else m2 - 5],
                     "a_flip_after_one_and_two_turns": [text(flips[0]), text(flips[1])],
                     "a_ratio_two_to_one": text(flips[1] * flips[0].inv()),
                     "b_bright_k_1_to_10": [text(x) for x in bright],
                     "b_bright_float": [round(x.value().real, 6) for x in bright],
                     "c_code_charge_and_cut": "-e on every term (part 1)"}
    return out


def outward_faces():
    v, _ = L.oriented_cell_frames()
    faces = []
    for a, b, c in CAR.faces():
        if float(v[:, [a, b, c]].det()) < 0:
            b, c = c, b
        faces.append((a, b, c))
    return faces


def part5(gen, cycles):
    """Reading (d): three covariant rank-one filters around each outward face, all families in the address record."""
    g2, faces = gen[2], outward_faces()
    near = next(c for c in cycles if len(c) == 5 and c[0] in CAR.neighbours[ARRIVAL])
    far = next(c for c in cycles if len(c) == 5 and c is not near)
    antipode = next(c[0] for c in cycles if len(c) == 1 and c[0] != ARRIVAL)
    carry = {p: next(h for h in MAPS if h[ARRIVAL] == p) for p in range(12)}
    port = lambda q: [ONE if p == q else ZERO for p in range(12)]
    basis = {0: [port(ARRIVAL), port(antipode), fourier(near, 0), fourier(far, 0)]}
    for m in (1, 2, 3, 4):
        basis[m] = [fourier(near, m), fourier(far, m)]
    grids = {0: [(1, 0, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (1, 0, 1, 0), (1, 0, -1, 0), (1, 1, 1, 1), (2, 0, -1, 3),
                 (1, 0, IM, 0), (0, 0, 1, IM), (3, -1, 2, 5), (1, 2, -3, 1), (0, 1, 1, -2)],
             1: None}
    pair_grid = [(1, 0), (0, 1), (1, 1), (1, -1), (2, 1), (1, 2), (1, -2), (3, 1), (1, IM), (IM, 2), (1, C.zeta(1)),
                 (5, -1), (1, 7), (-3, 2)]
    out = {}
    for m in range(5):
        seen = Counter()
        for coeffs in (grids[0] if m == 0 else pair_grid):
            psi0 = [ZERO] * 12
            for cf, b in zip(coeffs, basis[m]):
                cf = cf if isinstance(cf, C) else C.rat(cf)
                psi0 = [x + cf * y for x, y in zip(psi0, b)]
            assert perm_apply(g2, psi0) == [x * mpow([[OMEGA]], m)[0][0] for x in psi0]
            fam = {p: perm_apply(carry[p], psi0) for p in range(12)}
            exps = set()
            for a, b, c in faces:
                bargmann = inner(fam[a], fam[b]) * inner(fam[b], fam[c]) * inner(fam[c], fam[a])
                e = None if bargmann.zero() else phase_exponent(bargmann)
                assert bargmann.zero() or e is not None          # the phase is a twentieth root of unity
                exps.add(e)
            assert len(exps) == 1                                # the same on all twenty faces
            e = exps.pop()
            seen["filters with a vanishing overlap" if e is None else (e if e <= 10 else e - 20)] += 1
        out[f"m={m if m < 3 else m - 5}"] = {
            "families_sampled": sum(seen.values()),
            "sum_of_face_phases_over_2pi": sorted(k for k in seen if not isinstance(k, str)),
            "families_with_a_vanishing_overlap": seen.get("filters with a vanishing overlap", 0)}
    values = sorted({c for row in out.values() for c in row["sum_of_face_phases_over_2pi"]})
    return {"families": out, "all_values_of_the_sum_over_2pi": values, "all_even": all(c % 2 == 0 for c in values),
            "the_value_1_occurs": 1 in values,
            "branch_convention": "a face phase of pi is counted as +pi, which gives the value 10; the other branch "
                                 "gives -10",
            "structural_statement": "for a linear representation of the sixty turns the face phase is "
                                    "2 pi (3 m j)/5 plus 0 or pi, so the sum over twenty faces is an even multiple of 2 pi"}


def part_e(planted=None):
    """Reading (e): the charge carried once around each outward face by three booked exchanges, against parking.

    An outward face (a, b, c) is traversed a -> c -> b -> a, the sense in which tr(P_a P_b P_c) of reading (d) passes
    its three filters. Reversing the sense negates every loop phase together.
    """
    rows, exps = Counter(), []
    for a, b, c in outward_faces():
        stocks, field = prepared(WEAK_DOWN, VACANT, a)
        flux0 = flux_word(field)
        r = run([(a, c), (c, b), (b, a)], stocks, field, planted)
        amp, e = (r, 0) if planted is None else r
        circ = [x - y for x, y in zip(flux_word(field), flux0)]
        rows["faces"] += 1
        rows["address_home_amplitude_modulus_one"] += stocks[a] == WEAK_DOWN and amp == 1
        rows["seams_with_a_flux_change"] += sum(1 for x in circ if x)
        rows["code_and_cut_minus_e"] += CHARGE_THIRDS[stocks[a]] == -3 and cut(field) == -3
        exps.append(e if e <= 10 else e - 20)
    total = sum(exps)
    return {**rows, "loop_phase_per_face_in_units_of_pi_over_10": sorted(set(exps)),
            "sum_of_loop_phases_over_2pi_reader_H": str(F(total, 20)),
            "reader_S_in_phase_and_quadrature_bright": ["1/2", "1/2"] if rows["seams_with_a_flux_change"] else ["1", "1/2"],
            "reader_S_reads_a_loop_phase": not rows["seams_with_a_flux_change"]}


# ---------------------------------------------------------------- the 43-unit chamber
def part6(by_map, pairs):
    rec = json.loads((ROOT / DECISION / "chamber.json").read_bytes())
    mouths, entry = rec["external_mouths"], rec["entry"]
    assert rec["chamber"] == 1431127699 and rec["fixture"] == FOOTPRINT and rec["native_compact_energy"] == 43
    A = [[0] * 12 for _ in range(12)]
    for a, b in CELL_SEAMS:
        A[a][b] = A[b][a] = 1
    band = frac_nullspace([[A[i][j] + (i == j) for j in range(12)] for i in range(12)], 12)
    rows = [[A[i][j] + (i == j) for j in range(12)] for i in range(12)] + [[int(j == m) for j in range(12)] for m in mouths]
    doublet = frac_nullspace(rows, 12)
    assert len(band) == 5 and len(doublet) == 2
    # energy: twice the one-stock generator of chamber.py on the closed cell, (2 kappa + 1) per seam end, -1 per seam
    twice = [[(5 * (2 * KAPPA + 1) if i == j else 0) - A[i][j] for j in range(12)] for i in range(12)]
    for x in band:
        assert [sum(twice[i][j] * x[j] for j in range(12)) for i in range(12)] == [86 * y for y in x]
    mode = [F(x) for x in rec["unnormalized_mode"]]
    assert frac_rank(doublet + [mode]) == 2
    antip = {p: next(q for q in range(12) if q != p and all(q not in CAR.neighbours[n] for n in CAR.neighbours[p])
                     and q not in CAR.neighbours[p]) for p in range(12)}
    zero_ports = [p for p in range(12) if all(x[p] == 0 for x in doublet)]

    def image(g, vecs):
        return [[v[g.index(p)] for p in range(12)] for v in vecs]          # (T_g v)[g(p)] = v[p]

    def coords(vec, basis):
        """vec in the span of the rational basis: coordinates by exact elimination."""
        n = len(basis)
        M = [[basis[j][i] for j in range(n)] + [vec[i]] for i in range(12)]
        r = 0
        for col in range(n):
            piv = next(i for i in range(r, 12) if M[i][col])
            M[r], M[piv] = M[piv], M[r]
            d = M[r][col]
            M[r] = [x / d for x in M[r]]
            for i in range(12):
                if i != r and M[i][col]:
                    f = M[i][col]
                    M[i] = [x - f * y for x, y in zip(M[i], M[r])]
            r += 1
        assert all(not any(row) for row in M[n:])
        return [M[j][n] for j in range(n)]

    keep = [g for g in MAPS if frac_rank(doublet + image(g, doublet)) == 2]
    mats = {g: [list(col) for col in zip(*[coords(v, doublet) for v in image(g, doublet)])] for g in keep}
    traces = {g: mats[g][0][0] + mats[g][1][1] for g in keep}
    by_order = Counter((order(g) if g != IDENT else 1, str(traces[g])) for g in keep)
    # Bloch (adjoint) character |tr|^2 - 1 against that of a spin-1/2 doublet on the same turns: 3, 0, -1
    spin_half_adjoint = {1: 3, 3: 0, 2: -1}
    same_adjoint = all(traces[g] ** 2 - 1 == spin_half_adjoint.get(order(g) if g != IDENT else 1) for g in keep)
    sq = lambda m: [[sum(m[i][k] * m[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
    half_squares_identity = all(sq(mats[g]) == [[1, 0], [0, 1]] for g in keep if order(g) == 2)
    third = tuple(rec["identity_controls"]["stock_permutation_after_one_third_turn"])
    assert third in keep and [list(x) for x in WORDS[third]] == rec["identity_controls"]["native_swap_word_per_third_turn"]
    gram = [[sum(x * y for x, y in zip(u, v)) for v in doublet] for u in doublet]
    returns = []
    for k in (1, 2, 3):
        g = IDENT
        for _ in range(k):
            g = compose(third, g)
        img = image(g, [mode])[0]
        returns.append(str(sum(x * y for x, y in zip(mode, img)) / sum(x * x for x in mode)))
    assert returns == rec["identity_controls"]["real_return_overlap_after_120_240_360_degrees"]
    # a fixed analyzer whose two outcomes are the recorded mode and its orthogonal partner in the doublet
    c0 = coords(mode, doublet)
    other = [gram[0][0] * 0 + x for x in doublet[0]]
    proj_coeff = sum(x * y for x, y in zip(other, mode)) / sum(x * x for x in mode)
    other = [x - proj_coeff * y for x, y in zip(other, mode)]
    if not any(other):
        other = [x - (sum(a * b for a, b in zip(doublet[1], mode)) / sum(a * a for a in mode)) * y
                 for x, y in zip(doublet[1], mode)]
    flips = []
    g = IDENT
    for k in (1, 2):
        g = compose(third, g)
        img = image(g, [mode])[0]
        flips.append(str(sum(x * y for x, y in zip(other, img)) ** 2 / (sum(x * x for x in other) * sum(x * x for x in mode))))
    # a type-2 doublet (Galois conjugate of the registered weak block) under the same third turn, both lifts:
    # return overlap tr(U^k)/2 and flip 1 - (tr(U^k)/2)^2 of an analyzer perpendicular to the axis
    spin_half = {}
    for e in by_map[third]:
        U = mat2(e["weak"].applyfunc(L.galois))
        half = [(mpow(U, k)[0][0] + mpow(U, k)[1][1]) * F(1, 2) for k in (1, 2, 3)]
        assert eqm(mpow(U, 3), [[ONE, ZERO], [ZERO, ONE]]) or eqm(mpow(U, 3), [[-ONE, ZERO], [ZERO, -ONE]])
        key = "lift_of_order_3" if eqm(mpow(U, 3), [[ONE, ZERO], [ZERO, ONE]]) else "lift_of_order_6"
        spin_half[key] = {"certificate_word": list(e["word"]), "return_overlap_after_1_2_3_turns": [text(x) for x in half],
                          "flip_after_1_and_2_turns": [text(ONE - half[0] * half[0]), text(ONE - half[1] * half[1])]}
    # the smallest records that contain the doublet and are kept by more turns
    def closure(gens):
        span = [list(v) for v in doublet]
        while True:
            grown = list(span)
            for g in gens:
                for w in image(g, span):
                    if frac_rank(grown + [w]) > len(grown):
                        grown.append(w)
            if len(grown) == len(span):
                return len(span)
            span = grown
    entry_turn = next(g for g in MAPS if order(g) == 5 and g[entry] == entry)
    dot = lambda u, w: sum(x * y for x, y in zip(u, w))
    entry_series, g = [], IDENT
    for k in range(1, 11):
        g = compose(entry_turn, g)
        img = image(g, [mode])[0]
        stay = dot(mode, img) ** 2 / dot(mode, mode) ** 2
        flip = dot(other, img) ** 2 / (dot(other, other) * dot(mode, mode))
        entry_series.append({"k": k, "analyzer_reads_the_prepared_outcome": str(stay), "analyzer_flip": str(flip),
                             "outside_the_doublet": str(1 - stay - flip),
                             "path_meter_bright": str((1 + dot(mode, img) / dot(mode, mode)) / 2)})
    klein = Counter()
    for x, y in pairs:
        for v in band:
            klein["pairs_x_band_vectors"] += 1
            klein["both_orders_equal"] += image(compose(x, y), [v])[0] == image(compose(y, x), [v])[0]
    return {"chamber": rec["chamber"], "entry_port": entry, "mouths": mouths,
            "band_of_energy_43_on_the_closed_cell": {"dimension": len(band), "type": "5", "twice_the_energy": 86},
            "compact_doublet": {"dimension": 2, "contains_the_recorded_mode": True,
                                "ports_where_every_vector_vanishes": zero_ports,
                                "those_are_the_mouths_and_their_antipodes": sorted(zero_ports) == sorted(set(mouths) | {antip[m] for m in mouths})},
            "turns_that_map_the_doublet_into_itself": {
                "count_of_sixty": len(keep), "orders_and_traces": {f"order {o}, trace {t}": n for (o, t), n in sorted(by_order.items())},
                "contains_two_commuting_half_turns": any(x in keep and y in keep for x, y in pairs),
                "two_half_turns_about_each_of_its_three_axes_act_as_the_identity_on_the_doublet": half_squares_identity,
                "bloch_character_equals_that_of_a_spin_half_doublet_on_these_turns": same_adjoint},
            "turn_of_120_degrees_about_the_mouth_axis": {
                "port_map": list(third), "word_equals_the_recorded_word": True,
                "return_overlap_after_1_2_3_turns": returns,
                "fixed_analyzer_flip_after_1_and_2_turns": flips,
                "planted_type_2_doublet_under_the_same_turn": spin_half,
                "doublet_equals_the_type_2_lift_of_order_3_in_returns_and_flips":
                    returns == spin_half["lift_of_order_3"]["return_overlap_after_1_2_3_turns"]
                    and flips == spin_half["lift_of_order_3"]["flip_after_1_and_2_turns"]},
            "turn_of_72_degrees_about_the_entry_bearing_on_the_recorded_mode": {
                "port_map": list(entry_turn), "series": entry_series},
            "smallest_record_containing_the_doublet": {
                "under_the_72_degree_turn_about_the_entry_bearing": closure([entry_turn]),
                "under_all_sixty_turns": closure(MAPS)},
            "opposite_orders_of_perpendicular_half_turns_on_the_43_band": dict(klein)}


# ---------------------------------------------------------------- controls
def part7(gen, by_map, pairs, zword, chi):
    faces = outward_faces()
    v, w = L.oriented_cell_frames()
    assert sp.expand(v[2, 2]) == 0 and sp.expand(w[2, 2]) == 0 and sp.expand(v[2, ARRIVAL]) == 0
    g2 = gen[2]
    up, down = [ONE, ZERO], [ZERO, ONE]
    amp = lambda bra, M, ket: sum((bra[i].conj() * M[i][j] * ket[j] for i in range(2) for j in range(2)), ZERO)
    pauli = [[[ZERO, ONE], [ONE, ZERO]], [[ZERO, -IM], [IM, ZERO]], [[ONE, ZERO], [ZERO, -ONE]]]
    eye = [[ONE, ZERO], [ZERO, ONE]]

    def filt(frame, length, p):
        s = [[ZERO, ZERO], [ZERO, ZERO]]
        for k in range(3):
            s = [[s[i][j] + pauli[k][i][j] * conv(frame[k, p]) for j in range(2)] for i in range(2)]
        s = scal(s, length.inv())
        return [[(eye[i][j] + s[i][j]) * F(1, 2) for j in range(2)] for i in range(2)]

    def face_phases(frame, length):
        P = [filt(frame, length, p) for p in range(12)]
        for p in range(12):
            assert eqm(mm(P[p], P[p]), P[p])
        exps = set()
        for a, b, c in faces:
            t = mm(mm(P[a], P[b]), P[c])
            exps.add(phase_exponent(t[0][0] + t[1][1]))
        assert len(exps) == 1
        e = exps.pop()
        return e if e <= 10 else e - 20

    def k_series(U):
        return [text((ONE + re(amp(down, mpow(U, k), down))) * F(1, 2)) for k in range(1, 11)]

    out = {}
    # C1: declared two-level record turned by the Galois conjugate of the weak block (type 2), code held
    planted = {e["word"]: mat2(e["weak"].applyfunc(L.galois)) for g in MAPS for e in by_map[g]}
    lifts2 = [mat2(e["weak"].applyfunc(L.galois)) for e in by_map[g2]]
    tr = [(U[0][0] + U[1][1]) for U in lifts2]
    principal = lifts2[0] if tr[0].value().real > 0 else lifts2[1]
    other = lifts2[1] if principal is lifts2[0] else lifts2[0]
    assert principal[0][0] + principal[1][1] == q5(F(1, 2), F(1, 2))           # trace 2 cos 36
    assert eqm(other, scal(principal, -1))
    word_of = {id(lifts2[i]): list(by_map[g2][i]["word"]) for i in range(2)}
    flips = [absq(amp(up, mpow(principal, k), down)) for k in (1, 2)]
    order_minus = all(eqm(mm(planted[by_map[x][0]["word"]], planted[by_map[y][0]["word"]]),
                          scal(mm(planted[by_map[y][0]["word"]], planted[by_map[x][0]["word"]]), -1)) for x, y in pairs)
    gen_planted = {p: next(planted[e["word"]] for e in by_map[gen[p]] if list(e["word"]) == [p]) for p in (2, 6)}
    Z = eye
    for p in zword:
        Z = mm(gen_planted[p], Z)
    halves = [g for g in MAPS if order(g) == 2]
    square_minus = lambda table: all(eqm(mm(table[e["word"]], table[e["word"]]), scal(eye, -1))
                                     for g in halves for e in by_map[g])
    out["C1_planted_type_2_record_code_held"] = {
        "b_prime_two_half_turns_equal_minus_identity_on_all_15_axes_both_lifts": square_minus(planted),
        "one_turn": "lift of trace 2 cos 36 about the arrival bearing, certificate word " + str(word_of[id(principal)]),
        "a_flip_after_one_and_two_turns": [text(flips[0]), text(flips[1])],
        "a_ratio_two_to_one": text(flips[1] * flips[0].inv()),
        "b_bright_k_1_to_10": k_series(principal),
        "b_bright_k_1_to_10_other_lift": {"certificate_word": word_of[id(other)], "values": k_series(other)},
        "b_prime_opposite_orders_anticommute_on_all_15_pairs": order_minus,
        "b_prime_certificate_word_equals_minus_identity": eqm(Z, scal(eye, -1)),
        "b_prime_path_meter_bright": "0",
        "c_code_charge_and_cut": "-e on every term: the code is held and the address word is that of part 1",
        "d_face_phase_in_units_of_pi_over_10": face_phases(v, LEN_V),
        "d_sum_over_2pi": str(F(20 * face_phases(v, LEN_V), 20)),
        "e_sum_over_2pi": "0 (the address word carries the unit amplitudes of the registered run)"}
    # C2: the declared weak lift (vertex turn at port 2 on the code)
    W = {e["word"]: mat2(e["weak"]) for g in MAPS for e in by_map[g]}
    W2 = next(W[e["word"]] for e in by_map[g2] if list(e["word"]) == [2])
    W2z = next(W[e["word"]] for e in by_map[g2] if list(e["word"]) != [2])
    wf = [absq(amp(up, mpow(W2, k), down)) for k in (1, 2)]
    stay = absq(amp(down, W2, down))
    stocks, field = prepared()
    cut_after_pulse = cut(field)                 # the declared pulse acts on the code register and writes no flux
    worder = all(eqm(mm(W[by_map[x][0]["word"]], W[by_map[y][0]["word"]]),
                     scal(mm(W[by_map[y][0]["word"]], W[by_map[x][0]["word"]]), -1)) for x, y in pairs)
    gw = {p: next(W[e["word"]] for e in by_map[gen[p]] if list(e["word"]) == [p]) for p in (2, 6)}
    Zw = eye
    for p in zword:
        Zw = mm(gw[p], Zw)
    rec = json.loads((ROOT / DECISION / "spin_measurement/weak-lift.json").read_bytes())
    assert sp.simplify(sp.sympify(rec["weak_flip_ratio_2_to_1_exact"]) - (3 - sp.sqrt(5)) / 2) == 0
    out["C2_declared_weak_lift"] = {
        "b_prime_two_half_turns_equal_minus_identity_on_all_15_axes_both_lifts": square_minus(W),
        "a_flip_after_one_and_two_turns": [text(wf[0]), text(wf[1])],
        "a_ratio_two_to_one": text(wf[1] * wf[0].inv()),
        "registered_record_ratio": rec["fixed_analyzer_simulated_ratio"],
        "registered_record_interval_joint_99": rec["ratio_interval_joint_99"],
        "c_code_charge_minus_e_probability_after_the_first_turn": text(stay),
        "c_closed_cut_after_the_first_turn_thirds": cut_after_pulse,
        "c_probability_that_code_reader_and_cut_disagree": text(ONE - stay),
        "b_bright_k_1_to_10_word_[2]": k_series(W2),
        "b_bright_k_1_to_10_long_word": k_series(W2z),
        "b_prime_opposite_orders_anticommute_on_all_15_pairs": worder,
        "b_prime_certificate_word_equals_minus_identity": eqm(Zw, scal(eye, -1)),
        "d_face_phase_in_units_of_pi_over_10": face_phases(w, LEN_W),
        "d_sum_over_2pi": str(F(20 * face_phases(w, LEN_W), 20))}
    # C3: one planted unit of face flux, twentieth roots of unity on the booked exchange of the charge -e stock
    out["C3_planted_unit_of_face_flux"] = control_c3(faces, gen, pairs, zword)
    out["C3_altered_amounts_of_planted_face_flux"] = {
        f"{u} units": control_c3(faces, gen, pairs, zword, u) for u in (0, 2)}
    return out


def file_pair():
    """The perpendicular half-turn pair of the order comparisons on file (radial.json, words of orbital.json)."""
    spin = ROOT / DECISION / "spin_measurement"
    x, y = (tuple(m) for m in json.loads((spin / "radial.json").read_bytes())["perpendicular_geometric_half_turn_port_maps"])
    assert order(x) == order(y) == 2 and compose(x, y) == compose(y, x)
    assert json.loads((spin / "orbital.json").read_bytes())["geometric_half_turn_pulses"] == [
        [list(e) for e in WORDS[x]], [list(e) for e in WORDS[y]]]
    return x, y


def plant_battery(planted, gen, pairs, zword):
    """The identity words of part 2 with a planted link phase, through the booked words alone (no compensator).

    An exponent counts twentieths of a turn of the amplitude of the charge -e stock: 0 is +1 and 10 is -1. The
    exponent of the commutator loop of two half-turns equals the difference of the exponents of their two orders.
    """
    orders = Counter()
    for x, y in pairs:
        for p in range(12):
            a = run_sequence([WORDS[y], WORDS[x]], p, planted)          # first y, then x
            b = run_sequence([WORDS[x], WORDS[y]], p, planted)
            loop = run_sequence([WORDS[y], WORDS[x], WORDS[y][::-1], WORDS[x][::-1]], p, planted)
            assert a[0] == b[0] and loop[0] == p and a[1] == b[1] == loop[1] == 1
            assert loop[5] == (a[5] - b[5]) % 20
            orders[loop[5]] += 1
    two = Counter(run_sequence([WORDS[g]] * 2, p, planted)[5] for g in MAPS if order(g) == 2 for p in range(12))
    full = Counter(run_sequence([WORDS[g]] * order(g), p, planted)[5] for g in MAPS if g != IDENT for p in range(12))
    central = [run_sequence([WORDS[gen[q]] for q in zword], p, planted)[5] for p in range(12)]
    series = [run_sequence([WORDS[gen[2]]] * k, ARRIVAL, planted)[5] for k in range(1, 11)]
    x, y = file_pair()
    on_file = [run_sequence([WORDS[x], WORDS[y], WORDS[x][::-1], WORDS[y][::-1]], p, planted)[5] for p in range(12)]
    return {"opposite_orders": {"pairs_x_ports": sum(orders.values()), "read_plus_one": orders[0],
                                "read_minus_one": orders[10],
                                "read_another_phase": sum(n for e, n in orders.items() if e not in (0, 10)),
                                "exponent_difference_counts": {str(e): orders[e] for e in sorted(orders)}},
            "certificate_word_exponent_per_port": central,
            "certificate_word_ports_at_plus_one": sum(e == 0 for e in central),
            "commutator_loop_of_the_pair_on_file_exponent_per_port": on_file,
            "commutator_loop_of_the_pair_on_file_ports_at_minus_one": sum(e == 10 for e in on_file),
            "two_half_turns_about_one_axis_at_plus_one": [two[0], sum(two.values())],
            "full_turns_about_one_axis_at_plus_one": [full[0], sum(full.values())],
            "k_series_from_the_arrival_port_at_plus_one": [sum(e == 0 for e in series), len(series)]}


def planted_unit(faces, units=1):
    """Link exponents of twentieth roots of unity with loop phase units * pi/10 on every outward face."""
    # dual tree: solve sum of exponents around each outward face = 1 (mod 20); the string sits on the root face
    face_seams = [[(a, b), (b, c), (c, a)] for a, b, c in faces]
    owner = {}
    for f, edges in enumerate(face_seams):
        for a, b in edges:
            owner.setdefault(tuple(sorted((a, b))), []).append(f)
    tree, seen, queue = {}, {0}, [0]
    while queue:
        f = queue.pop(0)
        for a, b in face_seams[f]:
            s = tuple(sorted((a, b)))
            other = next(x for x in owner[s] if x != f)
            if other not in seen:
                seen.add(other)
                tree[other] = (f, s)
                queue.append(other)
    n = {s: 0 for s in SEAMS}                     # exponent for the direction low port -> high port

    def circulation(f):
        return sum(n[tuple(sorted(e))] * (1 if e[0] < e[1] else -1) for e in face_seams[f])
    depth = {0: 0}
    for f in tree:
        d, x = 0, f
        while x != 0:
            x, d = tree[x][0], d + 1
        depth[f] = d
    for f in sorted(tree, key=lambda x: -depth[x]):
        s = tree[f][1]
        sign = next(1 if e[0] < e[1] else -1 for e in face_seams[f] if tuple(sorted(e)) == s)
        n[s] += sign * (-units - circulation(f))
    assert all(circulation(f) == -units for f in tree) and circulation(0) == 19 * units
    planted = {}
    for (a, b), e in n.items():
        planted[a, b], planted[b, a] = e % 20, (-e) % 20
    return planted


def control_c3(faces, gen, pairs, zword, units=1):
    """A planted link phase on the booked exchange of the charge -e stock, the code untouched.

    Through the booked words alone: reading (e) and the identity words of part 2. With compensator phases that R
    applies port by port, a commissioned operation: the order comparisons of the magnetic turns and readings (a),
    (b) and (d) on the lowest band of the planted hopping matrix.
    """
    planted = planted_unit(faces, units)
    loop = part_e(planted)
    # magnetic turns: compensator d with n(a,b) + d(b) - d(a) = n(g a, g b) (mod 20), d(port 0) = 0
    def compensator(g):
        d, queue = {0: 0}, [0]
        while queue:
            a = queue.pop(0)
            for b in CAR.neighbours[a]:
                t = (d[a] + planted[g[a], g[b]] - planted[a, b]) % 20
                if b in d:
                    assert d[b] == t
                else:
                    d[b] = t
                    queue.append(b)
        return d
    comp = {g: compensator(g) for g in MAPS}
    rows = Counter()
    for x, y in pairs:
        for p in range(12):
            xy = (comp[y][p] + comp[x][y[p]]) % 20          # first y, then x
            yx = (comp[x][p] + comp[y][x[p]]) % 20
            rows["pairs_x_ports"] += 1
            rows["orders_differ_by_ten_twentieths"] += (xy - yx) % 20 == 10
            rows["orders_agree"] += (xy - yx) % 20 == 0
    if units != 1:          # altered amounts of the planted flux: exact readers only
        vals = np.linalg.eigvalsh(np.array([[np.exp(1j * np.pi * planted[a, b] / 10) if (a, b) in planted else 0
                                             for a in range(12)] for b in range(12)]))
        lowest = int(np.sum(np.abs(vals - vals.max()) < 1e-9))
        return {"booked_words_alone_e_sum_of_loop_phases_over_2pi": loop["sum_of_loop_phases_over_2pi_reader_H"],
                "with_compensator_phases_opposite_orders": dict(rows), "lowest_band_dimension_float": lowest}
    # booked words on the planted law: the address follows the port map, the amplitude has modulus one
    route_ok = Counter()
    for g in (gen[2],) + tuple(x for x, _ in pairs[:3]):
        for p in range(12):
            home, amp, _, ok, _, e = run_sequence([WORDS[g]], p, planted)
            route_ok["words_x_ports"] += 1
            route_ok["address_follows_the_port_map_modulus_one_code_and_cut_minus_e"] += home == g[p] and amp == 1 and ok
    # float band: hopping matrix, multiplicities, the lowest band under the magnetic turn about the arrival bearing
    M = np.zeros((12, 12), complex)
    for (a, b), e in planted.items():
        M[b, a] = np.exp(1j * np.pi * e / 10)
    vals, vecs = np.linalg.eigh(M)
    levels, mult = np.unique(np.round(vals, 9), return_counts=True)
    B = vecs[:, -2:]
    assert mult[-1] == 2
    g2 = gen[2]
    T = np.zeros((12, 12), complex)
    for p in range(12):
        T[g2[p], p] = np.exp(1j * np.pi * comp[g2][p] / 10)
    assert np.allclose(T @ M, M @ T)
    blk = B.conj().T @ T @ B
    blk = blk / np.sqrt(np.linalg.det(blk))
    if np.trace(blk).real < 0:
        blk = -blk
    half_angle = float(np.degrees(np.arccos(np.clip(np.trace(blk).real / 2, -1, 1))))
    w_, e_ = np.linalg.eig(blk)
    plus, minus = (e_[:, 0] + e_[:, 1]) / np.sqrt(2), (e_[:, 0] - e_[:, 1]) / np.sqrt(2)
    flips = [abs(np.vdot(plus, np.linalg.matrix_power(blk, k) @ minus)) ** 2 /
             (np.vdot(plus, plus).real * np.vdot(minus, minus).real) for k in (1, 2)]
    bright = [(1 + np.vdot(minus, np.linalg.matrix_power(blk, k) @ minus).real / np.vdot(minus, minus).real) / 2
              for k in range(1, 11)]
    chi_p = [B.conj().T @ np.eye(12)[:, p] for p in range(12)]
    phases = [float(np.angle(np.vdot(chi_p[a], chi_p[b]) * np.vdot(chi_p[b], chi_p[c]) * np.vdot(chi_p[c], chi_p[a])))
              for a, b, c in faces]
    lean = (ROOT / "Lean/SourceLaw/MagneticVacancy.lean").read_text(encoding="utf-8")
    return {"planted": "amplitude zeta20^n(a,b) when the charge -e stock crosses seam a-b; the code is untouched",
            "loop_exponent_in_the_sense_of_reading_e_on_19_faces_and_on_the_root_face": [1, -19],
            "through_the_booked_words_alone": {
                "e_loop_reader": loop,
                "single_words_of_four_turns": dict(route_ok),
                **plant_battery(planted, gen, pairs, zword)},
            "with_compensator_phases_that_R_applies_a_commissioned_operation": {
                "apparatus": "magnetic turn of g: the port map g with the phase zeta20^d_g(p) at port p, applied by the "
                             "receiver port by port; it commutes with the planted hopping matrix; no booked word "
                             "enters these readings",
                "b_prime_opposite_orders": dict(rows),
                "lean_order_phase_states_the_same_ten_twentieths": "phaseR i + phaseS (turnR i) + 10" in lean,
                "hopping_levels_and_multiplicities_float": {str(round(float(a), 6)): int(b) for a, b in zip(levels, mult)},
                "lowest_band_dimension": 2,
                "lowest_band_half_angle_of_the_72_degree_turn_degrees": round(half_angle, 9),
                "a_flip_after_one_and_two_turns_float": [round(float(x), 12) + 0.0 for x in flips],
                "b_bright_k_1_to_10_float": [round(float(x), 12) + 0.0 for x in bright],
                "d_face_phase_over_pi_over_10_float_min_max": [round(min(phases) * 10 / np.pi, 9), round(max(phases) * 10 / np.pi, 9)],
                "d_sum_over_2pi_float": round(sum(phases) / (2 * np.pi), 9)}}


def part_records(p7):
    """Numbers on file for the same readings, and their replay with the registered electric exchange."""
    spin = ROOT / DECISION / "spin_measurement"
    radial = json.loads((spin / "radial.json").read_bytes())
    orbital = json.loads((spin / "orbital.json").read_bytes())
    transport = json.loads((spin / "transport.json").read_bytes())
    geo, weak = radial["settings"]
    c1, c2 = p7["C1_planted_type_2_record_code_held"], p7["C2_declared_weak_lift"]
    assert geo["oriented_phase_per_face_radians"] == f"{c1['d_face_phase_in_units_of_pi_over_10']}*pi/10"
    assert weak["oriented_phase_per_face_radians"] == f"{c2['d_face_phase_in_units_of_pi_over_10']}*pi/10"
    assert sorted(geo["chamber_multiplicities_exact"]) == sorted(
        p7["C3_planted_unit_of_face_flux"]["with_compensator_phases_that_R_applies_a_commissioned_operation"][
            "hopping_levels_and_multiplicities_float"].values())
    x, y = file_pair()
    loop_word = [WORDS[x], WORDS[y], WORDS[x][::-1], WORDS[y][::-1]]
    loop_home = sum(run_sequence(loop_word, p)[2] for p in range(12))
    loop_addr = sum(run_sequence(loop_word, p)[0] == p for p in range(12))
    same = sum(run_sequence([WORDS[x], WORDS[y]], p)[4] == run_sequence([WORDS[y], WORDS[x]], p)[4] for p in range(12))
    same_addr = sum(run_sequence([WORDS[x], WORDS[y]], p)[0] == run_sequence([WORDS[y], WORDS[x]], p)[0] for p in range(12))

    def changed_seams(words, port):
        """Internal seams whose flux differs from the flux before the words, from a sharp stock at `port`."""
        flux0 = flux_word(prepared(WEAK_DOWN, VACANT, port)[1])
        return [list(s) for s, f, f0 in zip(SEAMS, run_sequence(words, port)[4], flux0) if f != f0]
    rot = transport["native_receiver_rotation_of_balanced_code"]
    third = tuple(rot["physical_port_permutation"])
    assert [list(e) for e in WORDS[third]] == rot["native_swaps_per_third_turn"] and order(third) == 3
    full = [m["meters"]["bright_vs_idle"] for m in rot["panels"] if m["turn_degrees"] == 360]
    third_home = sum(run_sequence([WORDS[third]] * 3, p)[2] and run_sequence([WORDS[third]] * 3, p)[0] == p for p in range(12))
    free = orbital["original_free_arrival"]["compared_orders"]["opposite_order"]
    fringe = orbital["order_fringe"]
    return {
        "radial_record_face_phase_geometry_and_weak": [geo["oriented_phase_per_face_radians"], weak["oriented_phase_per_face_radians"]],
        "transport_record_full_turn_of_three_120_degree_turns_bright_dark": [sum(m["yes"] for m in full), sum(m["no"] for m in full)],
        "that_word_with_the_registered_electric_exchange_complete_record_home_on_ports": third_home,
        "orbital_record_opposite_orders_at_the_free_receiver_bright_dark": [free["bright"], free["dark"]],
        "orbital_record_commutator_loop_on_the_chamber_bright_dark": [fringe["surveyed_perpendicular_half_turns"]["bright"],
                                                                   fringe["surveyed_perpendicular_half_turns"]["dark"]],
        "orbital_record_sign_sensitive_control_bright_dark": [fringe["programmed_pattern_reflections"]["bright"],
                                                              fringe["programmed_pattern_reflections"]["dark"]],
        "that_pair_of_half_turns": [list(x), list(y)],
        "that_pair_with_the_registered_electric_exchange": {
            "ports": 12, "two_orders_reach_the_same_address": same_addr,
            "two_orders_leave_the_same_flux_word": same,
            "commutator_loop_address_home": loop_addr, "commutator_loop_flux_word_home": loop_home,
            "from_the_arrival_port_seams_changed_by_order_a_then_b": changed_seams([WORDS[x], WORDS[y]], ARRIVAL),
            "from_the_arrival_port_seams_changed_by_order_b_then_a": changed_seams([WORDS[y], WORDS[x]], ARRIVAL),
            "commutator_loop_seams_changed_per_port": [len(changed_seams(loop_word, p)) for p in range(12)],
            "reading": "1 with the field held (H); 1/2 with sharp flux words (S), which a bare spin-1/2 attachment "
                       "also reads"}}


def part8(gen, pairs, zword):
    """Reader checks: which readings of part 2 register a planted link sign, and whether the k-series tests the word.

    The planted sign multiplies the amplitude by -1 when the charge -e stock crosses seam (0, 1), in the registered
    run and reader. The truncated word is the word of the turn about the arrival bearing without its last term.
    """
    sign = {(a, b): (10 if {a, b} == {0, 1} else 0) for s in SEAMS for a, b in (s, s[::-1])}
    g2 = gen[2]
    short = WORDS[g2][:-1]
    short_map = tuple(enact(12, short, GRAPH))
    series = [run_sequence([short] * k, ARRIVAL) for k in range(1, 6)]
    return {"planted_link_sign_on_seam_0_1": plant_battery(sign, gen, pairs, zword),
            "word_of_the_turn_about_the_arrival_bearing_without_its_last_term": {
                "terms": len(short), "port_map": list(short_map), "is_one_of_the_sixty_port_maps": short_map in MAPS,
                "keeps_the_arrival_port": short_map[ARRIVAL] == ARRIVAL,
                "record_from_the_arrival_port_identical_at_k_1_to_5":
                    all(home == ARRIVAL and amp == 1 and same and ok for home, amp, same, ok, _, _ in series)}}


def lean_data(gen):
    """The four port maps of SkyTurn.lean beside this file against the registered data."""
    pattern = r"def (\w+) : Fin 12 → Fin 12 := !\[([\d,]+)\]"
    read = lambda path: {name: tuple(int(x) for x in body.split(","))
                         for name, body in findall(pattern, path.read_text(encoding="utf-8"))}
    here, magnetic = read(HERE / "SkyTurn.lean"), read(ROOT / "Lean/SourceLaw/MagneticVacancy.lean")
    r, s = here["halfR"], here["halfS"]
    return {"turn2_and_turn6_are_the_certificate_maps_of_the_words_[2]_and_[6]":
                here["turn2"] == gen[2] and here["turn6"] == gen[6],
            "halfR_and_halfS_are_turnR_and_turnS_of_SourceLaw.MagneticVacancy":
                (r, s) == (magnetic["turnR"], magnetic["turnS"]),
            "halfR_and_halfS_are_commuting_half_turns_among_the_sixty_port_maps":
                r in MAPS and s in MAPS and order(r) == order(s) == 2 and compose(r, s) == compose(s, r)}


def main():
    selftest()
    table, p1 = part1()
    p2, gen, pairs, zword = part2()
    chi, by_map = characters()
    p3, proj, cycles = part3(chi, gen)
    p4 = part4(gen, cycles)
    p5 = part5(gen, cycles)
    pe = part_e()
    p6 = part6(by_map, pairs)
    p7 = part7(gen, by_map, pairs, zword, chi)
    result = {
        "release": RELEASE, "manifest_sha256": MANIFEST_SHA256, "release_data_read": False, "seed": None,
        "inputs_sha256": {p: sha(p) for p in INPUTS},
        "tile_sha256_decompressed": hashlib.sha256(gzip.decompress((ROOT / TILE_PATH).read_bytes())).hexdigest(),
        "preparation": {"footprint": FOOTPRINT, "source": SOURCE, "receiver": RECEIVER, "arrival_port": ARRIVAL,
                        "receiver_mouths_from_the_registered_tile": MOUTHS,
                        "stock": "lower weak single, code level 5, CHARGE_THIRDS -3"},
        "operation": "booked transport of the stocks of one cell by a port map: the registered word "
                     "compile_rotation(G_cell, g, 0) of booked full exchanges; the analyzers and the parked arm of "
                     "the receiver stay fixed and no pulse acts on the code",
        "part1_booked_transport_on_sharp_records": p1,
        "registered_words": {" ".join(map(str, g)): " ".join(f"{a}-{b}" for a, b in WORDS[g]) for g in MAPS},
        "part2_identity_words": p2,
        "part3_census": p3,
        "part4_address_doublets_about_the_arrival_bearing": p4,
        "part5_reading_d_on_address_filter_families": p5,
        "reading_e_registered": pe,
        "part6_chamber": p6,
        "part7_controls": p7,
        "part8_reader_checks": part8(gen, pairs, zword),
        "records_on_file": part_records(p7),
        "lean_file": lean_data(gen),
    }
    text = compact(result) + "\n"
    assert json.loads(text) == json.loads(json.dumps(result))
    (HERE / "sky-turn.json").write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
