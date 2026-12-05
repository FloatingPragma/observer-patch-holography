"""Second method for the exchange, its controls, and the booked full turn of one stock on one cell.

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/spin_and_exchange/junction_control.py

Part 1. The smallest junction of the row 7 pattern (six-site ring 0..5 with hub 1, spur 6, sources at 0 and 2).
Amplitudes and flux shifts come from the registered swap_term; the flux ledger and the overlap reader are written
here and share no code with exchange.py. The reader compares the final stocks and the final seam fluxes of the
reference and exchange arms and multiplies the amplitudes. Native coherence on the 36 ordered code-basis inputs,
then two planted laws run through the same replay and reader: a Jordan-Wigner hop sign (fermionic occupation in
the site order) and a per-hop sign on charge -e stocks only (a local phase that cancels). A reader that ignores the
field record is also run, and an antisymmetric lower/double preparation is read natively.
Part 2. One cell, registered compile_rotation (row 2) and registered ElectricField on CELL_SEAMS: five booked
72-degree turns of a lower single about port 0, with the address and the flux on all 30 seams after the full turn.
Writes junction-control.json beside this file.
"""
import hashlib
import json
import os
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))
from model.candidate_laws.reciprocal_seam.electric import ElectricField, swap_term  # noqa: E402
from model.executable_model.carrier import CELL_SEAMS, cell  # noqa: E402

RELEASE = "20261203-electric-seams-v1"
CERT = "model/candidate_laws/reciprocal_seam/coupled/gauge/atomic-rechart.json"
INPUTS = [CERT, "model/candidate_laws/reciprocal_seam/electric.py", "model/executable_model/carrier.py",
          "model/candidate_laws/reciprocal_seam/openwave/row_02/compact_lepton_tag.py"]
VAC, UP, LOW, DBL = 0, 4, 5, 6
LABELS = range(1, 7)

EDGES = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (0, 5), (1, 6)]
A, HUB, B, SPUR = 0, 1, 2, 6
WORDS = {
    "reference": [(A, HUB), (HUB, SPUR), (SPUR, HUB), (HUB, A), (B, HUB), (HUB, B)],
    "tree": [(A, HUB), (HUB, SPUR), (B, HUB), (HUB, A), (SPUR, HUB), (HUB, B)],
    "ring_cw": [(B, 3), (3, 4), (4, 5), (A, HUB), (HUB, B), (5, A)],
}


def run(word, x, y, planted=None):
    stocks = [VAC] * 7
    stocks[A], stocks[B] = x, y
    flux = {e: Fraction(0) for e in EDGES}
    amp = 1
    for p, q in word:
        assert stocks[q] == VAC and stocks[p] != VAC
        e = (min(p, q), max(p, q))
        t = swap_term(stocks[p], stocks[q], flux[e] if p < q else -flux[e])
        flux[e] = t.flux if p < q else -t.flux
        if planted == "jordan_wigner":
            lo, hi = min(p, q), max(p, q)
            amp *= (-1) ** sum(1 for s in range(lo + 1, hi) if stocks[s] != VAC)
        if planted == "local_minus_on_lower" and stocks[p] == LOW:
            amp *= -1
        stocks[p], stocks[q] = t.left, t.right
        amp *= t.amplitude
    return tuple(stocks), tuple(flux[e] for e in EDGES), amp


def kernel(name, planted=None, ignore_field=False):
    ref = {xy: run(WORDS["reference"], *xy, planted) for xy in product(LABELS, repeat=2)}
    ex = {xy: run(WORDS[name], *xy, planted) for xy in product(LABELS, repeat=2)}
    return {(uv, xy): a0 * a1 for xy, (s1, f1, a1) in ex.items() for uv, (s0, f0, a0) in ref.items()
            if s1 == s0 and (ignore_field or f1 == f0)}


def coherence(M, psi, phi):
    """<reference arm | exchange arm> for the product preparation psi (source 0) x phi (source 2); real amplitudes."""
    return sum(m * psi[uv[0]] * phi[uv[1]] * psi[xy[0]] * phi[xy[1]] for (uv, xy), m in M.items())


def delta(k):
    return {i: (1 if i == k else 0) for i in LABELS}


def part1():
    out = {}
    pairs = {"lower,lower": (LOW, LOW), "upper,upper": (UP, UP), "double,double": (DBL, DBL),
             "lower,double": (LOW, DBL), "lower,upper": (LOW, UP)}
    for name in ("tree", "ring_cw"):
        for planted in (None, "jordan_wigner", "local_minus_on_lower"):
            for ignore in (False, True):
                M = kernel(name, planted, ignore)
                out[f"{name} | planted={planted} | reader_ignores_field={ignore}"] = {
                    "nonzero_entries": len(M), "entries": sorted({str(v) for v in M.values()}),
                    "c": {k: str(coherence(M, delta(a), delta(b))) for k, (a, b) in pairs.items()}}
    # antisymmetric lower/double preparation (entangled, two stocks that differ in load): native reading
    M = kernel("tree")
    psi = {(LOW, DBL): 1, (DBL, LOW): -1}
    c = Fraction(sum(m * psi.get(uv, 0) * psi.get(xy, 0) for (uv, xy), m in M.items()), sum(x * x for x in psi.values()))
    out["tree | native | antisymmetric (lower,double) - (double,lower) preparation"] = str(c)
    return out


def part2():
    import networkx as nx
    from model.candidate_laws.reciprocal_seam.openwave.row_02.compact_lepton_tag import compile_rotation
    cert = json.loads((ROOT / CERT).read_text())
    maps = [tuple(r["map"]) for r in cert["port_maps_and_native_word_witnesses"]]

    def order(g):
        x, n = list(range(12)), 0
        while True:
            x = [g[i] for i in x]
            n += 1
            if x == list(range(12)):
                return n
    rotor = next(g for g in maps if g[0] == 0 and order(g) == 5)
    graph = nx.Graph()
    graph.add_nodes_from(range(12))
    graph.add_edges_from(CELL_SEAMS)
    word = compile_rotation(graph, rotor, 0)
    car = cell()
    results = {"rotor": list(rotor), "swaps_per_turn": len(word)}
    for start in (1, 0):
        stocks = [VAC] * 12
        stocks[start] = LOW
        field = ElectricField(car.seams, faces=car.faces())
        amp, path = 1, [start]
        for _ in range(5):
            for p, q in word:
                t = swap_term(stocks[p], stocks[q], field.read(p, q))
                field.apply_term(p, q, t)
                stocks[p], stocks[q] = t.left, t.right
                amp *= t.amplitude
            path.append(stocks.index(LOW))
        changed = sum(1 for a, b in car.seams if field.read(a, b) != 0)
        results[f"lower single starting at port {start}"] = {
            "address_after_each_turn": path, "returns_home": path[-1] == start, "amplitude": str(amp),
            "seams": len(car.seams), "seams_with_net_flux_change_after_full_turn": changed}
    return results


if __name__ == "__main__":
    res = {"release": RELEASE, "release_data_read": False, "seed": None,
           "inputs_sha256": {p: hashlib.sha256((ROOT / p).read_bytes()).hexdigest() for p in INPUTS},
           "part1_junction": part1(), "part2_booked_full_turn": part2()}
    (HERE / "junction-control.json").write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res, indent=1))
