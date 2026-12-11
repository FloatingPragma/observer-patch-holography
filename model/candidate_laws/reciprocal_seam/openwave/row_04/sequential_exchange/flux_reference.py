"""Calibrate the parity read across a prepared circulation on the actual Level 8 path."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import sympy as sp

from ....electric import CHARGE_THIRDS, DOUBLE, VACANT, repair_terms, swap_term
from .native_readout import HELD_PAIR_CHART, MANIFESTS, terminal_effects
from .router import WEAK_UP, dressed_sector


# Close the loop through C-A-B-D, directed from A to B. All other face and material
# services are parked throughout these commissioned preparations and readbacks.
CYCLE = (1238650, 1238651, 1238649, 1238602, 1238603, 1238600, 1238648, 1238628, 1238631, 1238629)
RECEIPT = Path(__file__).with_name("flux-reference.json")


def archive_edges(root):
    manifest = (root / "level8/manifest.json").read_bytes()
    if sha256(manifest).hexdigest() != MANIFESTS["level8"]:
        raise ValueError("Wrong release")
    files = json.loads(manifest)["files"]
    arrays = {}
    for name, dtype, width in (("rows.u8", "u1", 48), ("neighbors.u32", "<u4", 3),
                               ("reverse.u8", "u1", 3)):
        path = f"level8/material/{name}"
        blob = (root / path).read_bytes()
        if sha256(blob).hexdigest() != files[path]["sha256"]:
            raise ValueError(f"Unexpected {name}")
        arrays[name] = np.frombuffer(blob, dtype).reshape(-1, width)
    graph, back, rows = (arrays[n] for n in ("neighbors.u32", "reverse.u8", "rows.u8"))
    result = []
    for i, first in enumerate(CYCLE):
        second = CYCLE[(i+1) % len(CYCLE)]
        sl = list(graph[first]).index(second)
        sr = int(back[first, sl])
        if int(graph[second, sr]) != first or not (rows[first, 7] & (1 << sl) and rows[second, 7] & (1 << sr)):
            raise ValueError("Missing mutually enrolled return link")
        result.append([first, second, sl, sr, int(rows[first, 4+sl]), int(rows[second, 4+sr])])
    return {"level8_manifest_sha256": MANIFESTS["level8"], "directed_cycle_endpoints_slots_primary": result}


def prepare(direction):
    """Carry the double around the loop, then restore the vacancy through neutral stocks."""
    n = len(CYCLE)
    opened = [VACANT, DOUBLE] + [WEAK_UP] * (n-2)
    stocks, flux = opened.copy(), [0]*n
    bookings = []

    def exchange(i, j):
        edge = i if (i+1) % n == j else j
        k = (edge+1) % n
        if {edge, k} != {i, j}:
            raise ValueError("An exchange must be on one enrolled seam")
        update = swap_term(stocks[edge], stocks[k], flux[edge])
        stocks[edge], stocks[k], flux[edge] = update.left, update.right, update.flux
        bookings.append([CYCLE[i], CYCLE[j]])

    position = 1  # double prepared at B
    for _ in range(n):
        other = (position+direction) % n
        exchange(position, other)
        position = other
    # The cycle has only one double. Avoid it while bringing the neutral
    # vacancy back to A via C. These remaining swaps cannot change a flux.
    position = stocks.index(VACANT)
    while position != 0:
        other = (position+1) % n
        if CHARGE_THIRDS[stocks[position]] or CHARGE_THIRDS[stocks[other]]:
            raise ValueError("Vacancy restoration touched a charged stock")
        exchange(position, other)
        position = other
    if stocks != opened or flux != [3*direction]*n:
        raise ValueError("Complete preparation did not restore the stocks and write the circulation")
    divergence = [flux[i]-flux[i-1] for i in range(n)]
    if any(divergence):
        raise ValueError("The prepared difference has a source at a cycle site")
    return {"bookings": bookings, "all_stocks_restored": True,
            "induced_flux_change_thirds": flux, "divergence_change_thirds": divergence}


def translated_readings():
    words, unshifted, _ = dressed_sector(VACANT, DOUBLE)
    c = sp.Symbol("c", integer=True)
    shift = lambda w: (w[0], tuple(f+c for f in w[1]))
    translated = [shift(w) for w in words]
    current_terms = repair_terms(VACANT, DOUBLE)
    if [(t.left,t.right,t.collar,t.amplitude,t.flux+c) for t in current_terms] != [
            (t.left,t.right,t.collar,t.amplitude,t.flux) for t in repair_terms(VACANT,DOUBLE,c)]:
        raise ValueError("The strict write depends on the opening circulation")
    swaps = []
    for edge in range(3):
        block = sp.zeros(4)
        for j, (stocks, flux) in enumerate(translated):
            update = swap_term(stocks[edge], stocks[edge+1], flux[edge])
            target = (stocks[:edge]+(update.left, update.right)+stocks[edge+2:],
                      flux[:edge]+(update.flux,)+flux[edge+1:])
            block[translated.index(target),j] = update.amplitude
        if block != unshifted[edge]:
            raise ValueError("Translated exchange does not preserve the dressed-word amplitudes")
        swaps.append(block)
    eye = sp.eye(4)
    ca, ab, bd = swaps
    h = lambda s: (eye+s+sp.I*(eye-s))/2
    split = h(bd)*h(ca)
    route = (ca*ab*ca*split.H*ab*split).applyfunc(sp.expand)
    source = eye[:, 1:3]
    parity_swap = source.H*ab*source
    records = {}
    for sign, desired in (("even", -3), ("odd", 0)):
        relative = [sp.expand(w[1][1]-c) for w in translated]
        pointer = sp.diag(*(int(value == desired) for value in relative))
        returned = (route.H*pointer*route*source).applyfunc(sp.expand)
        target = (sp.eye(2) + (1 if sign == "even" else -1)*parity_swap)/2
        if returned != source*target:
            raise ValueError("Calibrated reading changed the returned parity component")
        records[sign] = {str(v): int(v+desired) for v in (-3,0,3)}
    # At a fixed final active charge, each path feeding the terminal comparison
    # gets the same additive c. Equality of unread field words, hence each
    # released terminal effect, survives the translation.
    for charge in CHARGE_THIRDS[4:6]:
        fields = {sp.expand(t.flux+c + charge-CHARGE_THIRDS[t.left]) for t in current_terms}
        if fields != {c+charge-CHARGE_THIRDS[VACANT]}:
            raise ValueError("Terminal alternatives remain distinguishable in the translated sector")
    terminal_effects(VACANT, DOUBLE)
    if records["even"]["3"] != records["odd"]["0"]:
        raise ValueError("Expected identical raw reading for different parities")
    return {"opening_values_thirds": [-3,0,3], "raw_outward_A_by_parity_and_opening": records,
            "calibrated_outward_A_thirds": {"even": -3, "odd": 0},
            "raw_zero_at_A_and_B": ["even on +3 circulation", "odd on zero circulation"],
            "symbolic_domain": "any common integer circulation on this isolated cycle, no free field steps"}


def run():
    if len(set(CYCLE)) != len(CYCLE) or (CYCLE[-1], *CYCLE[:3]) != HELD_PAIR_CHART:
        raise ValueError("Not the same four-owner chart")
    return {"prepared_from_reference": {str(3*s): prepare(s) for s in (-1,1)},
            "zero_control": "no circulation bookings", "read": translated_readings()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="mounted release observations directory")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = {"simulation": run()}
    if args.archive:
        result["archive"] = archive_edges(args.archive)
    if args.verify:
        stored = json.loads(RECEIPT.read_bytes())
        if any(stored[k] != v for k, v in result.items()):
            raise ValueError("Circulation and record receipt differs")
    print(json.dumps(result, indent=2))
