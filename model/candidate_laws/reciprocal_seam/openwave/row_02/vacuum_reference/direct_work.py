"""Compare two resting-aperture work strokes on the authenticated rank-20 birth."""

import argparse
from fractions import Fraction as F
from itertools import pairwise
import json
from pathlib import Path

from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_DOWN, WEAK_UP
from ....electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from ...row_09.field_source_threshold import closed_loop, optics, pulse
from ..measurement_audit.field_proxy import graph_for


HERE = Path(__file__).resolve().parent
CAMERAS = HERE.parents[6] / "large-defect-collider/docs/LSS/data/player-electric"
ANCHOR = HERE.parent / "energy_exchange/charge-echo.json"
RECEIPT = HERE / "direct-work.json"


def read(record, edges, field, stocks):
    assert all(field.enclosed([site]) == CHARGE_THIRDS[stock] for site, stock in stocks.items())
    return {
        "receiverStock": stocks[record["receiver"]],
        "receiverChargeThirds": str(field.enclosed([record["receiver"]])),
        "stockWord": list(stocks.values()),
        "electricThirds": [str(field.read(*edge)) for edge in edges],
    }


def strokes(chart, circulation, coin, kind):
    rim, tree = chart["rim"], chart["referenceTree"]
    source, partner, receiver, parking = (chart[key] for key in ("source", "partner", "receiver", "parking"))
    loop, links = closed_loop(rim), list(pairwise(tree))
    edges = loop + links
    stocks = dict.fromkeys(rim + tree, VACANT)
    stocks[partner] = DOUBLE
    for label, site in enumerate(tree[2:], 1):
        stocks[site] = label
    initial = dict.fromkeys(loop, 3 * circulation)
    initial.update(zip(links, (0, -3, -2, -1), strict=True))
    field = ElectricField(edges, initial, faces=[rim])

    def apply(a, b, term):
        field.apply_term(a, b, term)
        stocks[a], stocks[b] = term.left, term.right
        assert field.enclosed([a]) == CHARGE_THIRDS[term.left]
        assert field.enclosed([b]) == CHARGE_THIRDS[term.right]

    def exchange(a, b):
        term = swap_term(stocks[a], stocks[b], field.read(a, b))
        assert term.amplitude == 1
        apply(a, b, term)

    charged = kind in ("charged_delivery", "lower_to_upper")
    outgoing = WEAK_DOWN if charged else WEAK_UP
    assert stocks[source] == VACANT
    terms = repair_terms(stocks[source], stocks[partner], field.read(source, partner))
    born, = (term for term in terms if term.collar[0] == coin and term.left == outgoing)
    assert born.amplitude ** 2 == F(1, 4)
    apply(source, partner, born)
    magnetic = pulse(field, edges, rim, F(0))
    if kind == "blank":
        exchange(source, parking)
    schedule = [(source, receiver)]
    if kind == "lower_to_upper":
        exchange(source, receiver)
        schedule = [(receiver, source), (source, partner), (source, receiver)]

    begin = read(chart, edges, field, stocks)
    begin_energy = optics(field, edges, rim, magnetic)
    for a, b in schedule:
        exchange(a, b)
    end = read(chart, edges, field, stocks)
    field_change = optics(field, edges, rim, magnetic) - begin_energy
    for a, b in reversed(schedule):
        exchange(a, b)
    assert read(chart, edges, field, stocks) == begin
    assert optics(field, edges, rim, magnetic) == begin_energy

    # Two countermodels for assigning stock energy. Their closed ledger is
    # indistinguishable after the field change, even with vacancy and double fixed.
    energies = [0, 4, 4, 4, 2, 5, 9]
    load = [0, 1, 1, 1, 1, 1, 2]
    shifted = [F(e + n) + F(2 * q, 3) for e, n, q in zip(energies, load, CHARGE_THIRDS, strict=True)]
    ref_ledgers = []
    for assignment in (energies, shifted):
        local = assignment[end["receiverStock"]] - assignment[begin["receiverStock"]]
        combined = sum(assignment[b] - assignment[a] for a, b in zip(begin["stockWord"], end["stockWord"], strict=True))
        assert combined == 0
        ref_ledgers.append({"receiverChange": str(local), "otherMaterialChange": str(combined - local)})

    return {
        "coin": coin, "circulation": circulation, "stroke": kind, "bookings": schedule,
        "referenceMagneticInE": str(magnetic), "fieldChange": str(field_change),
        "inverseFieldChange": str(-field_change), "restored": True,
        "before": begin, "after": end, "countermodelLedgers": ref_ledgers,
    }


def study(cameras):
    anchor = json.loads(ANCHOR.read_bytes())
    rows, graph = graph_for(cameras, "face")
    camera = json.loads((cameras / "face.json").read_bytes())
    rim = anchor["rim"]
    source, partner = anchor["source"], anchor["excludedNeutralPartner"]
    slot = rows[source][4].index(partner)
    assert rows[source][6][slot] >> 4 == 1 and rows[source][7][slot] == anchor["birthRank"] == 20
    assert rows[source][8][slot] == -3 and camera["run"] == "level202-r3000"
    tree = [source, partner, *anchor["compensatingColorPorts"]]
    assert all(b in graph[a] for a, b in [*closed_loop(rim), *pairwise(tree)])
    chart = {"source": source, "partner": partner, "receiver": rim[1],
             "parking": rim[-1], "rim": rim, "referenceTree": tree}
    cases = ("blank", "neutral_delivery", "charged_delivery", "lower_to_upper")
    panels = [strokes(chart, circulation, coin, kind)
              for circulation in (-1, 0, 1) for coin in (0, 1) for kind in cases]
    stock_transitions = [(0, 0), (0, 4), (0, 5), (5, 4)]
    for panel in panels:
        case = cases.index(panel["stroke"])
        drive = F(1, 2) + F(2 * panel["circulation"], 3)
        expected_energy = [0, 0, drive, -drive - F(1, 2)][case]
        assert F(panel["fieldChange"]) == expected_energy
        assert (panel["before"]["receiverStock"], panel["after"]["receiverStock"]) == stock_transitions[case]
    return {
        "run": camera["run"], "release": camera["release"], "cameraSha": anchor["cameraSha"],
        "chart": chart, "stockWordOrder": list(dict.fromkeys(rim + tree)),
        "fieldUnit": "staggered squared-electric-field action unit",
        "receiverPreparation": "vacant on fresh matched replicas; wiring and birth are archived",
        "panels": panels,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cameras", type=Path, default=CAMERAS)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = study(args.cameras)
    encoded = json.dumps(result, indent=2) + "\n"
    if args.verify:
        if encoded != RECEIPT.read_text():
            raise ValueError("The direct work receipt does not reproduce")
        print("Verified 24 paired strokes, their inverses, gauge budgets and two material ledgers.")
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
