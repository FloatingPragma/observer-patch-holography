"""Match the bilateral tickets and test both proposed radial dilution calibrations."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RADII = (2, 3, 4, 5)


def tickets(pages, roster, sink):
    sends, takes, debits = Counter(), Counter(), Counter()
    for key, tape in pages.items():
        u = int(key)
        doors, payers = roster[u]
        for op in bytes.fromhex(tape):
            assert 0 <= op < 6
            if op < 3:
                sends[u, doors[op]] += 1
                debits[u] += 1
            else:
                v = payers[op - 3]
                assert v >= 0
                takes[v, u] += 1
    assert {edge: n for edge, n in sends.items() if edge[1] != sink} == takes
    return sends, debits


def cut_contacts(roster, sink):
    seen = {0}
    rim = {0}
    cuts = {}
    for radius in range(1, 6):
        edges = [(u, v) for u in sorted(rim) for v in roster[u][0] if v not in seen]
        assert all(v != sink and u in roster[v][0] for u, v in edges)
        if radius in RADII:
            cuts[radius] = set(seen), edges
        rim = {v for _, v in edges}
        seen.update(rim)
    return cuts


def read_panel(panel):
    roster = {int(k): v for k, v in panel["roster"].items()}
    cuts = cut_contacts(roster, panel["sink"])
    site = panel["store"]
    books = {k: tickets(p, roster, panel["sink"]) for k, p in panel["books"].items()}
    # Verify the independent non-gravitational assay at the initially missing store.
    for name, expected in (("full", 1), ("empty", 2)):
        prices = [n for n in (1, 2) if books[f"bid-{name}/{n}"][1][site]]
        assert min(prices) == expected
    flows = {}
    for source in ("central", "displaced", "store"):
        payer = panel["displaced"] if source == "displaced" else 0
        assert not books[f"{source}/0"][0]
        for dose in (24, 96):
            sent, debits = books[f"{source}/{dose}"]
            retained = sum(n for (_, v), n in sent.items() if v == site) - debits[site]
            assert retained == int(source == "store")
            flows[source, dose] = []
            for inside, edges in cuts.values():
                assert payer in inside
                outward = sum(sent[u, v] for u, v in edges)
                inward = sum(sent[v, u] for u, v in edges)
                assert outward - inward == dose - retained * int(site in inside)
                flows[source, dose].append((outward, inward))
    ruler = {k: tickets(p, roster, panel["sink"])[1] for k, p in panel["ruler"].items()}
    predictions = {}
    for dose in (24, 96):
        assert panel["ruler"][f"0/{dose}"] == panel["books"][f"central/{dose}"]
        centre = ruler[f"0/{dose}"]
        areas = []
        for _, edges in cuts.values():
            total = Fraction()
            for _, v in edges:
                remote = ruler[f"{v}/{dose}"]
                distance2 = Fraction(
                    centre[0] + remote[v] - centre[v] - remote[0], 3 * dose
                )
                assert distance2 > 0
                total += 1 / distance2
            areas.append(total)
        predictions[dose] = [dose * a / areas[0] for a in areas]
    return [len(edges) for _, edges in cuts.values()], flows, predictions


def read_stores(panel):
    roster = {int(k): v for k, v in panel["roster"].items()}
    cuts = cut_contacts(roster, panel["sink"])
    sites = panel["sites"]
    assert len(panel["rows"]) == 8
    assert sites == [min(v for _, v in cuts[r][1]) for r in (2, 3, 4)]
    forecasts = set()
    for mask, trial in enumerate(panel["rows"]):

        def count(pages):
            return tickets(pages, roster, panel["sink"])

        def deficits(pulse):
            sent, _ = count(trial[pulse])
            flux = [
                sum(sent[u, v] - sent[v, u] for u, v in edges)
                for _, edges in cuts.values()
            ]
            assert flux[0] == (96 if pulse == "first" else 24)
            return tuple(a - b for a, b in zip(flux, flux[1:]))

        first = deficits("first")
        second = deficits("second")
        forecasts.add(first)
        assert second == (0, 0, 0)
        for phase, predicted in (("before", first), ("after", second), ("end", second)):
            for u, saving in zip([0, *sites], (0, *predicted), strict=True):
                debits = [
                    count(trial["bids"][f"{phase}/{u}/{n}"])[1][u] for n in (1, 2)
                ]
                assert [n > 0 for n in debits] == [saving == 0, True]
        assert first == tuple((mask >> i) & 1 for i in range(3))
    assert len(forecasts) == 8


def main():
    panels = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert set(panels) == {
        f"{level}/{seed}" for level in (2, 3, 202) for seed in (1477, 2026)
    }
    stores = json.loads(gzip.decompress((HERE / "stores.json.gz").read_bytes()))
    assert stores.keys() == panels.keys()
    for name, panel in sorted(panels.items()):
        areas, flows, predictions = read_panel(panel)
        assert areas == [6, 12, 18, 27]
        assert all(areas[0] * r * r != areas[j] * 4 for j, r in enumerate(RADII) if j)
        read_stores(stores[name])
        print(name, "contacts", areas, "out/in at 96", flows["central", 96])
        for dose, guesses in predictions.items():
            assert guesses[0] == dose and min(guesses[1:]) > dose
            print(
                "  budget",
                dose,
                "predicted with work ranges",
                [round(float(x), 3) for x in guesses],
            )
    print(
        "All 48 three-store forecasts and repeat pulses checked against independent bids."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
