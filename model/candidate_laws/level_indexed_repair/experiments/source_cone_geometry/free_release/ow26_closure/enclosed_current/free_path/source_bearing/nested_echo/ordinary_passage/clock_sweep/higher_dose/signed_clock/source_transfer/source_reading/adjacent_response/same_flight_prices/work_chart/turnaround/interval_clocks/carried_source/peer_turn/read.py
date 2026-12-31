"""Score the registered peer-turn forecast on the signed journals of all seven arms."""
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE.parent/"read.py"))
ORDER = run_path(str(HERE/"order.py"))
TRACE = run_path(str(HERE/"provenance.py"))["trace"]
LOAD, REGISTER, ROUTE, TICKETS = B["R"]["load"], B["R"]["register"], B["ROUTE"], B["TICKETS"]
REQUEST, REPLY = (12, 5, 0, 7, 16), (16, 29, 14, 5, 12)


def payers(word, home, roster):
    return [roster[home][1][op-3] for op in bytes.fromhex(word) if op >= 3]


def issues_inside(tape, roster, sink, home):
    """Payees of one home after 12's first receipt and before its second in the signed order."""
    pages, parents, order, _, _ = ORDER["ledger"](tape, roster, sink)
    first, last = [e for e in sorted(pages) if e[0] == 12 and not pages[e].sent][:2]
    children = {e: [] for e in pages}
    for event, before in parents.items():
        for p in before:
            children[p].append(event)
    bracket = ORDER["reachable"](first, children, order) & ORDER["reachable"](last, parents, reversed(order))
    return [pages[e].other for e in sorted(bracket) if e[0] == home and pages[e].sent]


def read():
    previous, actual = LOAD(HERE.parent/"books.json.gz"), LOAD(HERE/"books.json.gz")
    forecast = json.loads((HERE/"forecast.json").read_text())
    route = json.loads((HERE.parent/"forecast.json").read_text())["source"]
    _, _, roster, sink, _ = B["F"]["F"]["PRIOR"]["input_opening"]()
    for extra in (previous["enrolled"], actual["roster"]):
        REGISTER(roster, extra)
    price = B["P"]["D"]["PRICE"]
    source, _, _, _, first, _ = price["P"]["inputs"]()
    panel = source["panels"]["97"]
    opening = (panel["source"], panel["trials"][price["F"]["WEAK"]]["books"],
               first["books"]["97"]["flights"]["0"], previous["science"])
    credit, version = {}, {}
    for home in (12, 16, 27):
        word = B["local"](opening, home)
        credit[home], version[home] = sum(op >= 3 for op in word), len(word)
    assert credit[12] == forecast["opening_12_credit"] and credit[16] == forecast["opening_16_credit"]

    arms = actual["arms"]
    assert set(arms) == set(forecast["arms"]) and len(arms) == 7
    science = arms["source-only"]["books"]
    assert science == previous["source"] and "16" not in science
    assert ROUTE(27, science, roster, sink)[0] == route and 16 not in route
    assert (len(route)-1, route[-1]) == (forecast["source_transfers"], forecast["source_endpoint"])
    cuts = {"early": forecast["early_cut"], "late": forecast["late_cut"]}
    assert all(route[k-1:k+1] == [u, v] for u, v, k in cuts.values())

    edges = {}
    for label, (transfers, payees) in forecast["arms"].items():
        row, books = arms[label], arms[label]["books"]
        has_source = label != "motor-only"
        loan = int(label.split("/")[1]) if "/" in label else 0 if has_source else 3
        assert row["grants"] == [[27, version[27], 1]]*has_source + [[16, version[16], loan]]*bool(loan)
        if "/" in label:
            u, v, k = cuts[label.split("/")[0]]
            prefix = row["prefix"]
            assert "16" not in prefix and all(books[h].startswith(w) for h, w in prefix.items())
            assert ROUTE(27, prefix, roster, sink)[0] == route[:k+1]
            assert bytes.fromhex(prefix[str(v)])[-1] == 3+roster[v][1].index(u)
        else:
            assert row["prefix"] == {}
        result = ORDER["analyze"](books, roster, sink, science, route)
        edges[label], _ = TICKETS(books, roster, sink)
        assert result["transfers"] == transfers == sum(edges[label].values())
        assert result["bracket_payees"] == payees
        if has_source:
            # Consecutive receipts at 12 from 27 and 5: its credits 161 and 162.
            assert payers(books["12"], 12, roster)[:2] == [27, 5]
            assert [t[:2] for t in result["projection"]] == list(zip(route, route[1:]))
        else:
            assert payers(books["12"], 12, roster)[:2] != [27, 5] and result["projection"] is None
        if payees:
            takes, turn = forecast["early3_reference_word"]
            assert result["turn_complete"] and payees == turn and result["bracket_receipts"] == takes
            assert set(bytes.fromhex(books["16"])[:3]) == {0, 1, 2}
            assert [e["page"] for e in result["bracket_events"]] == [4, 5, 6, 7, 8, 9]
            assert [credit[16]+e["credit"] for e in result["bracket_events"][:3]] == [
                forecast["reference_turn_credit"]-2+n for n in range(3)]
            assert [e["issue"] for e in result["bracket_issues"]] == [4, 5, 6]
            assert {credit[16]+e["credit"] for e in result["bracket_issues"]} == {forecast["reference_turn_credit"]}
            for chain, sites in ((result["lower_chain"], REQUEST), (result["upper_chain"], REPLY)):
                assert chain and tuple(dict.fromkeys(home for home, _ in chain)) == sites
            assert result["swap5"]["direct"] == [(0, 12), (14, 14)]
        elif has_source:
            assert result["bracket_events"] == [] and result["swap5"] is None
        inside = "no such interval at 12" if payees is None else payees or "none"
        print(label, "transfers", transfers, "payments by 16 inside 12's interval:", inside)

    # Without the loan, 0 makes a full turn inside the same interval and 16 has no entry.
    assert issues_inside(science, roster, sink, 0) == [7, 3, 5]
    assert issues_inside(science, roster, sink, 16) == []
    # Equal funding admitted late gives equal counts on every directed contact and no enclosed entry.
    assert edges["late/3"] == edges["early/3"]
    separate = edges["source-only"]+edges["motor-only"]
    changed = sum(edges["early/3"][arc] != separate[arc] for arc in set(separate) | set(edges["early/3"]))
    assert changed == forecast["independent_arc_discrepancies"]

    joint = arms["early/3"]["books"]
    direct, exchanged = (TRACE(joint, roster, route, flag) for flag in (False, True))
    assert direct["science"] == route and exchanged["science"][:12] == route[:11]+[14]
    assert sorted(path[-1] for path in direct.values()) == sorted(path[-1] for path in exchanged.values())
    assert (exchanged["science"][-1], exchanged["a"][-1]) == (direct["a"][-1], direct["science"][-1])
    assert all(direct[label] == exchanged[label] for label in ("b", "c"))
    for name, routes in (("direct", direct), ("exchanged at 5", exchanged)):
        print(name, {label: (len(path)-1, path[-1]) for label, path in routes.items()})
    print("At 12, credits", credit[12]+1, "and", credit[12]+2, "enclose a full turn at 16 on credit",
          forecast["reference_turn_credit"], "with three or six grants admitted early.")
    print("All seven registered arms, both controls and", changed, "changed contact counts passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    read()
