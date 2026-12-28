"""Score both local defects at every paid cut using independent work and signed assays."""

from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
tools = runpy.run_path(
    str(HERE.parents[1] / "matter/signed/repeated_incidence/check.py")
)
meter, read_books, assay, signed = (
    tools[k] for k in ("meter", "read_books", "assay", "signed")
)


def readings(row, roster, reporters, weights, offsets):
    door_terms = assay(row["assay"], roster, offsets)
    assert set(door_terms) == set(reporters)
    holding = {}
    for key, task in row["prices"].items():
        u = int(key)
        local, pairs = read_books(task["words"], roster)
        events = local[u]
        assert all(io == "out" and bit == 0 for io, _, bit in events)
        sides = [roster[key][0].index(v) for _, v, _ in events]
        assert len(sides) == task["free"] + 1 == sum(pairs.values())
        assert all(k == (j + 1) % 3 for j, k in zip(sides, sides[1:]))
        assert task["cost"] in (1, 2) and (task["cost"] == 1 or not task["free"])
        if u in offsets:
            assert door_terms[u] == offsets[u][sides[0]]
        holding[u] = 2 + task["free"] - task["cost"]
    # All unpriced sites are unchanged on these cuts: deposits and every scientific
    # ticket are accounted for below. Only differences of the totals are used.
    local_charge = Counter(
        {
            u: signed(b + weights.get(u, 0) * holding.get(u, 0))
            for u, b in door_terms.items()
        }
    )
    return Counter(holding), local_charge


def changes(new, old):
    return {u: v for u in new.keys() | old.keys() if (v := signed(new[u] - old[u]))}


def check(panel, roster, support, reporters):
    arc, onward, sites = panel["arc"], panel["onward"], panel["sites"]
    source, target = arc[0], arc[-1]
    weights, offsets = meter(roster, support, reporters)
    q = signed(weights[source])
    word = [signed(weights.get(u, 0)) for u in arc]
    assert word == ([q, 0, q] if len(arc) == 3 else [q, 0, -q, 0, q])
    assert weights.get(onward, 0) == 0 and q in (-1, 1)
    assert len(sites) == 7 and len(reporters) == 85 and len(weights) == 36
    arms = panel["arms"]
    assert [(a["source"], a["vacancy"]) for a in arms] == [
        (False, False),
        (True, False),
        (False, True),
        (True, True),
    ]
    base, reference = readings(arms[0]["reads"][0], roster, reporters, weights, offsets)
    assert base == Counter({u: int(u != onward) for u in sites})
    terminal_changes = {}
    for a in arms:
        launch, hole = a["source"], a["vacancy"]
        assert a["grants"] == ([source] if launch else [])
        path = (arc if hole else [*arc, onward]) if launch else []
        assert len(a["frames"]) == max(0, len(path) - 1)
        assert len(a["reads"]) == len(a["frames"]) + 1
        balance = base.copy()
        balance[source] += launch
        balance[target] -= hole
        native = Counter({source: q * launch, target: -q * hole})
        for i, row in enumerate(a["reads"]):
            if i:
                u, v = path[i - 1 : i + 1]
                local, pairs = read_books(a["frames"][i - 1], roster)
                assert pairs == {(u, v, 0): 1} and local[v] == [("in", u, 0)]
                assert balance[u] == 2
                balance[u] -= 1
                balance[v] += 1
                native[u] -= weights.get(v, 0)
                native[v] += weights.get(v, 0)
            h, charge = readings(row, roster, reporters, weights, offsets)
            assert h == balance and set(h) == set(sites)
            measured = changes(charge, reference)
            assert measured == {u: signed(n) for u, n in native.items() if signed(n)}
            assert signed(sum(measured.values())) == signed(q * (launch - hole))
        terminal_changes[launch, hole] = (balance, measured)
    holdings, remnant = terminal_changes[True, True]
    assert holdings == base
    expected = (
        {source: q, arc[1]: -q}
        if len(arc) == 3
        else {source: q, arc[1]: q, arc[2]: -q, arc[3]: -q}
    )
    assert expected == remnant
    assert terminal_changes[True, False][0] == base + Counter({onward: 1})
    assert arms[1]["frames"][: len(arc) - 1] == arms[3]["frames"]
    assert not arms[0]["frames"] and not arms[2]["frames"]


if __name__ == "__main__":
    with gzip.open(HERE / "books.json.gz") as file:
        data = json.load(file)
    assert len(data["panels"]) == 8 and len(data["rosters"]) == 2
    coverage = set()
    cuts = 0
    for panel in data["panels"]:
        check(
            panel,
            data["rosters"][panel["priority"]],
            data["support"],
            data["reporters"],
        )
        coverage.add((panel["priority"], panel["arc"][0], len(panel["arc"])))
        cuts += sum(len(a["reads"]) for a in panel["arms"])
    assert coverage == {
        (p, s, n) for p in (0, 1) for s in (32670726, 32674326) for n in (3, 5)
    }
    print(
        f"32 crossed preparations and {cuts} assayed cuts. Both initial charges are independently readable."
    )
    print(
        "On capture the work differences cancel. Two or four signed local changes survive, according to route."
    )
