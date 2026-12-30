"""Check bids, conservation, directed itineraries and the histories the clocks distinguish."""

import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "forecast.py"))
PARENT = run_path(str(HERE.parent / "read.py"))
route = F["P"]["FREE_READ"]["recorded_route"]


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data, offices, stock0, hand0 = F["calibration"]()
    future = json.loads((HERE/"forecast.json").read_text())
    held = json.loads(gzip.decompress((HERE/"books.json.gz").read_bytes()))
    assert future.keys() == held["books"].keys()
    for name, contacts in held["roster"].items():
        u = int(name)
        assert u not in offices or offices[u] == contacts
        offices[u] = contacts
    sink = data["sink"]
    compared = {}
    for key, guess in future.items():
        q = int(key.split("+")[0])
        books = held["books"][key]
        prior = data["panels"][str(q)]
        # Check every numbered original working payment against its matching receipt.
        edge_counts, _ = F["BASE"]["tickets"](prior["source"], offices, sink)
        outgoing = sum(n for (u,_),n in edge_counts.items() if u == 5)
        incoming = sum(n for (_,u),n in edge_counts.items() if u == 5)
        assert [outgoing,incoming] == guess["readings"]["source_counts"]
        source = stock0.copy()
        source[5] += q
        for (u,v),n in edge_counts.items():
            source[u] -= n
            if v != sink:
                source[v] += n
        assert source[5] == stock0[5] == 1 and q == outgoing-incoming
        weak = prior["trials"][F["WEAK"]]
        PARENT["HELD"]["CHECK"]["tickets"](weak, source, offices, sink)
        s, h, _ = F["prepare"](q,data,offices,stock0,hand0)
        if key.endswith("+317"):
            assert s[317] == 0 and books["deposit"] == {}
            s[317] += 1
        else:
            assert books["deposit"] is None
        for name, (one,two) in books["bids"].items():
            u = int(name)
            price = 1 if one else 2
            assert (two is None) == bool(one)
            assert price == guess["prices"][name] == 2-s[u]
            first, _ = route(u, one or two, offices, sink)
            assert len(first) == 2
            if u in h:
                assert offices[u][0][h[u]] == first[1]
        walks = {}
        for name, tape in books["flights"].items():
            u = int(name)
            walk, _ = route(u, tape, offices, sink)
            assert walk == guess["paths"][name]
            assert all(s[x] == 1 for x in walk[:-1]) and s[walk[-1]] == 0
            walks[u] = walk
        compared[key] = s, h, walks
        print(key, "source issues/receipts", outgoing,incoming, "0-probe legs",len(walks[0])-1,
              "clock transfers", [(i,j) for i,j in zip(walks[0],walks[0][1:]) if {i,j}&{18,35}])
    a, b = (data["panels"][q] for q in ("97","98"))
    for home in ("18","35"):
        assert a["source"][home] == b["source"][home]
        assert a["trials"][F["WEAK"]]["books"][home] == b["trials"][F["WEAK"]]["books"][home]
    tickets = {}
    for q, panel in ((97,a),(98,b)):
        tickets[q] = F["receipt_of_interest"](panel,offices)["ticket_7_to_18_27"]
    assert [tickets[q][0] for q in (97,98)] == [(162,81),(163,82)]
    assert tickets[97][1] == tickets[98][1]
    topped, control = compared["97+317"], compared["98"]
    assert topped[0] == control[0]
    assert sum(topped[1][u] != control[1][u] for u in topped[1]) == 13
    assert topped[2][18] == control[2][18] == compared["97"][2][18]
    assert topped[2][0][:3] == [0,5,12] and control[2][0][:3] == [0,5,14]
    assert topped[2][0] == compared["97"][2][0] + [376]
    contacts = F["BASE"]["load_file"](F["FREE"] / "contacts.json.gz")["202/1477"]
    depth = F["P"]["FREE_READ"]["ranges"](0, {int(u): v for u,v in contacts.items()}, sink)
    assert (depth[317], depth[376]) == (11,12)
    # Both branches have positive reports on 18's own book for this comparison.
    for label, recipient in (("95",7), ("98",35)):
        tape = bytes.fromhex(held["books"][label]["flights"]["0"]["18"])
        assert len(tape) == 2 and tape[0] >= 3 and tape[1] < 3
        assert offices[18][1][tape[0]-3] == 7 and offices[18][0][tape[1]] == recipient
    print("7→18 payment 27 (sender page/credit, receiver page/credit):", tickets)
    print("Equalized inventories; 13 previously signed next doors differ; 18-purchase repeats all 22 transfers.")


if __name__ == "__main__":
    main()
