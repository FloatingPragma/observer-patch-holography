"""Compare authenticated ordinary flight books and the local displays at each reporting home."""

import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "forecast.py"))
READ = P["PASSIVE"]["READ"]
PREP = READ["PREP"]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    expected = json.loads((HERE / "forecast.json").read_text())
    assert P["forecast"]() == expected
    data = load(HERE / "books.json.gz")
    ordinary = load(HERE.parents[1] / "books.json.gz")
    cold = PREP["FREE"].parent
    before = load(cold / "books.json.gz")["202/1477"]
    source = PREP["BASE"]["source_pages"](before, load(cold / "projected/neighbours.json.gz")["202/1477"],5,96)
    assert data.keys() == {f"{h}/{int(p)}" for h in (52,56,0) for p in (False,True)}
    for label, rec in data.items():
        peer, pilot = map(int,label.split("/"))
        assert rec["source"] == source
        base = ordinary["passage" if pilot else "blank"]
        assert rec["flight"] == base["books"] and rec["grants"] == base["grants"]
        own = rec["journals"]["35"]
        marks = [entry["latestForeignCredit"] for entry in own]
        known = [entry["latestForeignCredit"] for entry in rec["journals"][str(peer)]]
        assert [entry["clock"]["credit"] for entry in own] == ([32,33,34,35] if pilot else [32])
        if pilot and peer:
            prediction = expected[str(peer)]
            assert marks == prediction["peer_at_35"] and known == prediction["35_at_peer"]
            assert all(entry["clock"]["laps"] == entry["clock"]["credit"] // 3 for entry in own)
            print(f"Reporter 35 with peer {peer}: own credits 33, 34, 35 carried foreign marks",
                  marks[1:], "; peer received 35 marks", known)
        elif not pilot:
            assert len(own) == 1
        else:
            assert all(marks != entry["peer_at_35"] for entry in expected.values())
            print("Control reporter 0 at observer 35's three targets:", marks[1:])
    # For each direct contact check the local book carries the other native
    # reporter's physical address, not a reused index from a changed opening.
    for peer, in_page in ((52,1),(56,2)):
        journals = data[f"{peer}/1"]["journals"]
        peer_entries = journals[str(peer)]
        target = journals["35"][in_page]
        assert target["peer"] == peer_entries[0]["owner"] == target["contact"][0]
        assert target["owner"] != target["peer"]
    graph, receipts, target = P["PASSIVE"]["records"]()
    reach = P["PASSIVE"]["futures"](graph)
    assert target[0] in reach[receipts[79][0]] and receipts[79][1] in reach[target[2]]
    flight = ordinary["passage"]["books"]
    def inside(a, b):
        assert a[0] == b[0] and a[1] < b[1]
        return list(bytes.fromhex(flight[str(a[0])])[a[1]:b[1]])
    assert inside(*receipts[79]) == inside(*target[1:]) == [2,3]
    assert inside(*receipts[56]) == [0,4]
    assert inside(*receipts[52][1:3]) == [1,4]
    print("Identical local work word [2,3] at 79 and 35 has strictly nested duration.")
    print("All source/flight entries and local funding cuts reproduce their corresponding originals.")


if __name__ == "__main__":
    main()
