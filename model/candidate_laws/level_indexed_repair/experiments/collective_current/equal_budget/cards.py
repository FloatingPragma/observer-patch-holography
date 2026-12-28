"""Build the five Collider frames from measured local books and the finite balance."""

import argparse
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def frame(label, substrate, observer, clock, reading, values):
    return {"label": label, "substrate": substrate, "observer": observer,
            "clock": clock, "reading": reading,
            "values": [{"label": k, "value": str(v)} for k, v in values]}


def cards():
    report = json.loads((HERE / "readings.json").read_text())
    local = json.loads((HERE / "local.json").read_text())
    residue = json.loads((HERE / "residues.json").read_text())
    first = local[0]["example"]
    a, b = first["arms"]
    before = [s["priorWitnessFirst"] for s in (a, b)]
    assert [a["source"], b["source"], first["originalWitness"], first["commonFurtherSource"]] == [3, 12, 3, 6]
    assert first["differingStationsNow"] == [12]
    now = [s["nextProbe"]["12"]["first"] for s in (a, b)]
    same = [s["nextProbe"]["3"] for s in (a, b)]
    assert same[0]["doors"] == same[1]["doors"]
    rows = {v["dose"]: v for v in report["trials"][0]["selectedPairComparisons"]}
    at_min = rows[108]
    l, r = at_min["firstPayment"]
    assert l[:3] == r[:3] == [19, 2, 16]
    before53, altered = [v for v in residue["trials"] if v["dose"] == 53]
    return {
        "id": "equal-budget", "title": "Where does the source difference go after collection?",
        "rows": ["OW-04"],
        "preparation": "Two whole Level 0 spheres under level-indexed repair. Compare equal-sized releases at different stations. Wait for collection, then fund one fresh ordinary probe per independently repeated experiment.",
        "scope": "These probes measure the mechanical memory of the settled medium. The old paid books survive. Identifying a freely travelling particle or its electric charge requires another measurement.",
        "frames": [
            frame("Find the only local witness",
                  "Release one unit at 3 or one at 12 on the same cleared seed-1901 background. After collection, try every working station as a fresh probe source.",
                  "Observer 3 and its two possible receivers",
                  f"Observer 3 pays at its own credit {before[0][4]} in both arms.",
                  f"Only 3 pays a different first door. If 3 made the original release, its new probe goes to {before[0][2]}. If 12 made it, the probe goes to {before[1][2]}.",
                  [("Fresh stations per arm", len(a["nextDoors"])), ("Different first doors", 1)]),
            frame("Give both arms the same disturbance",
                  "After the original collection, release one more unit at 6 in each arm. Let it clear, then repeat all the fresh probes.",
                  "Observer 3, observer 12 and their receiving neighbours",
                  f"Observer 12 pays at credit {now[0][4]} in both arms. Observer 3 pays at credits {same[0]['first'][4]} and {same[1]['first'][4]}.",
                  f"Observer 3 now takes the same {len(same[0]['doors'])}-payment route to collection. Only 12 pays a different first door.",
                  [("12 pays after release at 3", now[0][2]), ("12 pays after release at 12", now[1][2])]),
            frame("Find a dose that erases every first-door difference",
                  "Release 107, 108 or 109 units at 2 versus the same number at 36. The measured contact map fixes 108 as the earliest possible collision for any distinct pair.",
                  "All 38 working observers on each whole sphere",
                  "Each probe begins after collection and ends at its own final paid ticket.",
                  "At dose 108 every complete probe route agrees on both spheres. One unit below and above, the doors separate again.",
                  [(f"Different doors at {dose}, seed 1901", len(rows[dose]["differentFirstDoors"])) for dose in (107, 108, 109)]),
            frame("Compare the receipts on an identical route",
                  "After the two 108-unit releases on seed 1901, probe from 19. The operators match every payment through to collection.",
                  "19 sends to 16. Collector 36 issues the final ticket.",
                  f"19 starts at credits {l[4]} and {r[4]}. Observer 16 receives at its own credits {l[7][1]} and {r[7][1]}.",
                  f"The same {at_min['heldProbeLengths'][0]}-payment route starts with different door-ticket numbers. The earlier books still distinguish the exposures.",
                  [("First ticket after release at 2", l[5]), ("First ticket after release at 36", r[5]),
                   ("Earlier counts at collector 36", " / ".join(str(e["36"]) for e in at_min["collectionByPayer"]))]),
            frame("Read the old dose after further activity",
                  "After each source collection, give both arms the same further 14 units. The reader gets only the two maps of fresh paid doors, the contact map and the proposed source pair.",
                  "The 38 observers pool their first payments",
                  "Each operator reads its next payment after its arm clears. The reader uses no absolute clock or old ticket numbers.",
                  "For sources 2 versus 36 the shared doors determine accumulated dose modulo 108. An unequal later grant changes that reading, so it cannot date the original release.",
                  [("Matched continuation after 53", before53["readResidue"]),
                   ("One more at the respective donors", altered["readResidue"]),
                   ("Matched continuation after 108", next(v["readResidue"] for v in residue["trials"] if v["dose"] == 108))]),
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    target = HERE / "replay.json"
    raw = json.dumps(cards(), indent=2, ensure_ascii=False) + "\n"
    if args.record:
        target.write_text(raw)
    assert raw == target.read_text()
    print("Five equal-budget frames match the measured comparisons.")
