"""Trace the formation, later ordinary work and booked delivery for the 16 tagged sources."""
import argparse
from collections import Counter
import json
from pathlib import Path

from ..herald import quiet_return
from ..maintenance import collar
from .catalogue import sha256


HERE = Path(__file__).resolve().parent
SOURCE = HERE / "recoil-readiness.json"
RESULT = HERE / "screen-traces.json"


def run():
    archive = json.loads(SOURCE.read_text())
    bookings = json.loads((HERE / "phase-weighing.json").read_text())["named_candidates"]
    names = {(b["board"], b["component_id"]) for b in bookings}
    if quiet_return() != 47:
        raise ValueError("Changed native quiet-return action")
    cases, counts = [], Counter()
    for source in archive["sources"]:
        board, key = source["board"], source["component_id"]
        donor, partner, receiver = source["source_partner_receiver_offsets"]
        if (board, key) not in names:
            raise ValueError("Work and detector preparations differ")
        events = []
        for role in ("source", "partner"):
            for event in source["later_ordinary_services"][role]:
                own, peer = event["pre_service_loads"]
                reading = collar(own, peer)
                if own != 1 or reading["strict_guard"] != 0:
                    raise ValueError("Unexpected primary service on a formed half")
                # Quiet restoration is the identity on these whole stock columns.
                # At a fixed external preparation, both load-energy assignments
                # therefore agree on the complete before/after sharp material word.
                events.append({"end": role, "rank": event["service_rank"], "peer": event["peer_offset"],
                               "incoming_loads": [own, peer], "staged_collar": reading,
                               "site_work_and_bond_work_in_gaps_at_return": [0, 0]})
                counts[role + "_services"] += 1
                counts["staged_coin_entropy_" + str(reading["staged_coin_entropy_bits"]) + "_bit"] += 1
        encountered = any(e["end"] == "source" and e["peer"] == receiver for e in events)
        counts["source_had_earlier_quiet_service_with_eventual_receiver"] += int(encountered)
        cases.append({"board": board, "component_id": key, "formation_rank": source["formation_rank"],
                      "forming_pair_offsets": [donor, partner], "booked_receiver_offset": receiver,
                      "ordinary_contacts_after_formation": events,
                      "eventual_receiver_had_earlier_quiet_contact_with_sender": encountered})
    if len(cases) != len(names):
        raise ValueError("Incomplete source portfolio")
    return {"source_sha256": sha256(SOURCE), "counts": dict(counts), "cases": cases,
            "scope": "The archived records fix the ordinary primary contacts and the distinct programmed "
                     "terminal transfer. Staged coin entropies are calculated for the specified local tap on "
                     "fresh replicas. Each zero work entry is the net sharp site/bond work of that single "
                     "quiet return with exterior loads fixed. Total microscopic expenditure, a free spatial "
                     "path, proper transit duration and vacuum-subtracted rest energy are unmeasured."}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    report = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if cli.parse_args().verify:
        if report != RESULT.read_text():
            raise SystemExit("Screen trace differs from stored readings")
        print("Verified the 16 source traces and conditional quiet-work and stage-entropy readings.")
    else:
        RESULT.write_text(report)
