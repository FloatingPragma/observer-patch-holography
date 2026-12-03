"""Can an ordinary post-formation service carry the local kick marker on the 16 charge-panel routes?"""
import argparse
from collections import Counter
import json
from pathlib import Path

from ....observer_tests.geometry.matched_material_disk import LARGE, read_shard
from ....particles.charge_shape_panel import PUBLIC, SHA
from ....thermal_probes.work.work_probe import observed
from ...row_30.cross_level import level202_rows, require
from ..herald import quiet_return
from .catalogue import fetch_checked, sha256
from .level13 import IDENTITY
from .level202 import CERTIFICATE
from .phase_weighing import selected_bookings


HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "recoil-readiness.json"


def run(cache13, cache202):
    path = fetch_checked(cache13 / "property-measurements.json", PUBLIC, SHA)
    raw = path.read_bytes()
    validated = selected_bookings(raw)
    listed = json.loads(raw)["measurements"]["charge_panel"]["bookings"]
    identity = json.loads(IDENTITY.read_bytes())
    require(identity["passed"] and identity["owners_compared_exhaustively"] == 20*4**13,
            "Level 13 source identity differs")
    manifest = fetch_checked(cache13/"manifest.json", LARGE+"manifest.json", identity["archived_manifest_sha256"])
    entry = json.loads(manifest.read_bytes())["shards"][0]
    graph, rows = read_shard(fetch_checked(cache13/"00000.jlh", LARGE+entry["path"], entry["sha256"]), entry)
    def small(n):
        return tuple(map(int, graph[n])), rows[n]
    cert = json.loads(CERTIFICATE.read_bytes())
    readers = {"l13": small, "l202": level202_rows(cache202, cert)}
    histories = {board: observed(reader) for board, reader in readers.items()}
    require(quiet_return() == 47, "The post-formation quiet-return subspace changed")
    panels = []
    for selection, booking in zip(validated, listed, strict=True):
        board = selection["board"]
        read, history = readers[board], histories[board]
        base = int(cert["key_offset_base"]) if board == "l202" else 0
        source, partner, receiver = [int(booking[k+"_offset"]) for k in ("source", "partner", "receiver")]
        require([int(selection[k])-base for k in ("source","partner","receiver")] == [source,partner,receiver],
                "Charge-panel native addresses differ")
        neighbours, material = read(source)
        require(material[47] == 1 and material[2] == 2 and material[22] == 1 and
                neighbours[material[3]] == partner and neighbours[material[23]] == receiver,
                "The third-receiver booking cannot be corroborated")
        later = {}
        for site, other, label in ((source, partner, "source"), (partner, source, "partner")):
            services = history(site)[2]
            strict = [(d, peer) for d, peer, _, _, choice in services if choice]
            require(len(strict) == 1 and strict[0][1] == other, "Unexpected strict formation")
            rank = strict[0][0]
            if label == "source":
                source_rank = rank
            else:
                require(rank == source_rank, "Partner's formation rank differs")
            later[label] = []
            for d, peer, own, theirs, choice in services:
                if d > rank:
                    require(own == 1 and choice == 0 and theirs in (0,1,2), "Unexpected later operation")
                    later[label].append({"peer_offset": peer, "service_rank": d,
                                         "pre_service_loads": [own, theirs]})
        hand = int(material[33])
        require(0 <= hand < 16, "Unrecorded booked hand")
        panels.append({"board": board, "component_id": selection["component_id"],
                       "source_partner_receiver_offsets": [source,partner,receiver],
                       "formation_rank": source_rank, "later_ordinary_services": later,
                       "terminal_sender_hand_quadratures": hand,
                       "terminal_exposure_counts": [int.from_bytes(material[i:i+2].tobytes(), "little")
                                                    for i in (40,42)]})
    totals = {}
    for board in readers:
        selected = [p for p in panels if p["board"] == board]
        counts = {}
        for end in ("source", "partner"):
            n = [len(p["later_ordinary_services"][end]) for p in selected]
            counts[end] = {"later_services": sum(n), "later_services_per_stock_histogram":
                           dict(sorted(Counter(map(str, n)).items()))}
        totals[board] = {"metered_footprints":len(selected), **counts}
    return {"charge_panel_sha256": SHA, "l13_material_sha256": entry["sha256"],
            "l202_material_sha256": cert["inputs_sha256"], "boards": totals, "sources": panels,
            "ordinary_post_formation_services_transmitting_a_local_internal_kick_marker": 0,
            "source_of_inference": "Every later enrolled contact on either end is quiet. The verified "
                                    "native write-guard-unwrite equals identity on all 47 quiet input "
                                    "columns, including arbitrary single-stock weak superpositions. "
                                    "A local nondestructive marker on that stock stays there through these "
                                    "ordinary services. The terminal reservation transports the original stock "
                                    "to the named third receiver by a separate programmed operation.",
            "native_proper_momentum_recoil_or_stopping_work_reading": None,
            "record_scope": "The 48-byte material encoder stores native loads, reciprocal service appointments, "
                            "reservation, pulse and chart settings, detector clicks, copied outcomes and booked "
                            "clock exposures. It supplies neither calibrated actuator impulse nor kinetic energy "
                            "from stopping a freely released stock. The marker is an internal signed pulse; "
                            "the result concerns ordinary primary contacts on these named histories."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--l13-cache", type=Path, required=True)
    parser.add_argument("--l202-cache", type=Path, required=True, help="Material cache from level202.py")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    output = json.dumps(run(args.l13_cache, args.l202_cache), indent=2, allow_nan=False)+"\n"
    if args.verify:
        require(output == OUTPUT.read_text(), "Recoil readiness deposit differs")
        print("Verified post-formation primary services on all 16 metered routes.")
    else:
        OUTPUT.write_text(output)
        print(json.loads(output)["boards"])
