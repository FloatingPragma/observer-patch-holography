"""Locate the observed weak-pair triple in a complete selected observer's recorded history."""
import argparse
from contextlib import ExitStack
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from ..cloud.reader_bands import digest, stream


def locate(journal, receipt_path, census_path):
    receipt = json.loads(receipt_path.read_text())
    census = json.loads(census_path.read_text())
    if (digest(journal) != receipt["journal_file_sha256"]
            or census["material_sha256"] != receipt["native_input_provenance"]["rows_sha256"]
            or receipt["level"] != census["level"] or receipt["base_seed"] != census["seed"]
            or not receipt["closure_certified"]):
        raise ValueError("The material triple and selected journal must belong to the same complete preparation")
    triple = census["first_idle_lower_third_receiver_in_source_order"]
    roles = {triple[k]: k for k in ("source","original_partner","receiving_observer")}
    found = {}
    key = version = 0
    total = receipt["origin_count"]
    with ZipFile(journal) as archive, ExitStack() as stack:
        keys, versions, observations = [stream(archive,stack,k,typ,total) for k,typ in
                                        (("offset_delta","<u8"),("version_delta","<i4"),("port_and_load","u1"))]
        for start in range(0,total,250_000):
            n = min(250_000,total-start)
            addresses = np.cumsum(np.frombuffer(keys.read(8*n),"<u8"))+key
            times = np.cumsum(np.frombuffer(versions.read(4*n),"<i4"))+version
            bits = np.frombuffer(observations.read(n),"u1")
            for addr,role in roles.items():
                i = int(np.searchsorted(addresses,addr))
                if i < n and int(addresses[i])==addr:
                    slot, load = divmod(int(bits[i]),4)
                    arrived = int(times[i])
                    found[role] = {"origin":addr,"sharp_initial_load":load,"first_receiving_version":arrived,
                                   "native_receiving_slot":slot if arrived else None,
                                   "immediate_supplier":receipt["supplier_offsets_by_native_slot"][slot] if arrived else None}
            key, version = int(addresses[-1]),int(times[-1])
            if key >= max(roles):
                break
    read = sorted(found.values(),key=lambda x:x["first_receiving_version"])
    score = None
    if "source" in found and "original_partner" in found:
        score = sum((found[k]["sharp_initial_load"]-1)**2 for k in ("source","original_partner"))
    return {"release":receipt["release"],"level":receipt["level"],"receiver":receipt["observer_native_address"],
            "journal_sha256":receipt["journal_file_sha256"],"material_census_sha256":digest(census_path),
            "named_material_triple":triple,"recorded_origins_by_role":found,
            "observation_versions_in_order":[x["first_receiving_version"] for x in read],
            "source_partner_symmetric_occupancy_score":score,
            "interpretation":"The named receiving station records the lower weak component. The distant observer's journal carries the triple's reachable initial sharp loads. Its delivered entries have no field for the terminal Z outcome, partner spin comparison or electric charge."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("journal","receipt","census","output"):
        parser.add_argument(name,type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(locate(args.journal,args.receipt,args.census),indent=2)+"\n")
