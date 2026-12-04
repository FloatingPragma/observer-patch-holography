"""Read the centre's own primary contacts, separately from its later journal."""

import argparse
import json
from pathlib import Path

import numpy as np

from .sphere_scale import read_inputs, reciprocal_rows
from .settled import check

HERE = Path(__file__).resolve().parent


def measure(archive):
    pins = json.loads((HERE / "provenance.json").read_text())
    out = {}
    versions = (2582, 3000, 7904)
    for r in versions:
        name = f"level202-r{r}"
        m, g, a, _ = read_inputs(archive, name, pins)
        centre = int(g["center_index"])
        graph, offer, readings, fields = reciprocal_rows(a, np.array([centre]))
        row, field = readings[0], fields[0]
        depths = np.frombuffer(row[8:14].tobytes(), dtype="<u2")
        nr_ids = graph[0].astype(np.int64)
        file = f"{name}/material/keys.u64"
        key_pin = m["files"][file]
        check((archive / file).stat().st_size == key_pin["bytes"] == m["owners"]*8,
              "Different native labels")
        keys = np.memmap(archive / file, mode="r", dtype="<u8", shape=(m["owners"],))
        check(int(keys[centre])+int(g["address_base"]) == int(g["center"]), "Different centre address")
        neighbors = keys[nr_ids].tolist()
        contacts = []
        for s in np.argsort(depths):
            if not offer[0,s]:
                continue
            back = a["reverse.u8"][centre,s]
            check(np.array_equal(a["rows.u8"][nr_ids[s],8+2*back:10+2*back], row[8+2*s:10+2*s])
                  and a["core-mask.u8"][nr_ids[s],0] == 1, "Facing depth or coverage not corroborated")
            word = int(row[4+s])
            contacts.append({"rank": int(depths[s]), "neighbor_offset": neighbors[s],
                             "center_then_peer_pre_contact_load": [word & 3, (word >> 2) & 3],
                             "status": ("quiet", "strict")[word >> 4],
                             "signed_flux_change_thirds": int(field[s])})
        out[name] = {"manifest_sha256": pins["runs"][name]["manifest_sha256"],
                     "central_offset": int(keys[centre]),
                     "local_initial_final_load": row[:2].tolist(),
                     "local_initial_final_sharp_charge_thirds": field[5:7].tolist(),
                     "primary_readings": contacts,
                     "terminal_clock_quadrature_byte": int(row[33]),
                     "terminal_status": int(row[22])}
    rows = [{k:v for k,v in x.items() if k != "manifest_sha256"} for x in out.values()]
    check(rows[0] == rows[1] == rows[2], "Central records differ across nested cuts")
    check([r["rank"] for r in rows[0]["primary_readings"]] == [6,15,19]
          and all(r["status"] == "quiet" and r["signed_flux_change_thirds"] == 0 for r in rows[0]["primary_readings"])
          and rows[0]["terminal_clock_quadrature_byte"] == 255,
          "Different central opening")
    return {"release":pins["release"],"runs":out,
            "scope":"Observer 0 names the central receiver, and its first home record is zero only on its own history. "
                    "This separate receipt checks primary contacts. Their dependency ranks are not durations. "
                    "The centre has no primary strict write and no native terminal hand in this archive. "
                    "The journal carries its initial home reading and does not timestamp a repair origin or synchronize observers."}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("--output",type=Path,default=HERE/"first-repair-clock.json")
    p.add_argument("--verify",action="store_true")
    a=p.parse_args()
    s=json.dumps(measure(a.archive),indent=2)+"\n"
    if a.verify:
        check(s == a.output.read_text(), "Contact readout differs")
    else:
        a.output.write_text(s)
