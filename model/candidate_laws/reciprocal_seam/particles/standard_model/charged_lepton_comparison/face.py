"""Find the marked face with the most distinct lower-Z receipts, before any weighing."""
from collections import Counter, defaultdict
from contextlib import closing
import json
import sqlite3

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.flux_settling_20261203.small_slice_leptons.measure import (
    Native, digest, open_db,
)

RUN = "level202-r7904"
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
CATALOGUE = "288263d7ac90aeccaa828def34a8ed7deef9c4886a909f983947e0ce71854f86"
CENSUS = "48f20897940a57ce7dce73db9480c217eb872149cdf44ea726fe4dd52425fbec"


def charged_faces(folder, catalogue):
    for part in catalogue["parts"]:
        with closing(open_db(folder, part)) as db:
            db.row_factory = sqlite3.Row
            footprints = db.execute("SELECT component_id FROM footprints WHERE lower_z>0 AND edges>=3")
            for footprint in footprints:
                component = footprint["component_id"]
                deliveries = db.execute(
                    "SELECT source_offset, partner_offset, receiver_offset FROM deliveries "
                    "WHERE component_id=? AND active_axis='Z' AND corrected_active=0", (component,)
                )
                lower = {(a, b): receiver for a, b, receiver in deliveries}
                by_face = defaultdict(list)
                for seam in db.execute("SELECT * FROM seams WHERE component_id=?", (component,)):
                    for face in (seam["left_face_id"], seam["right_face_id"]):
                        by_face[face].append(seam)
                for face, seams in by_face.items():
                    ends = {(s["first_offset"], s["second_offset"]) for s in seams}
                    if len(ends) != 3 or len({x for pair in ends for x in pair}) != 6:
                        continue
                    receipts = {pair: lower[pair] for pair in ends & lower.keys()}
                    if receipts:
                        yield component, face, seams, receipts


def gateway(native, ports, row, slot, allow_unread=False):
    peer = int(native.graph[row, slot])
    assert peer < native.size
    back = int(native.back[row, slot])
    assert native.core[row] and native.core[peer] and native.graph[peer, back] == row
    assert native.back[peer, back] == slot
    left, right = (int(native.electric[row, slot]), int(native.electric[peer, back]))
    if left == -128:
        assert allow_unread and right == -128
        readings = [None, None]
    else:
        assert left == -right
        readings = [left, right]
    return dict(owners=[int(native.key[row]), int(native.key[peer])], slots=[slot, back],
                ports=[int(ports[row, slot]), int(ports[peer, back])], primary_thirds=readings)


def original_rim(native, ports, face_id, rows):
    offset, first_slot = divmod(face_id, 3)
    [start] = [row for row in rows if native.key[row] == offset]
    row, slot = start, first_slot
    records = []
    for _ in range(6):
        edge = gateway(native, ports, row, slot, allow_unread=True)
        records.append(edge)
        row, slot = int(native.graph[row, slot]), (edge["slots"][1]+1)%3
    assert (row, slot) == (start, first_slot)
    assert {edge["owners"][0] for edge in records} == {int(native.key[r]) for r in rows}
    return records


def marked_turn_face(native, ports, example):
    """Reconstruct the signed survey's first lower-tagged example in its recorded face order."""
    row, slot = example["start_row"], example["start_slot"]
    rows, rim, marks, sources = [], [], [], []
    for i in range(6):
        rows.append(row)
        edge = gateway(native, ports, row, slot)
        rim.append(edge)
        peer = int(native.graph[row, slot])
        if native.rows[row, 4+slot] >> 4 == 1:
            marks.append(i)
            tag, proof = native.delivery(row, peer)
            if tag == "lower_z":
                sources.append((i, int(proof["receiver"])-native.base))
        row, slot = peer, (edge["slots"][1]+1)%3
    assert (row, slot) == (example["start_row"], example["start_slot"]) and len(set(rows)) == 6
    assert marks == [0,2,4] and 3*int(native.key[rows[0]])+slot == example["face_id"]
    [(i, receiver)] = sources
    left, right = rows[i], rows[(i+1)%6]
    left_slot, right_slot = rim[i]["slots"]
    loads = [int(native.rows[r, 4+s]) & 3 for r,s in ((left,left_slot),(right,right_slot))]
    assert sorted(loads) == [0,2]
    [out] = [s for s, peer in enumerate(native.graph[right]) if peer not in rows]
    return dict(face_id=example["face_id"], rim=rim, marked_edge_indices=marks, birth_edge=i,
                precursor_loads=loads, archived_lower_receiver=receiver,
                parking_gateway=gateway(native, ports, right, out))


def read_face(observations):
    run = observations / RUN
    manifest = run / "manifest.json"
    root = observations / "audits" / (RUN + "-defect-catalogue")
    catalogue_file = root / "catalogue/catalogue.json"
    census_file = root / "assays" / (RUN + ".json")
    assert (digest(manifest), digest(catalogue_file), digest(census_file)) == (MANIFEST, CATALOGUE, CENSUS)
    catalogue = json.loads(catalogue_file.read_bytes())
    census = json.loads(census_file.read_bytes())["faces"]
    found = list(charged_faces(catalogue_file.parent, catalogue))
    multiplicities = Counter(len(tags) for _, _, _, tags in found)
    independent = Counter()
    for labels, count in census["three_mark_booked_receivers"].items():
        n_lower = labels.split(",").count("lower_z")
        if n_lower:
            independent[n_lower] += count
    assert multiplicities == independent
    work = Counter(tuple(sorted(s["bond_work_half_gaps"] for s in seams)) for _, _, seams, _ in found)
    # A tie would be recorded as such and would require a new selection rule.
    [(component, face_id, seams, receipts)] = [case for case in found if len(case[3]) == max(multiplicities)]
    material = run / "material"
    native = Native(material, manifest, catalogue["source_hashes"])
    assert digest(material / "ports.u8") == native.registry["files"][RUN + "/material/ports.u8"]["sha256"]
    ports = np.memmap(material / "ports.u8", dtype="u1", mode="r", shape=(native.size, 3))
    rim = {s[end] for s in seams for end in ("first_row", "second_row")}
    pairs = []
    for seam in sorted(seams, key=lambda s: s["formation_rank"]):
        a, b = seam["first_row"], seam["second_row"]
        slot, back = seam["first_slot"], seam["second_slot"]
        birth = gateway(native, ports, a, slot)
        assert native.graph[a, slot] == b and native.back[a, slot] == back
        assert birth["owners"] == [seam["first_offset"], seam["second_offset"]]
        rank = int.from_bytes(native.rows[a, 8+2*slot:10+2*slot].tobytes(), "little")
        assert rank == seam["formation_rank"] == int.from_bytes(native.rows[b, 8+2*back:10+2*back].tobytes(), "little")
        loads = [int(native.rows[r, 4+s]) & 3 for r, s in ((a, slot), (b, back))]
        assert sorted(loads) == [0, 2] and all(native.rows[r, 4+s] >> 4 == 1 for r, s in ((a,slot),(b,back)))
        tag, proof = native.delivery(a, b)
        archived_receiver = receipts.get(tuple(birth["owners"]))
        assert archived_receiver == (int(proof["receiver"])-native.base if tag == "lower_z" else None)
        # The off-face gateway is determined by the trivalent wiring at the first endpoint.
        [exit_slot] = [i for i, row in enumerate(native.graph[a]) if row not in rim]
        outlet = gateway(native, ports, a, exit_slot)
        assert archived_receiver is None or outlet["owners"][1] == archived_receiver
        pairs.append(dict(birth=birth, rank=rank, precursor_loads=loads,
                          settled_charge_thirds=[int(native.electric[r, 6]) for r in (a, b)],
                          archived_terminal=tag, archived_receiver=archived_receiver,
                          bond_work_half_gaps=seam["bond_work_half_gaps"], outlet=outlet))
    assert len({p["outlet"]["owners"][1] for p in pairs}) == 3
    return dict(run=RUN, release=native.registry["release"], address_base=str(native.base),
                manifest_sha256=MANIFEST, catalogue_sha256=CATALOGUE, census_sha256=CENSUS,
                complete_hexagons=census["closed_faces_by_length"]["6"],
                alternating_faces=census["alternating_three_strict_hexagons"],
                tagged_faces_by_lower_receipts=dict(sorted(multiplicities.items())),
                bond_work_half_gap_triples={",".join(map(str,k)): v for k,v in sorted(work.items())},
                component=component, face_id=face_id, pairs=pairs, original_rim=original_rim(native,ports,face_id,rim),
                marked_turn=marked_turn_face(native, ports, census["examples"]["lower_z"]))
