"""Build the serverless spatial replay from native stations and the verified excitation DB."""
import argparse
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import itertools
import json
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
DEPTH = {"l13": 10, "l202": 16}
TILE = 384
DISPOSITIONS = ("unacquired", "original_partner", "third_in_core", "exterior_participant", "passive_partner")
STAR = ("zero_at_both", "lost", "appeared", "different_nonzero", "same_nonzero", "coverage_partial")
AXES = ("X", "Y", "Z")
SEAM_FIELDS = ("source_offset", "partner_offset", "seam_sign", "formation_rank", "bond_work_half_gaps",
               "first_later_quiet_contacts", "second_later_quiet_contacts", "left_face_id", "left_curl",
               "right_face_id", "right_curl", "disposition", "receiver_offset", "incoming_byte",
               "active_axis", "corrected_active", "source_star_sum", "receiver_star_sum", "star_comparison",
               "outbound_clock_steps", "roundtrip_clock_steps", "raw_active", "partner_axis",
               "corrected_partner", "raw_partner", "clock_quadratures", "source_in_core", "partner_in_core")


def screen_point(board, offset):
    """Integer native screen triangle centroid; outside-chart keys keep their identity."""
    if offset is None:
        return None
    depth = DEPTH[board]
    a = b = c = 1
    key = int(offset)
    if not 0 <= key < 4**depth:
        return {"offset": offset, "x": None, "y": None, "z": None}
    for _ in range(depth):
        key, child = divmod(key, 4)
        corner = 2*a + b + c
        if child == 0:
            a = corner
        elif child == 1:
            a, b, c = c, corner, b
        elif child == 2:
            a, b, c = b, c, corner
        else:
            a, b, c = a + c, a + b, b + c
    return {"offset": offset, "x": a, "y": b, "z": c}


def ordered_vertices(board, offsets):
    """Vector of native cell corners in chart coordinates; vertex[slot] labels its outgoing face walk."""
    import numpy as np
    depth = DEPTH[board]
    v = np.broadcast_to(np.eye(3, dtype=np.int32)*(3 << depth), (len(offsets),3,3)).copy()
    offsets = np.asarray(offsets, dtype=np.int64)
    for digit in reversed(range(depth)):
        child = (offsets >> (2*digit)) & 3
        a,b,c = v[:,0],v[:,1],v[:,2]
        ab,bc,ca = (a+b)//2,(b+c)//2,(c+a)//2
        candidates = np.stack([np.stack(t,axis=1) for t in
                               ((a,ab,ca),(b,bc,ab),(c,ca,bc),(ab,bc,ca))], axis=1)
        v = candidates[np.arange(len(child)),child]
    return v


def compact(value):
    return json.dumps(value,ensure_ascii=True,separators=(",",":"),allow_nan=False).encode()


def check(test, message):
    if not test:
        raise ValueError(message)


def native_seams(db, board, graph, rows, keys, core, supplementary):
    import numpy as np
    from ..formation_work import ranks
    if supplementary:
        # A station outside a complete footprint has its own record even when its
        # in-core partner also has one. Always orient the source by its native key.
        query = """SELECT h.station_offset id, h.station_role, h.x, h.y, 0 class_id,
          min(h.station_offset,h.partner_offset) first_offset, max(h.station_offset,h.partner_offset) second_offset,
          NULL first_slot,NULL second_slot,NULL seam_sign,NULL formation_rank,NULL bond_work_half_gaps,
          NULL first_later_quiet_contacts,NULL second_later_quiet_contacts,
          t.source_left_face left_face_id,t.source_left_curl left_curl,
          t.source_right_face right_face_id,t.source_right_curl right_curl,
          coalesce(source.disposition,h.disposition) disposition, source.receiver_offset,source.incoming_byte,
          NULL active_axis,NULL corrected_active,t.source_star_sum,t.receiver_star_sum,t.star_comparison
          FROM unlinked_formed_halves h
          LEFT JOIN unlinked_formed_halves source ON source.board=h.board AND
              source.station_offset=min(h.station_offset,h.partner_offset)
          LEFT JOIN supplemental_contours t ON t.board=h.board AND t.source_offset=source.station_offset
          WHERE h.board=? ORDER BY h.station_offset"""
    else:
        query = """SELECT s.component_id id, NULL station_role, f.x, f.y, f.class_id,
          s.first_offset,s.second_offset,s.first_slot,s.second_slot,s.seam_sign,s.formation_rank,s.bond_work_half_gaps,
          s.first_later_quiet_contacts,s.second_later_quiet_contacts,s.left_face_id,s.left_curl,s.right_face_id,s.right_curl,
          d.disposition,d.receiver_offset,d.incoming_byte,e.active_axis,e.corrected_active,
          t.source_star_sum,t.receiver_star_sum,t.star_comparison
          FROM seams s JOIN footprints f USING(board,component_id)
          JOIN seam_dispositions d ON d.board=s.board AND d.source_offset=s.first_offset
          LEFT JOIN deliveries e ON e.board=s.board AND e.receiver_offset=d.receiver_offset AND e.source_offset=s.first_offset
          LEFT JOIN transport t ON t.board=e.board AND t.receiver_offset=e.receiver_offset AND t.component_id=e.component_id
          WHERE s.board=? ORDER BY s.component_id,s.first_offset,s.first_slot"""
    cursor = db.execute(query, (board,))
    while chunk := cursor.fetchmany(4096):
        left = np.array([r["first_offset"] for r in chunk], dtype=np.int64)
        right = np.array([r["second_offset"] for r in chunk], dtype=np.int64)
        a,b = np.searchsorted(keys,left),np.searchsorted(keys,right)
        check(np.array_equal(keys[a],left) and np.array_equal(keys[b],right),"Missing formation address")
        records = rows[a]
        src_slot,peer_slot = records[:,3],rows[b,3]
        check(np.all(graph[a,src_slot]==b) and np.all(graph[b,peer_slot]==a),"Formation peer mismatch")
        rank_a,rank_b = ranks(records),ranks(rows[b])
        idx = np.arange(len(chunk))
        rank = rank_a[idx,src_slot]
        check(np.all(rank==rank_b[idx,peer_slot]),"Peer rank mismatch")
        codes = records[idx,4+src_slot]
        sign = ((codes&3).astype(int) - ((codes>>2)&3))//2
        check(np.all((codes>>4)==1) and np.all(np.abs(sign)==1),"Missing strict repair")
        after_a = (rank_a>rank[:,None]) & (rank_a!=65535)
        after_b = (rank_b>rank[:,None]) & (rank_b!=65535)
        count_a,count_b = after_a.sum(axis=1),after_b.sum(axis=1)
        if not supplementary:
            # Check both native slot geometries and both canonical min-dart
            # identities. On a face walk reciprocal_slot+1 keeps the original
            # vertex at outgoing slot fixed, so the face anchor is that corner.
            corners = ordered_vertices(board,left)
            peer_corners = ordered_vertices(board,right)
            check(np.array_equal(corners[idx,src_slot],peer_corners[idx,(peer_slot+1)%3]) and
                  np.array_equal(corners[idx,(src_slot+1)%3],peer_corners[idx,peer_slot]),"Gateway charts disagree")
            for key,slot in (("left_face_id",src_slot),("right_face_id",(src_slot+1)%3)):
                faces=np.array([r[key] for r in chunk])
                anchors=ordered_vertices(board,faces//3)[idx,faces%3]
                check(np.array_equal(corners[idx,slot],anchors),"Canonical face geometry differs")
        for i,r in enumerate(chunk):
            source_core,held_core = bool(core[a[i]]),bool(core[b[i]])
            acquired = source_core and records[i,22]==1
            first,second = int(left[i]),int(right[i])
            if not supplementary:
                check((r["first_slot"],r["second_slot"],r["formation_rank"],r["seam_sign"],
                       r["first_later_quiet_contacts"],r["second_later_quiet_contacts"]) ==
                      (int(src_slot[i]),int(peer_slot[i]),int(rank[i]),int(sign[i]),int(count_a[i]),int(count_b[i])),
                      "Catalogue disagrees with native formation")
            receiver, active, corrected, exposure, compensated, raw, partner_axis, partner_bit, partner_raw, clock = (None,)*10
            if acquired:
                rec=records[i]
                receiver=int(keys[graph[a[i],rec[23]]])
                check(receiver==r["receiver_offset"],"Different native terminal destination")
                active, partner_axis = int(rec[34])%4,int(rec[34])//4
                raw,corrected = int(rec[35])%2,int(rec[36])%2
                partner_raw,partner_bit = int(rec[35])//2,int(rec[36])//2
                exposure,compensated = int(rec[40])+256*int(rec[41]),int(rec[42])+256*int(rec[43])
                clock = int(rec[33])
                check(0<exposure<=compensated<65535 and max(active,partner_axis)<3,"Invalid terminal exposure/axis")
                if r["incoming_byte"] is not None:
                    check(r["incoming_byte"]==16+2*raw+corrected,"Corroborating receiver byte differs")
                if r["active_axis"] is not None:
                    check(r["active_axis"]==AXES[active] and r["corrected_active"]==corrected,"Tagged reading differs")
            seam = [first,second,int(sign[i]),int(rank[i]),r["bond_work_half_gaps"],int(count_a[i]),int(count_b[i]),
                    r["left_face_id"],r["left_curl"],r["right_face_id"],r["right_curl"],DISPOSITIONS.index(r["disposition"]),
                    receiver,r["incoming_byte"],active,corrected,r["source_star_sum"],r["receiver_star_sum"],
                    None if r["star_comparison"] is None else STAR.index(r["star_comparison"]),exposure,compensated,
                    raw,partner_axis,partner_bit,partner_raw,clock,int(source_core),int(held_core)]
            yield r["id"],r["station_role"],r["class_id"],r["x"],r["y"],seam


def build(db_path, caches, dest):
    from ..inverse_catalogue import material
    from .transport_topology import reporting_mask
    from ..catalogue import sha256 as file_hash
    from .screen_geometry import screen_coordinates
    import numpy as np
    manifest = {"version":1,"tile_width":TILE,"seam_fields":SEAM_FIELDS,"axes":AXES,
                "dispositions":DISPOSITIONS,"star_comparisons":STAR,
                "row_fields":["native_id","class_id","x","y","station_role","seams"],"boards":{}}
    dest.mkdir(parents=True,exist_ok=True)
    with sqlite3.connect(db_path.resolve().as_uri()+"?mode=ro",uri=True) as db:
        db.row_factory=sqlite3.Row
        manifest["classes"]={str(r["class_id"]):r["native_shape"] for r in db.execute("SELECT * FROM classes")}
        for board in DEPTH:
            hashes={}
            graph,rows,keys=material(caches[board],board,hashes)
            core=reporting_mask(board,caches[board],graph,hashes)
            buckets=defaultdict(list)
            n_seams=0
            for supplemental in (False,True):
                stream=native_seams(db,board,graph,rows,keys,core,supplemental)
                for ident,group in itertools.groupby(stream,key=lambda r:r[0]):
                    group=list(group)
                    _,role,cls,x,y,_=group[0]
                    bucket=[ident,cls,x,y,role,[row[5] for row in group]]
                    buckets[(x//TILE,y//TILE)].append(bucket)
                    if not supplemental:
                        n_seams+=len(group)
            n_fp,n_extra,n_routes,max_span=0,0,0,0
            path=dest/board
            path.mkdir(exist_ok=True)
            tiles={}
            for (tx,ty), items in sorted(buckets.items()):
                n_fp+=sum(item[1]!=0 for item in items)
                n_extra+=sum(item[1]==0 for item in items)
                points=[]; centers=[]
                for ident,cls,x,y,_,seams in items:
                    for seam in seams:
                        n_routes+=int(seam[12] is not None and (cls!=0 or ident==seam[0]))
                        for k in (0,1,12):
                            if seam[k] is not None:
                                points.append(seam[k]);centers.append((x,y,(3<<DEPTH[board])-x-y))
                coords=screen_coordinates(board,points)
                max_span=max(max_span,int(np.max(np.abs(coords-np.asarray(centers)))))
                payload=compact(items)
                archive=gzip.compress(payload,compresslevel=6,mtime=0)
                digest=sha256(archive).hexdigest()
                filename=f"{tx}_{ty}-{digest[:14]}.json.gz"
                (path/filename).write_bytes(archive)
                tiles[f"{tx},{ty}"]=[filename,len(items),len(archive),digest,sha256(payload).hexdigest()]
            expected=db.execute("SELECT * FROM boards WHERE board=?",(board,)).fetchone()
            check(n_fp==expected["expected_footprints"] and n_seams==expected["expected_seams"] and
                  n_extra==db.execute("SELECT count(*) FROM unlinked_formed_halves WHERE board=?",(board,)).fetchone()[0],
                  "Replay coverage differs")
            manifest["boards"][board]={"denominator":3<<DEPTH[board],"address_base":expected["address_base"],
                "domain":expected["domain"],"footprints":n_fp,"supplemental_stations":n_extra,"formation_seams":n_seams,
                "scheduled_acquisitions_by_named_core_source":n_routes,"max_anchor_station_distance":max_span,
                "input_digests":hashes,"tiles":tiles}
            print(board,n_fp,n_seams,n_extra,n_routes,len(tiles),"tiles",flush=True)
        manifest["catalogue_inputs"]={r["name"]:r["sha256"] for r in db.execute(
            "SELECT name,sha256 FROM provenance WHERE name IN ('seam-dispositions.csv.gz','transport-topology.csv.gz',"
            "'formed-inventory.json','signed-shapes.json','supplemental-third-contours.csv.gz','seam-readings.json')")}
    manifest["producer_sha256"]=file_hash(Path(__file__))
    with TemporaryDirectory(dir=dest) as tmp:
        release=Path(tmp)/"manifest.json"
        release.write_bytes(compact(manifest))
        release.replace(dest/"manifest.json")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--db",type=Path,default=HERE/"catalogue.sqlite3")
    parser.add_argument("--l13-cache",type=Path,required=True)
    parser.add_argument("--l202-cache",type=Path,required=True)
    parser.add_argument("--output",type=Path,default=HERE.parents[7]/"experiment-atlas/LSS/data/screen-replay")
    args=parser.parse_args()
    build(args.db,{"l13":args.l13_cache,"l202":args.l202_cache},args.output)
