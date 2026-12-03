"""Read every fully reporting oriented face and every complete strict footprint on a named electric slice."""
import argparse
import gzip
import hashlib
import json
import sqlite3
from collections import Counter
from contextlib import closing
from pathlib import Path

import numpy as np


def require(value, message):
    if not np.all(value):
        raise ValueError(message)


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def histogram(counter, values):
    keys, counts = np.unique(values, return_counts=True)
    counter.update({str(int(k)): int(n) for k, n in zip(keys, counts)})


class Native:
    def __init__(self, folder, manifest, expected):
        self.registry = json.loads(manifest.read_bytes())
        self.run = self.registry["run"]
        self.base = int(json.loads((folder / "geometry.json").read_bytes())["address_base"])
        self.size = self.registry["owners"]
        self.hashes = {}
        require(digest(manifest) == expected["registry_sha256"], "Unbound run registry")
        for attr, file, dt, width in (
            ("key","keys.u64","<u8",1), ("core","core-mask.u8","u1",1),
            ("graph","neighbors.u32","<u4",3), ("back","reverse.u8","u1",3),
            ("rows","rows.u8","u1",48), ("electric","electric.i8","i1",8),
        ):
            actual = digest(folder / file)
            required = self.registry["files"][self.run + "/material/" + file]["sha256"]
            require(actual == required == expected["files"][file], "Native hash mismatch: " + file)
            self.hashes[file] = actual
            dims = self.size if width == 1 else (self.size, width)
            setattr(self, attr, np.memmap(folder / file, dtype=dt, mode="r", shape=dims))

    def delivery(self, a, b):
        """The smaller-address owner enrolls the terminal material exposure."""
        a, b = (a,b) if self.key[a] < self.key[b] else (b,a)
        rows, fields = self.rows, self.electric
        if rows[a,22] != 1:
            return "no_booked_terminal", None
        s = int(rows[a,23]); r = int(self.graph[a,s]); t = int(self.back[a,s])
        require(r < self.size and t < 3 and self.graph[r,t] == a, "Booked route is nonreciprocal")
        raw, corrected = map(int, rows[a,35:37])
        require(rows[r,37+t] == 16 + 2*(raw&1) + (corrected&1) and
                rows[b,46] == (raw>>1) + 2*(corrected>>1), "Terminal copies disagree")
        require(fields[a,7] == s and fields[r,7] == t and
                np.array_equal(fields[a,3:5], -fields[r,3:5]), "Booked electric copies disagree")
        if r == b or not self.core[r]:
            return ("original_partner" if r == b else "halo_receiver"), None
        axis = int(rows[a,34] & 3)
        outcome = ("lower_z" if not corrected&1 else "upper_z") if axis == 2 else "transverse"
        return outcome, dict(source=str(self.base+int(self.key[a])), partner=str(self.base+int(self.key[b])),
                             receiver=str(self.base+int(self.key[r])), source_row=a, partner_row=b, receiver_row=r,
                             active_axis="XYZ"[axis],corrected_active=corrected&1,
                             booked_outward_thirds=int(fields[a,3]), booked_returned_thirds=int(fields[a,4]))


def face_census(m, block):
    """Canonical orientation follows the remote owner's next counterclockwise slot. Start at its least address."""
    lengths, masks, curls, electric, receivers, joint = (Counter() for _ in range(6))
    examples = {}
    total_three = 0
    for start in range(0, m.size, block):
        end = min(start+block,m.size)
        enrolled = start + np.flatnonzero(m.core[start:end])
        for slot in range(3):
            before = m.graph[enrolled,(slot-1)%3]
            after = m.graph[enrolled,slot]
            mask = (before<m.size) & (after<m.size)
            start_rows, before, after = enrolled[mask],before[mask],after[mask]
            mask = (m.core[before]!=0) & (m.core[after]!=0) & (m.key[start_rows]<m.key[before]) & (m.key[start_rows]<m.key[after])
            origin = start_rows[mask]
            a = origin.copy()
            s = np.full(len(a),slot,dtype=np.intp)
            alive = np.ones(len(a),bool)
            strict_mask = np.zeros(len(a),np.uint8)
            curl = np.zeros(len(a),np.int16)
            field = np.zeros(len(a),np.int16)
            field_read = np.ones(len(a),bool)
            trail = []
            for step in range(6):
                trail.append(a.copy())
                b = m.graph[a,s].astype(np.intp)
                inside = b<m.size
                b[~inside] = a[~inside]
                t = np.where(inside,m.back[a,s],0)
                alive &= inside & (m.core[b]!=0) & (m.key[b]>=m.key[origin])
                opened = m.rows[a,4+s]
                opposite = m.rows[b,4+t]
                charge = m.electric[a,s].astype(np.int16)
                inverse = m.electric[b,t].astype(np.int16)
                require(~alive | ((m.graph[b,t]==a) & (m.back[b,t]==s) & (opened>>4==opposite>>4)
                        & ((opened&3)==((opposite>>2)&3)) & (((opened>>2)&3)==(opposite&3))
                        & np.where(charge==-128,inverse==-128,inverse==-charge)), "Face receipt mismatch")
                strict = opened>>4==1
                strict_mask |= strict.astype(np.uint8)<<step
                curl += np.where(strict,(opened&3).astype(np.int16)-1,0)
                field += np.where(charge==-128,0,charge)
                field_read &= charge!=-128
                a,s = b,(t.astype(np.intp)+1)%3
                closed = alive & (a==origin) & (s==slot)
                if not closed.any():
                    continue
                length = step+1
                require(length in (5,6), "Short native face")
                lengths[str(length)] += int(closed.sum())
                for setting, n in zip(*np.unique(strict_mask[closed],return_counts=True)):
                    nmarks=int(setting).bit_count()
                    masks[f"{length} sides, {nmarks} strict"] += int(n)
                triplet = closed & np.isin(strict_mask,(0b010101,0b101010)) if length==6 else np.zeros(len(a),bool)
                total_three += int(triplet.sum())
                histogram(curls,curl[triplet])
                histogram(electric,field[triplet & field_read])
                electric["unread"] += int((triplet & ~field_read).sum())
                for idx in np.flatnonzero(triplet):
                    tags, proofs, marks, primary = [], [], [], []
                    for k in range(6):
                        if not int(strict_mask[idx]) & (1<<k):
                            continue
                        one,two = int(trail[k][idx]),int(trail[(k+1)%6][idx])
                        tag,proof = m.delivery(one,two)
                        if proof is not None:
                            proofs.append(proof)
                        tags.append(tag)
                        marks.append([str(m.base+int(m.key[j])) for j in (one,two)])
                        outslot=int(np.flatnonzero(m.graph[one]==two)[0])
                        rank=int(m.rows[one,8+2*outslot])+256*int(m.rows[one,9+2*outslot])
                        link=int(m.electric[one,outslot])
                        backslot=int(m.back[one,outslot])
                        require(m.electric[two,backslot]==-link and m.rows[one,3]==outslot and m.rows[two,3]==backslot
                                and m.electric[one,6]-m.electric[one,5]==link,"Three-mark strict receipt differs")
                        primary.append(dict(slot=outslot,reverse_slot=backslot,formation_rank=rank,
                            before_load=int(m.rows[one,4+outslot]&3),partner_before_load=int(m.rows[two,4+backslot]&3),
                            primary_flux_thirds=link,reverse_primary_flux_thirds=-link,
                            initial_charge_thirds=int(m.electric[one,5]),settled_charge_thirds=int(m.electric[one,6])))
                    kind = ",".join(sorted(tags)); receivers[kind] += 1
                    e = str(int(field[idx])) if field_read[idx] else "unread"
                    joint[f"collar {curl[idx]}, electric {e}"] += 1
                    example_key = "lower_z" if "lower_z" in tags else "upper_z" if "upper_z" in tags else "other"
                    face_id=3*int(m.key[origin[idx]])+slot
                    if example_key not in examples or face_id<examples[example_key]["face_id"]:
                        examples[example_key] = dict(face_id=face_id,
                            start_address=str(m.base+int(m.key[origin[idx]])),start_row=int(origin[idx]),start_slot=slot,
                            collar_sum=int(curl[idx]),electric_circulation_thirds=int(field[idx]) if field_read[idx] else None,
                            strict_oriented_edges=marks,signed_strict_readings=primary,three_terminal_records=tags,third_receipts=proofs)
                alive &= ~closed
    require(total_three == sum(curls.values()) == sum(receivers.values()) == sum(electric.values()), "Three-mark denominators disagree")
    return dict(closed_faces_by_length=lengths,marked_seams_by_face=masks,alternating_three_strict_hexagons=total_three,
                three_mark_collar_sum=curls,three_mark_electric_circulation_thirds=electric,
                three_mark_joint_face_readings=joint,three_mark_booked_receivers=receivers,examples=examples)


def open_db(folder, ref):
    blob = (folder / ref["file"]).read_bytes()
    require(hashlib.sha256(blob).hexdigest()==ref["compressed_sha256"], "Compressed index mismatch")
    data = gzip.decompress(blob)
    require(hashlib.sha256(data).hexdigest()==ref["sha256"], "Expanded index mismatch")
    db=sqlite3.connect(":memory:")
    db.deserialize(data)
    return db


def footprint_census(folder, catalogue):
    with closing(open_db(folder,catalogue["search"])) as db:
        counts = {}
        for col in ("third_receipts","lower_z","upper_z"):
            counts[col] = dict(db.execute(f"SELECT {col}, count(*) FROM footprints GROUP BY {col} ORDER BY {col}"))
        shape = [dict(shape=s,footprints=n,lower_z=lo,upper_z=up) for s,n,lo,up in db.execute(
            "SELECT shape,count(*),sum(lower_z),sum(upper_z) FROM footprints GROUP BY shape ORDER BY shape")]
        three = [dict(component_id=i,shape=s,anchor_offset=a,row_index=r,lower_z=lo,upper_z=up) for i,s,a,r,lo,up in db.execute(
            "SELECT component_id,shape,anchor_offset,row_index,lower_z,upper_z FROM footprints WHERE third_receipts>=3 ORDER BY component_id")]
    for case in three:
        i = case["component_id"]; part = next(x for x in catalogue["parts"] if x["first"]<=i<=x["last"])
        with closing(open_db(folder,part)) as db:
            db.row_factory=sqlite3.Row
            case["receivers"]=[dict(x) for x in db.execute(
                "SELECT source_offset,partner_offset,receiver_offset,source_row,partner_row,receiver_row,active_axis,corrected_active,"
                "booked_outward_thirds,booked_returned_thirds FROM deliveries WHERE component_id=? ORDER BY source_offset",(i,))]
    require(sum(counts["third_receipts"].values())==catalogue["meta"]["totals"]["footprints"],"Missing footprint")
    require(sum(k*v for k,v in counts["third_receipts"].items())==catalogue["meta"]["totals"]["deliveries"], "Missing delivery")
    return dict(multiplicities=counts,totals=catalogue["meta"]["totals"],signs_by_shape=shape,
                footprints_with_at_least_three_distinct_third_receivers=three)


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    for name in ("native","registry","catalogue","audit","output"):
        cli.add_argument(name,type=Path)
    cli.add_argument("--block",type=int,default=65536)
    args=cli.parse_args()
    cat_file=args.catalogue/"catalogue.json"
    cat=json.loads(cat_file.read_bytes()); audit=json.loads(args.audit.read_bytes())
    require(audit["catalogue_sha256"]==digest(cat_file) and audit["registry_sha256"]==digest(args.registry)
            and audit["all_core_formed_owners_accounted"] and audit["opposite_face_walk_checked"], "Incomplete catalogue audit")
    require(not cat["partial_pilot"] and cat["release"]=="20261203-electric-seams-v1","Unexpected release")
    m=Native(args.native,args.registry,cat["source_hashes"])
    out=dict(schema="oph.electric-small-slice-lepton-census.v1",run=m.run,release=cat["release"],
             reporting_owners=m.registry["reporting_owners"],buffered_owners=m.size,address_base=str(m.base),
             registry_sha256=digest(args.registry),catalogue_sha256=digest(cat_file),audit_sha256=digest(args.audit),
             source_hashes=m.hashes,reader_sha256=digest(Path(__file__)),footprints=footprint_census(args.catalogue,cat),
             faces=face_census(m,args.block))
    args.output.write_text(json.dumps(out,indent=2,sort_keys=True)+"\n")
    print(m.run, out["faces"]["alternating_three_strict_hexagons"], out["faces"]["three_mark_collar_sum"], flush=True)


if __name__=="__main__":
    main()
