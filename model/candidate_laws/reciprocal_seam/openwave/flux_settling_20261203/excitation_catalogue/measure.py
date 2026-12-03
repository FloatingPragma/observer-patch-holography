"""Index the actually acquired excitation classes and distinguish complete footprints from single-owner stock."""
import argparse
from collections import Counter
from contextlib import closing
import gzip
from hashlib import file_digest, sha256
import json
from pathlib import Path
import sqlite3

from cryptography.hazmat.primitives.serialization import load_pem_public_key
import numpy as np


RELEASE = "20261203-electric-seams-v1"
PUBLIC_KEY_SHA256 = "0a2e88c82e4d651ae5b2332672e9f70f6df8afe364c39a319f9a9f92c3f318f0"


def check(condition, message):
    if not np.all(condition):
        raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def record(path):
    return json.loads(path.read_bytes())


def open_shard(path, spec):
    compressed = path.read_bytes()
    check(sha256(compressed).hexdigest() == spec["compressed_sha256"], "Compressed shard changed")
    data = gzip.decompress(compressed)
    check(len(data) == spec["expanded"] and sha256(data).hexdigest() == spec["sha256"], "Expanded shard changed")
    db = sqlite3.connect(":memory:")
    db.deserialize(data)
    db.row_factory = sqlite3.Row
    db.execute("PRAGMA temp_store=MEMORY")
    return db


def sample_seam(db, run, base, ident, first=None, second=None):
    args = [ident]
    filters = ["component_id=?"]
    if first is not None:
        args.append(first); filters.append("first_offset=?")
    if second is not None:
        args.append(second); filters.append("second_offset=?")
    row = db.execute("SELECT * FROM seams WHERE " + " AND ".join(filters) + " ORDER BY first_offset,first_slot LIMIT 1", args).fetchone()
    check(row is not None, "Candidate has no reciprocal strict seam")
    return dict(run=run, component_id=int(ident), station=str(base+row["first_offset"]), row_index=row["first_row"],
                partner=str(base+row["second_offset"]), partner_row=row["second_row"],
                formation_rank=row["formation_rank"], first_slot=row["first_slot"], partner_slot=row["second_slot"],
                primary_flux_thirds=row["first_primary_flux_thirds"], partner_primary_flux_thirds=row["second_primary_flux_thirds"],
                initial_charge_thirds=row["first_initial_charge_thirds"], settled_charge_thirds=row["first_settled_charge_thirds"],
                partner_initial_charge_thirds=row["second_initial_charge_thirds"], partner_settled_charge_thirds=row["second_settled_charge_thirds"])


def sample_delivery(db, run, base, row):
    rep = sample_seam(db, run, base, row["component_id"], row["source_offset"], row["partner_offset"])
    check(rep["row_index"] == row["source_row"] and rep["partner_row"] == row["partner_row"], "Different source or held partner")
    rep.update(receiver=str(base+row["receiver_offset"]), receiver_row=row["receiver_row"], active_axis=row["active_axis"],
        partner_axis=row["partner_axis"], raw_active=row["raw_active"], corrected_active=row["corrected_active"],
        raw_partner=row["raw_partner"], corrected_partner=row["corrected_partner"],
        booked_outward_thirds=row["booked_outward_thirds"], booked_returned_thirds=row["booked_returned_thirds"],
        receiver_outward_thirds=row["receiver_outward_thirds"], receiver_returned_thirds=row["receiver_returned_thirds"])
    check(rep["booked_outward_thirds"] == -rep["receiver_outward_thirds"] and
          rep["booked_returned_thirds"] == -rep["receiver_returned_thirds"], "Booked electric copies disagree")
    return rep


def native_stock_census(folder, registry, run, base):
    size = registry["owners"]
    arrays = {}
    hashes = {}
    for name, dtype, width in (("rows.u8", "u1", 48), ("electric.i8", "i1", 8), ("keys.u64", "<u8", 1),
                                ("core-mask.u8", "u1", 1)):
        shape = (size, width) if width != 1 else size
        arrays[name] = np.memmap(folder/name, mode="r", dtype=dtype, shape=shape)
        hashes[name] = sha256()
    classes, reps = Counter(), {}
    tags = ("vacant_or_double", "prepared_five_code_single", "formed_weak_pair_half")
    for start in range(0, size, 262144):
        stop = min(size, start+262144)
        block = {name:value[start:stop] for name,value in arrays.items()}
        for name,value in block.items():
            hashes[name].update(memoryview(value).cast("B"))
        kept = np.flatnonzero(block["core-mask.u8"])
        rows, field = block["rows.u8"][kept], block["electric.i8"][kept]
        features = rows[:,2].astype(np.int32)
        features = 3*features+rows[:,0]
        features = 3*features+rows[:,1]
        check((field[:,5] >= -3) & (field[:,5] <= 1) & (field[:,6] >= -3) & (field[:,6] <= 1), "Unexpected native code charge")
        features = 5*features+field[:,5].astype(np.int32)+3
        features = 5*features+field[:,6].astype(np.int32)+3
        values, indices, counts = np.unique(features, return_index=True, return_counts=True)
        for code, ix, amount in zip(values, indices, counts):
            i = int(ix)
            category = (int(rows[i,2]), int(rows[i,0]), int(rows[i,1]), int(field[i,5]), int(field[i,6]))
            classes[category] += int(amount)
            if category not in reps:
                k = int(kept[i]); dense = start+k
                reps[category] = dict(run=run, station=str(base+int(block["keys.u64"][k])), row_index=dense, component_id=None)
    bound = {name:h.hexdigest() for name,h in hashes.items()}
    for name,h in bound.items():
        check(h == registry["files"][run+"/material/"+name]["sha256"], "Native stock array differs: "+name)
    check(sum(classes.values()) == registry["reporting_owners"], "Stock census omits reporting owners")
    return [dict(payload=tags[p], initial_load=i, settled_load=s, initial_charge_thirds=qi, settled_charge_thirds=qf,
                 owners=n, representative=reps[(p,i,s,qi,qf)]) for (p,i,s,qi,qf),n in sorted(classes.items())],bound


def measure(observations, run, out):
    work = observations/"audits"/(run+"-defect-catalogue")
    source = observations/run
    catalogue = work/"catalogue"
    registry = record(source/"manifest.json")
    cat = record(catalogue/"catalogue.json")
    audit = record(work/"catalogue-audit.json")
    discovery = record(work/"discovery.json")
    assay = record(work/"assays/lepton-triple.json")
    key_path = work/"discovery-public-key.pem"
    check(digest(key_path) == PUBLIC_KEY_SHA256, "Wrong signed release key")
    key = load_pem_public_key(key_path.read_bytes())
    key.verify((work/"discovery.ed25519").read_bytes(), (work/"discovery.json").read_bytes())
    key.verify((work/"assays/lepton-triple.ed25519").read_bytes(), (work/"assays/lepton-triple.json").read_bytes())
    native_hash, cat_hash = digest(source/"manifest.json"), digest(catalogue/"catalogue.json")
    check(cat["release"] == discovery["release"] == assay["release"] == RELEASE and
          cat["run"] == discovery["run"] == assay["run"] == run and
          audit["registry_sha256"] == assay["native_manifest_sha256"] == native_hash and
          audit["catalogue_sha256"] == assay["catalogue_sha256"] == cat_hash, "Disagreement among signed sources")
    products=assay["products"]
    census_file=observations/products["census"]["path"]
    check(digest(census_file)==products["census"]["sha256"],"Three-mark census changed")
    census=record(census_file)
    base=int(census["address_base"])
    tally = cat["meta"]["totals"]
    signatures = {int(i):{**v, "class_id":int(i), "lower_z":0, "upper_z":0, "third_receipts":0}
                  for i,v in cat["class_census"].items()}
    counts = Counter()
    outputs, groups, fluxes, branch_samples = {}, {}, {}, {}
    branch_counts = Counter()
    dispositions, face_records = Counter(), Counter()
    wants={}
    for name, expected_bit in (("lower_z",0),("upper_z",1)):
        face = census["faces"]["examples"][name]
        shot=next(q for q in face["third_receipts"] if q["active_axis"]=="Z" and q["corrected_active"]==expected_bit)
        wants[int(shot["source"])-base] = (name,face["face_id"],int(shot["receiver"])-base)
    for spec in cat["parts"]:
        with closing(open_shard(catalogue/spec["file"],spec)) as db:
            for row in db.execute("SELECT class_id,MIN(component_id) AS first,COUNT(*) AS n,SUM(lower_z) AS lo,"
                                  "SUM(upper_z) AS up,SUM(third_receipts) AS shots FROM footprints GROUP BY class_id"):
                i=row["class_id"]; item=signatures[i];counts[i]+=row["n"]
                item["lower_z"]+=row["lo"];item["upper_z"]+=row["up"];item["third_receipts"]+=row["shots"]
                if "representative" not in item:item["representative"]=sample_seam(db,run,base,row["first"])
            for name,n,ident in db.execute("SELECT readout_group,COUNT(*),MIN(component_id) FROM footprints GROUP BY readout_group"):
                if name not in groups:
                    rep=sample_seam(db,run,base,ident)
                    actual=db.execute("SELECT * FROM deliveries WHERE component_id=? ORDER BY CASE WHEN active_axis='Z' THEN 0 ELSE 1 END,"
                                      "source_offset LIMIT 1",(ident,)).fetchone()
                    if actual:rep=sample_delivery(db,run,base,actual)
                    groups[name]=dict(footprints=0,representative=rep)
                groups[name]["footprints"]+=n
            for offset,(name,face_id,receiver_offset) in wants.items():
                if name in branch_samples:continue
                row=db.execute("SELECT * FROM deliveries WHERE source_offset=? AND receiver_offset=?",(offset,receiver_offset)).fetchone()
                if row:
                    check(db.execute("SELECT 1 FROM faces WHERE component_id=? AND face_id=?",(row["component_id"],face_id)).fetchone() is not None,
                          "Third receiver belongs to a different face")
                    rep=sample_delivery(db,run,base,row);rep["face_id"]=face_id;branch_samples[name]=rep
            for outcome,n,receiver in db.execute("SELECT outcome,COUNT(*),MIN(receiver_offset) FROM transport GROUP BY outcome"):
                if outcome not in outputs:
                    row=db.execute("SELECT * FROM deliveries WHERE receiver_offset=?",(receiver,)).fetchone()
                    outputs[outcome]=dict(deliveries=0,representative=sample_delivery(db,run,base,row))
                outputs[outcome]["deliveries"]+=n
            for f,n in db.execute("SELECT first_primary_flux_thirds,COUNT(*) FROM seams GROUP BY first_primary_flux_thirds"):
                if f not in fluxes:
                    row=db.execute("SELECT component_id,first_offset,second_offset FROM seams WHERE first_primary_flux_thirds=? "
                                   "ORDER BY component_id,first_offset LIMIT 1",(f,)).fetchone()
                    fluxes[f]=dict(seams=0,representative=sample_seam(db,run,base,*row))
                fluxes[f]["seams"]+=n
            for name,n in db.execute("SELECT disposition,COUNT(*) FROM seam_dispositions GROUP BY disposition"):
                dispositions[name]+=n
            for curl,f,n in db.execute("SELECT curl,electric_circulation_thirds,COUNT(*) FROM faces GROUP BY curl,electric_circulation_thirds"):
                face_records[(curl,f)]+=n
            for bit,n in db.execute("SELECT corrected_active,COUNT(*) FROM deliveries WHERE active_axis='Z' GROUP BY corrected_active"):
                branch_counts["upper_z" if bit else "lower_z"]+=n
    check(all(i["footprints"]==counts[k] for k,i in signatures.items()) and sum(counts.values())==tally["footprints"],"Incomplete structural census")
    check({k:v["footprints"] for k,v in groups.items()}==cat["readout_groups"],"Receiving groups disagree")
    check({str(k):v["seams"] for k,v in fluxes.items()}==cat["first_endpoint_primary_flux_thirds"],"Primary electric census differs")
    check(sum(v["deliveries"] for v in outputs.values())==tally["deliveries"] and sum(dispositions.values())==tally["seams"],"Exposure denominator differs")
    for name,count in branch_counts.items():
        check(count==sum(v[name] for v in signatures.values()) and name in branch_samples,"Weak-Z denominator or linked source differs")
    stocks,native_hashes=native_stock_census(source/"material",registry,run,base)
    result=dict(schema="oph.reciprocal-seam.excitation-catalogue.v1",run=run,release=RELEASE,address_base=str(base),
        native_manifest_sha256=native_hash,catalogue_sha256=cat_hash,catalogue_audit_sha256=digest(work/"catalogue-audit.json"),
        discovery_sha256=digest(work/"discovery.json"), lepton_assay_sha256=digest(work/"assays/lepton-triple.json"),
        reader_sha256=digest(Path(__file__)),native_stock_inputs_sha256=native_hashes,reporting_owners=registry["reporting_owners"],
        buffered_owners=registry["owners"],totals={k:tally[k] for k in ("footprints","seams","deliveries")},coverage=cat["meta"]["coverage"]["l202"],
        classes=[signatures[k] for k in sorted(signatures)],receiver_groups=groups,contour_outcomes=outputs,
        primary_flux={str(k):v for k,v in sorted(fluxes.items())},seam_dispositions=dict(dispositions),
        weak_branches={name:dict(deliveries=n,representative=branch_samples[name]) for name,n in sorted(branch_counts.items())},
        face_collar_and_primary_electric=[dict(collar_sum=c,electric_circulation_thirds=f,faces=n)
            for (c,f),n in sorted(face_records.items(),key=lambda pair:(pair[0][0],-128 if pair[0][1] is None else pair[0][1]))],
        native_stocks=stocks)
    out.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(run,len(signatures),tally["footprints"],len(stocks),digest(out),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("observations",type=Path);parser.add_argument("run",choices=[f"level202-r{i}" for i in (2582,3000,7904)])
    parser.add_argument("out",type=Path)
    args=parser.parse_args();measure(args.observations,args.run,args.out)
