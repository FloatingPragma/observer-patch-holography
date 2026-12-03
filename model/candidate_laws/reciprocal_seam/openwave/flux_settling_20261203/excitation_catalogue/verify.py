"""Check every linked representative directly against native addresses, gateway records, electric copies and the signed catalogues."""
import argparse
from collections import Counter, defaultdict
from contextlib import closing
import gzip
import sqlite3
from hashlib import file_digest, sha256
import json
from pathlib import Path

from cryptography.hazmat.primitives.serialization import load_pem_public_key
import numpy as np


def require(b,message):
    if not np.all(b):raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:return file_digest(stream,"sha256").hexdigest()


def verify_attribution(catalogue, directory, index):
    by_part = defaultdict(list)
    groups = [("classes", item["class_id"], item["representative"]) for item in index["classes"]]
    for kind in ("receiver_groups", "contour_outcomes", "primary_flux", "weak_branches"):
        groups.extend((kind, value, record["representative"]) for value, record in index[kind].items())
    for kind, category, sample in groups:
        components = [part for part in catalogue["parts"] if part["first"] <= sample["component_id"] <= part["last"]]
        require(len(components) == 1, "Source does not belong to one registered component range")
        by_part[components[0]["file"]].append((kind, category, sample))

    count = 0
    for part in catalogue["parts"]:
        requests = by_part.get(part["file"], [])
        if not requests:
            continue
        compressed = (directory / part["file"]).read_bytes()
        require(sha256(compressed).hexdigest() == part["compressed_sha256"], "Component shard changed")
        data = gzip.decompress(compressed)
        require(sha256(data).hexdigest() == part["sha256"] and len(data) == part["expanded"], "Component records changed")
        with closing(sqlite3.connect(":memory:")) as db:
            db.deserialize(data)
            for kind, category, sample in requests:
                ident = sample["component_id"]
                seam = db.execute(
                    "SELECT first_primary_flux_thirds FROM seams WHERE component_id=? AND first_row=? "
                    "AND second_row=? AND first_slot=? AND second_slot=? AND formation_rank=?",
                    (ident, sample["row_index"], sample["partner_row"], sample["first_slot"],
                     sample["partner_slot"], sample["formation_rank"]),
                ).fetchone()
                require(seam == (sample["primary_flux_thirds"],), "Seam belongs to a different component")
                if "receiver_row" in sample:
                    receiver = db.execute(
                        "SELECT active_axis,corrected_active FROM deliveries WHERE component_id=? AND source_row=? "
                        "AND partner_row=? AND receiver_row=?",
                        (ident, sample["row_index"], sample["partner_row"], sample["receiver_row"]),
                    ).fetchone()
                    require(receiver == (sample["active_axis"], sample["corrected_active"]), "Different receiver belongs to this component")
                footprint = db.execute("SELECT class_id,readout_group FROM footprints WHERE component_id=?", (ident,)).fetchone()
                require(footprint is not None, "Unregistered footprint")
                if kind == "classes":
                    require(footprint[0] == category, "Example has a different excitation signature")
                elif kind == "receiver_groups":
                    require(footprint[1] == category, "Example has a different receiving category")
                elif kind == "contour_outcomes":
                    offset = int(sample["receiver"]) - int(index["address_base"])
                    outcome = db.execute("SELECT outcome FROM transport WHERE component_id=? AND receiver_offset=?",
                                         (ident, offset)).fetchone()
                    require(outcome == (category,), "Example has a different receiving contour")
                elif kind == "primary_flux":
                    require(int(category) == seam[0], "Example has a different oriented primary transfer")
                else:
                    face = db.execute("SELECT 1 FROM faces WHERE component_id=? AND face_id=?", (ident, sample["face_id"])).fetchone()
                    require(face == (1,) and receiver == ("Z", int(category == "upper_z")), "Incorrect weak-face attachment")
                count += 1
    return count


def verify(observations, path):
    index=json.loads(path.read_bytes());run=index["run"];root=observations/run;aux=observations/"audits"/(run+"-defect-catalogue")
    discovery=json.loads((aux/"discovery.json").read_bytes());assay=json.loads((aux/"assays/lepton-triple.json").read_bytes())
    require(digest(aux/"discovery-public-key.pem")=="0a2e88c82e4d651ae5b2332672e9f70f6df8afe364c39a319f9a9f92c3f318f0","Untrusted key")
    key=load_pem_public_key((aux/"discovery-public-key.pem").read_bytes())
    key.verify((aux/"discovery.ed25519").read_bytes(),(aux/"discovery.json").read_bytes())
    key.verify((aux/"assays/lepton-triple.ed25519").read_bytes(),(aux/"assays/lepton-triple.json").read_bytes())
    require(index["discovery_sha256"]==digest(aux/"discovery.json")==assay["discovery_sha256"] and
        index["lepton_assay_sha256"]==digest(aux/"assays/lepton-triple.json") and
        index["native_manifest_sha256"]==digest(root/"manifest.json")==discovery["native_manifest_sha256"]==assay["native_manifest_sha256"] and
        index["catalogue_sha256"]==digest(aux/"catalogue/catalogue.json")==discovery["products"]["catalogue"]["sha256"]==assay["catalogue_sha256"] and
        index["catalogue_audit_sha256"]==discovery["products"]["independent_audit"]["sha256"]==digest(aux/"catalogue-audit.json"),
        "The mapping uses different observations")
    cat=json.loads((aux/"catalogue/catalogue.json").read_bytes());a=json.loads((aux/"catalogue-audit.json").read_bytes())
    require(a["all_native_inputs_hash_verified"] and a["all_downloads_hash_verified"] and a["opposite_face_walk_checked"],"Incomplete source audit")
    registry = json.loads((root / "manifest.json").read_bytes())
    require(index["release"] == discovery["release"] == assay["release"] == cat["release"] and
            registry["run"] == cat["run"] == assay["run"] == discovery["run"] == run, "Mixed run or law")
    require(index["reporting_owners"] == registry["reporting_owners"] and index["buffered_owners"] == registry["owners"],
            "Owner denominator changed")
    require(index["reader_sha256"] == digest(Path(__file__).with_name("measure.py")), "Unrecognized census operator")
    require(all(index["native_stock_inputs_sha256"][name] == registry["files"][f"{run}/material/{name}"]["sha256"]
                for name in ("rows.u8", "electric.i8", "keys.u64", "core-mask.u8")), "Native stock source binding changed")
    require(index["totals"] == {key: cat["meta"]["totals"][key] for key in ("footprints", "deliveries", "seams")}
            and index["coverage"] == cat["meta"]["coverage"]["l202"], "Registered denominator or boundary changed")
    require(cat["readout_groups"] == {k: v["footprints"] for k, v in index["receiver_groups"].items()}
            and cat["first_endpoint_primary_flux_thirds"] == {k: v["seams"] for k, v in index["primary_flux"].items()},
            "Registered receiving or primary sector count differs")
    require(set(cat["class_census"]) == {str(c["class_id"]) for c in index["classes"]},
            "Repeated or missing excitation signature")
    component_count = verify_attribution(cat, aux / "catalogue", index)
    n=index["buffered_owners"];base=int(index["address_base"]);directory=root/"material"
    mem=lambda k,t,w:np.memmap(directory/k,mode="r",dtype=t,shape=n if w==1 else (n,w))
    rows=mem("rows.u8","u1",48);electric=mem("electric.i8","i1",8);keys=mem("keys.u64","<u8",1);core=mem("core-mask.u8","u1",1)
    network=mem("neighbors.u32","<u4",3);reverse=mem("reverse.u8","u1",3)
    counts=Counter(component_attributions=component_count)
    def point(sample):
        x=sample["row_index"]
        require(core[x]==1 and str(base+int(keys[x]))==sample["station"] and sample["run"]==run,"Incorrect source address")
        counts["station_representatives"]+=1
        if "partner" not in sample:return
        b=sample["partner_row"];s=sample["first_slot"];t=sample["partner_slot"]
        own,peer=int(rows[x,4+s]),int(rows[b,4+t])
        require(str(base+int(keys[b]))==sample["partner"] and core[b]==1 and network[x,s]==b and network[b,t]==x and reverse[x,s]==t and
                rows[x,2]==rows[b,2]==2 and rows[x,3]==s and rows[b,3]==t and own>>4==peer>>4==1 and
                (own&3)==(peer>>2)&3 and (peer&3)==(own>>2)&3 and
                int(rows[x,8+2*s])+256*int(rows[x,9+2*s])==sample["formation_rank"]==
                int(rows[b,8+2*t])+256*int(rows[b,9+2*t]),"Incorrect native formation")
        require(electric[x,s]==sample["primary_flux_thirds"]==-sample["partner_primary_flux_thirds"]==-int(electric[b,t]) and
                tuple(map(int,electric[x,5:7]))==(sample["initial_charge_thirds"],sample["settled_charge_thirds"]) and
                tuple(map(int,electric[b,5:7]))==(sample["partner_initial_charge_thirds"],sample["partner_settled_charge_thirds"]),"Incorrect electric comparison")
        counts["reciprocal_formation_representatives"]+=1
        if "receiver" not in sample:return
        z=sample["receiver_row"];u=int(rows[x,23]);v=int(reverse[x,u]);bit=sample["corrected_active"];held=sample["corrected_partner"]
        require(z!=b and z!=x and core[z]==1 and str(base+int(keys[z]))==sample["receiver"] and network[x,u]==z and network[z,v]==x and
                rows[x,22]==1 and rows[x,34]=="XYZ".index(sample["active_axis"])+4*"XYZ".index(sample["partner_axis"]) and
                rows[x,35]==sample["raw_active"]+2*sample["raw_partner"] and rows[x,36]==bit+2*held and
                rows[b,46]==sample["raw_partner"]+2*held and rows[z,37+v]==16+2*sample["raw_active"]+bit and
                electric[x,7]==u and electric[z,7]==v and tuple(map(int,electric[x,3:5]))==(sample["booked_outward_thirds"],sample["booked_returned_thirds"]) and
                tuple(map(int,electric[z,3:5]))==(sample["receiver_outward_thirds"],sample["receiver_returned_thirds"]),"Incorrect third observer or booked electric copies")
        counts["distinct_third_representatives"]+=1
    require(len(index["classes"])==len(cat["class_census"]),"Missing structural signatures")
    for c in index["classes"]:
        source=cat["class_census"][str(c["class_id"])]
        require(all(c[k]==source[k] for k in ("signature","shape","footprints")),"Class definition or counts changed")
        point(c["representative"])
    for group in ("receiver_groups","contour_outcomes","primary_flux","weak_branches"):
        for v in index[group].values():point(v["representative"])
    require(sum(x["deliveries"] for x in index["contour_outcomes"].values())==index["totals"]["deliveries"],"Incomplete contour counts")
    require(sum(x["footprints"] for x in index["receiver_groups"].values())==index["totals"]["footprints"],"Incomplete receiving groups")
    require(sum(x["owners"] for x in index["native_stocks"])==index["reporting_owners"],"Incomplete stock census")
    for x in index["native_stocks"]:
        point(x["representative"]);i=x["representative"]["row_index"]
        require(rows[i,0]==x["initial_load"] and rows[i,1]==x["settled_load"] and rows[i,2]==
                ("vacant_or_double","prepared_five_code_single","formed_weak_pair_half").index(x["payload"]) and electric[i,5]==x["initial_charge_thirds"]
                and electric[i,6]==x["settled_charge_thirds"],"Incorrect stock readout")
    return dict(run=run, index_sha256=digest(path), verifier_sha256=digest(Path(__file__)), checks=dict(counts),
                complete_reporting_stock_census=index["reporting_owners"],complete_formation_census=index["totals"]["footprints"])


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__);cli.add_argument("observations",type=Path);cli.add_argument("index",type=Path);cli.add_argument("output",type=Path)
    args=cli.parse_args();args.output.write_text(json.dumps(verify(args.observations,args.index),indent=2)+"\n")
