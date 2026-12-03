"""Export independently acquired weighing counts keyed by board and complete footprint."""

import argparse
from collections import defaultdict
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path
from struct import Struct

import numpy as np

from .local_guide_register import FIELDS, N, SHOTS


HERE = Path(__file__).resolve().parent
RECORD = Struct("<Q5I")
PACKED = np.dtype([("id","<u8"),("counts","<u4",(5,))])
PART = 16_384


def digest(blob):
    return sha256(blob).hexdigest()


def json_read(path):
    return json.loads(path.read_bytes())


def source_guides(board, info):
    raw=(HERE/info["per_source_file"]).read_bytes()
    assert digest(raw)==info["per_source_compressed_sha256"]
    expanded=gzip.decompress(raw)
    assert digest(expanded)==info["per_source_expanded_sha256"]
    data=np.frombuffer(expanded,dtype=np.dtype(FIELDS))
    assert len(data)==info["indexed_sources"]
    assert (data["odd_-2"]<=SHOTS).all() and (data["odd_-1"]<=SHOTS).all()
    assert (data["odd_1"]<=SHOTS).all() and (data["odd_2"]<=SHOTS).all()
    values=(data["source"],data["odd_-1"].astype(np.uint32)+data["odd_1"],
            data["odd_-2"].astype(np.uint32)+data["odd_2"])
    ids=data["source"]
    assert (ids[:-1]<ids[1:]).all(), board
    return dict(zip(map(int,ids),zip(map(int,values[1]),map(int,values[2])),strict=True))


def selected_comparisons():
    colour=json_read(HERE/"colour-binding.json")
    local=json_read(HERE/"standard_model/local-rest-weighing.json")
    extra=defaultdict(dict)
    cutoff=colour["simultaneous_99_percent_seam_sum_error"]
    for f in colour["fixtures"]:
        birth=f["birth"]
        cid=birth["component_id"]
        if cid is None:
            continue
        k=f"{f['board']}/{cid}"
        r=f["readings"]
        pair,single,bound=(r[a]["measured_seam_sum"] for a in ("colour_pair","single","colour_singlet_triangle"))
        extra[k].setdefault("colour_binding",[]).append({
            "source":birth["source_offset"],"partner":birth["partner_offset"],
            "separate_pair":pair,"separate_single":single,"bound_triangle":bound,
            "binding_relative_to_those_preparations":round(pair+single-bound,8),
            "simultaneous_99_half_width":round(3*cutoff,8),
            "reference":"Vacant two-cell chamber with the same retained links.",
        })
    for f in local["panels"]:
        k=f"{f['board']}/{f['footprint']}"
        extra[k]["local_stationary_check"]={
            "observer":f["local_observer"],"bond_energy_interval":f["bond_energy_interval"],
            "local_clock_phase_energy_interval":
                f["reference_phase_comparisons"]["open_surroundings"]["phase_energy_from_hand_interval"],
            "control":"Prepared compact weak stock with the exits open. The empty cell is the bond-meter reference.",
        }
    return dict(extra)


def export(verify, destination):
    def emit(name, payload):
        if verify:
            assert (destination/name).read_bytes()==payload,(destination,name)
        else:
            destination.mkdir(parents=True,exist_ok=True)
            (destination/name).write_bytes(payload)

    census=HERE/"mass-census.csv.gz"
    summary=json_read(HERE/"mass-census.json")
    cs_hash=digest(census.read_bytes())
    guide=json_read(HERE/"local-guide-register.json")
    assert cs_hash==summary["csv_sha256"]
    metadata={
        "format":1,"bytes_per_row":RECORD.size,
        "fields":["component_id_u64","constituent_count","compact_attempts","compact_odd",
                  "guide_odd_near_pair","guide_odd_far_pair"],
        "census_compressed_sha256":cs_hash,
        "guide_register_sha256":digest((HERE/"local-guide-register.json").read_bytes()),
        "guide_ports":N,"direct_guide_shots_per_source_and_setting":SHOTS,
        "total_complete_footprints":sum(v["complete_footprints"] for v in summary["coverage"].values()),
        "scope":"The two pooled meters use fresh prepared lower-stock constituents at indexed births.",
        "boards":{},"selected_preparations":selected_comparisons(),
    }
    seen_extras=set()
    total=stocks=None
    buffer=bytearray()
    board=None

    def close():
        if not board:
            return
        files=metadata["boards"][board]["parts"]
        assert PACKED.itemsize==RECORD.size
        data=np.sort(np.frombuffer(bytes(buffer),dtype=PACKED),order="id")
        assert (data["id"][1:]>data["id"][:-1]).all()
        for start in range(0,len(data),PART):
            cut=data[start:start+PART]
            payload=cut.tobytes()
            mark=digest(payload)
            name=f"{board}-{len(files)}-{mark[:12]}.bin.gz"
            emit(name,gzip.compress(payload,compresslevel=9,mtime=0))
            files.append({"first":int(cut[0]["id"]),"last":int(cut[-1]["id"]),"rows":len(cut),
                          "file":name,"expanded_sha256":mark})
        buffer.clear()
        assert total==summary["coverage"][board]["complete_footprints"]
        assert stocks==summary["coverage"][board]["complete_strict_sources"]
        assert len(counts)==guide["board_measurements"][board]["indexed_supplemental_sources"]
        metadata["boards"][board].update(footprints=total,prepared_constituents=stocks)

    with gzip.open(census,"rt",newline="") as handle:
        for r in csv.DictReader(handle):
            new=r["board"]
            if new!=board:
                close()
                assert new not in metadata["boards"]
                board=new
                counts=source_guides(board,guide["board_measurements"][board])
                metadata["boards"][board]={"parts":[]}
                total=stocks=0
            cid=int(r["component_id"])
            assert 0<=cid<2**53
            assert not r["native_excitation_rest_energy"] and not r["native_excitation_mass_MeV_c2"]
            source=r["strict_source_offsets"].split("|")
            n=int(r["eligible_compact_source_arms"])
            assert n>0 and n==len(source)
            acquisitions=int(r["controlled_compact_energy_arm_issued"])
            odd=int(r["controlled_compact_odd_clicks"])
            assert acquisitions>0 and 0<=odd<=acquisitions
            assert abs(40+30*odd/acquisitions-float(r["controlled_compact_pooled_energy_per_accepted_stock"]))<1e-6
            near,far=map(sum,zip(*(counts.pop(int(s)) for s in source),strict=True))
            assert 16*near>far
            buffer.extend(RECORD.pack(cid,n,acquisitions,odd,near,far))
            total+=1
            stocks+=n
            tag=f"{board}/{cid}"
            if tag in metadata["selected_preparations"]:
                seen_extras.add(tag)
    close()
    assert set(metadata["boards"])=={"l13","l202"}
    assert seen_extras==set(metadata["selected_preparations"])
    manifest=json.dumps(metadata,indent=2,allow_nan=False).encode()+b"\n"
    emit("manifest.json",manifest)
    return metadata


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",action="store_true")
    parser.add_argument("--archive-output", required=True, type=Path,
                        help="Directory for this historical assay's private catalogue or comparison")
    args=parser.parse_args()
    data=export(args.verify, args.archive_output)
    print(("Verified" if args.verify else "Exported"),data["total_complete_footprints"],
          "complete footprints in the requested archive directory.")
