"""Run a bounded level-15 electric preparation, with native calibration at level 10."""
import argparse
from collections import deque
import gzip
import json
from pathlib import Path
from shutil import copyfile
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from model.experiments.mamenas_visser_formation.reader import peer
from model.experiments.mamenas_visser_formation.sphere_slice import certified_gateways, neighborhood
from model.candidate_laws.reciprocal_seam import RELEASE
from model.candidate_laws.reciprocal_seam.coupled.native import BOUNDARY_HASH, HERE as COUPLED, KERNEL_HASH, PILOT_SEED, calibrated_table
from model.candidate_laws.reciprocal_seam.coupled.geometry import pilot_geometry
from model.candidate_laws.reciprocal_seam.electric_archive import acquire as acquire_electric
from model.candidate_laws.reciprocal_seam.experiments.neutral_current.native_preparation import TABLE_HASH
from model.candidate_laws.reciprocal_seam.level202_observer import FIELDS, check_local_dispatch, file_hash, write_pack


HERE = Path(__file__).resolve().parent
V3 = COUPLED.parent
MISSING = 2**32-1
CHILD_PATH = "132012120321201"


def root_tables():
    native = pilot_geometry()["native_root"]
    return {"root_neighbor": [r["neighbors"] for r in native],
            "root_reciprocal_slot": [r["reciprocal_slots"] for r in native]}


def patch_geometry(folder, config, level, center, core, outer, distances, gate):
    owners = sorted(o for o, d in distances.items() if d <= outer)
    index = {o: i for i, o in enumerate(owners)}
    keys = np.array(owners, dtype="<u8")
    mask = np.fromiter((distances[o] <= core for o in owners), dtype="u1")
    graph = np.full((len(owners),3), MISSING, dtype="<u4")
    reverse = np.empty((len(owners),3), dtype="u1")
    ports = np.empty_like(reverse)
    for i,o in enumerate(owners):
        ports[i] = gate(o)
        for s in range(3):
            p,t = peer(config,level,o,s)
            graph[i,s], reverse[i,s] = index.get(p,MISSING), t
    for name, column in (("keys.u64",keys), ("core-mask.u8",mask), ("neighbors.u32",graph),
                         ("reverse.u8",reverse), ("ports.u8",ports)):
        column.tofile(folder/name)
    return keys, mask, graph, reverse, ports, index[center]


def full_control(folder, level, core_keys, core_rows, core_fields, keys, graph, back, mouths, source, records):
    n = 20 * 4**level
    registered = json.loads((folder/"base_provenance.json").read_bytes())
    if registered["release"] != RELEASE or registered["level"] != level or registered["kernel_sha256"] != KERNEL_HASH:
        raise ValueError("Full-sphere baseline does not identify the electric production")
    expected = {**registered["geometry_sha256"], "rows.u8": registered["rows_sha256"], "electric.i8": registered["electric_sha256"]}
    for name,digest in expected.items():
        if file_hash(folder/name) != digest:
            raise ValueError(f"Changed full-sphere input: {name}")
    sphere = np.memmap(folder/"neighbors.u32", dtype="<u4", mode="r", shape=(n,3))
    native_back = np.memmap(folder/"reverse.u8", dtype="u1", mode="r", shape=(n,3))
    native_mouths = np.memmap(folder/"ports.u8", dtype="u1", mode="r", shape=(n,3))
    rows = np.memmap(folder/"rows.u8", dtype="u1", mode="r", shape=(n,48))
    electric = np.memmap(folder/"electric.i8", dtype="i1", mode="r", shape=(n,8))
    idx, slot = np.nonzero(graph!=MISSING)
    if (not np.array_equal(sphere[keys[idx],slot], keys[graph[idx,slot]])
            or not np.array_equal(native_back[keys], back) or not np.array_equal(native_mouths[keys], mouths)
            or not np.array_equal(rows[core_keys],core_rows) or not np.array_equal(electric[core_keys],core_fields)):
        raise ValueError("Buffered preparation differs from full native sphere")
    # Independent forward accumulation on the authenticated full geometry.
    # Seed each branch in the receiving observer's native port order.
    radius = int(np.max(records["version"]))
    arrived = {source: (0, int(rows[source,0]), 3)}
    frontier = deque([source])
    while frontier:
        owner = frontier.popleft()
        d, _, first_slot = arrived[owner]
        if d == radius:
            continue
        for s,p in enumerate(sphere[owner]):
            if rows[owner,4+s] >> 4 not in (0,1) or p in arrived:
                continue
            arrived[int(p)] = (d+1, int(rows[p,0]), s if d == 0 else first_slot)
            frontier.append(int(p))
    if arrived != {int(r["key"]):(int(r["version"]),int(r["load"]),int(r["port"])) for r in records}:
        raise ValueError("Selected prefix differs from full-sphere control")
    return {"verified_full_sphere_digests": expected, "matched_48_byte_core_records": len(core_keys), "matched_eight_byte_electric_records": len(core_keys),
            "matched_native_port_triples": len(keys), "matched_v3_origin_receipts": len(arrived)}


def run(level, full, output, *, table_path=None, release=RELEASE):
    # Both coordinates follow the same rooted face and child prefix. The
    # native material kernel receives complete uint64 addresses at level 15.
    center = 7 * 4**level + int(CHILD_PATH[:level],4)
    core = 8 if level==10 else 24
    outer_sizes = (core+42, core+50)
    config = root_tables()
    gate = certified_gateways(config,level)
    distances = neighborhood(config,level,center,max(outer_sizes))
    result = {"release": release, "level":level, "native_address":str(center), "face":7,
              "root_child_digits":CHILD_PATH[:level], "seed":PILOT_SEED, "core_radius":core,
              "selection": "Interior of native root face 7, successive child digits 132012120321201. Pointed patches at two levels with the same seed.",
              "counts": [], "kernel_sha256":KERNEL_HASH, "boundary_sha256":BOUNDARY_HASH, "table_sha256":TABLE_HASH,
              "method": "Rooted native adjacency and unique 1152-bit outward-rounded port assignment. Explicit global native addresses are distinct from local uint32 row indices. The registered material kernel certifies the reporting core, then versioned previous-snapshot copying certifies the central prefix."}
    if file_hash(COUPLED/"coupled_run.cpp")!=KERNEL_HASH or file_hash(COUPLED/"boundary_closure.hpp")!=BOUNDARY_HASH:
        raise ValueError("Modified coupled source")
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="v3-refined-patch-") as temp:
        work = Path(temp)
        table = table_path if table_path is not None else calibrated_table(work)
        if file_hash(table)!=TABLE_HASH:
            raise ValueError("Modified readout table")
        material, journal = work/"material", work/"journal"
        for src,exe in ((COUPLED/"coupled_run.cpp",material), (V3/"level202_observer.cpp",journal)):
            subprocess.run(["c++","-O3","-std=c++17",src,"-o",exe],check=True)
        prior = None
        for outer in outer_sizes:
            folder = work/str(outer)
            folder.mkdir()
            keys,mask,graph,back,mouths,at = patch_geometry(folder,config,level,center,core,outer,distances,gate)
            subprocess.run([material,"--geometry",folder,"--keys",folder/"keys.u64","--core",folder/"core-mask.u8",
                            "--owners",str(len(keys)),"--rows",folder/"rows.u8","--seed",str(PILOT_SEED),
                            "--tables",table,"--summary",folder/"summary.json"],check=True)
            rows = np.fromfile(folder/"rows.u8",dtype="u1").reshape(-1,48)
            electric = acquire_electric(folder, PILOT_SEED)
            fields = np.fromfile(folder/"electric.i8", dtype="i1").reshape(-1,8)
            core_keys,core_rows = keys[mask!=0],rows[mask!=0]
            core_fields = fields[mask!=0]
            if not np.all(core_rows[:,47]==1) or not np.any(rows[:,47]==0):
                raise ValueError("Missing certified core or tainted boundary control")
            stats = json.loads(subprocess.check_output([journal,folder,str(len(keys)),str(at),folder],text=True))
            records = np.fromfile(folder/"origins.bin",dtype=FIELDS)
            length = stats["last_exact_version"]
            if stats["first_halo_version"] != length+1 or len(records)!=stats["origin_count"] or len(np.unique(records["key"]))!=len(records):
                raise ValueError("Uncertified central prefix")
            direct = check_local_dispatch(folder,{"owners":len(keys),"center_index":at},records,length)
            trace = (folder/"route.txt").read_bytes()
            item = {"outer_radius":outer,"embedded_owners":len(keys),"reporting_owners":len(core_keys),
                    "tainted_or_incomplete_material_rows":int(np.count_nonzero(rows[:,47]==0)),
                    "material_counts":json.loads((folder/"summary.json").read_text()),
                    "central_prefix":stats, "literal_full_prefix_replay":direct, "electric_summary": electric}
            result["counts"].append(item)
            if prior is None:
                prior = core_keys.copy(), core_rows.copy(), records.copy(), trace, core_fields.copy()
                continue
            if not all(np.array_equal(a,b) for a,b in zip((core_keys,core_rows,records),prior[:3])) or trace!=prior[3]:
                raise ValueError("Enlarging the halo changed the certified central journal or core material rows")
            if not np.array_equal(core_fields, prior[4]):
                raise ValueError("Enlarging the checked halo changed a reporting owner's electric receipt")
            result["two_halo_control"] = {"all_core_electric_receipts_equal": True,"all_core_48_byte_rows_equal": True, "all_central_first_receipts_equal":True,
                                          "complete_distant_route_equal": True}
            if level==10:
                result["complete_sphere_control"] = full_control(full,level,core_keys,core_rows,core_fields,keys,graph,back,mouths,center,records)
            prefix=f"level{level}"
            datafile=output/f"{prefix}-native.npz"
            np.savez_compressed(datafile, global_keys=keys, reporting=mask, neighbors=graph, reverse=back, mouths=mouths, primary_rows=rows)
            journalfile=output/f"{prefix}-journal.npz"
            write_pack(journalfile,records)
            routefile=output/f"{prefix}-route.txt.gz"
            routefile.write_bytes(gzip.compress(trace,mtime=0))
            fieldfile = output / f"{prefix}-electric.i8"
            fieldreport = output / f"{prefix}-electric-summary.json"
            copyfile(folder / "electric.i8", fieldfile)
            copyfile(folder / "electric-summary.json", fieldreport)
            result["archived_sha256"] = {p.name:file_hash(p) for p in (datafile,journalfile,routefile,fieldfile,fieldreport)}
    (output/f"level{level}.json").write_text(json.dumps(result,indent=2)+"\n")
    return result


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("level",type=int,choices=(10,15))
    cli.add_argument("--full-level10",type=Path)
    cli.add_argument("--table", type=Path, help="deposited native detector tables.bin")
    cli.add_argument("--output",type=Path,default=HERE)
    args=cli.parse_args()
    if args.level==10 and args.full_level10 is None:
        cli.error("The level-10 control requires --full-level10 pointing at the authenticated full-sphere preparation.")
    result=run(args.level,args.full_level10,args.output,table_path=args.table)
    print(json.dumps(result["counts"][-1]["central_prefix"],indent=2))
