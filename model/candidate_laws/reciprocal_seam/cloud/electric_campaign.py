"""Regenerate the ten registered observer preparations and stage their authenticated records."""
from concurrent.futures import ThreadPoolExecutor
import gzip
from hashlib import file_digest, sha256
import json
import os
from pathlib import Path
import subprocess
import tempfile
import threading
from types import SimpleNamespace

import boto3
import numpy as np

from .. import RELEASE
from .. import complete_journal, face_history, large_geometry, large_native_primary, level202_observer
from ..coupled.native import KERNEL_HASH, PILOT_SEED
from ..electric_archive import acquire
from ..refined_patch import run as patches
from ..runs import replay as small
from . import expanded_slice, reader_bands, reader_index
from .electric_storage import BUCKET, REGION, upload, write_json


LAW = Path(__file__).resolve().parents[1]
RUN_IDS = tuple(f"level{i}" for i in (1, 2, 3, 4, 8, 10, 13)) + (
    "level15-patch", "level202-r2582", "level202-r3000")
MATERIAL_FILES = ("geometry.json", "neighbors.u32", "reverse.u8", "ports.u8", "keys.u64", "core-mask.u8",
                  "rows.u8", "summary.json", "electric.i8", "electric-summary.json", "boundary.json",
                  "base_provenance.json")
SLICE_SEED = 2026120202


def load(path):
    return json.loads(path.read_bytes())


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def announce(name):
    print(name, flush=True)
    write = Path(os.environ["RS_CONTROL_DIR"])
    unique = write / f"phase-{os.getpid()}-{threading.get_ident()}"
    unique.write_text(name + "\n")
    unique.replace(write/"phase")


def environment():
    work = Path(os.environ["RS_WORK"])
    root = work/"observations"
    root.mkdir(exist_ok=True)
    return work, root, work/"legacy/deps/producer/tables.bin"


def bind(folder, dest):
    dest.mkdir(parents=True, exist_ok=True)
    for name in MATERIAL_FILES:
        source = folder/name
        target = dest/name
        if source.exists() and not target.exists():
            target.hardlink_to(source)


def derive_index(folder, out, key, result):
    indexes = out/"api"
    observer, base = int(result["observer_native_address"]), int(result["key_offset_base"])
    reader_index.selected(indexes, key, out/key/result["journal"], result,
                          result["journal_file_sha256"], observer, base)
    if (folder/"keys.u64").is_file():
        ids = np.memmap(folder/"keys.u64", mode="r", dtype="<u8")
        mask = np.memmap(folder/"core-mask.u8", mode="r", dtype="u1")
        reader_index.material_map(indexes, key, ids, mask, base)


def compare_route(old_hash, new_path, old_path):
    if old_path.is_file():
        if digest(old_path) != old_hash or gzip.decompress(old_path.read_bytes()) != gzip.decompress(new_path.read_bytes()):
            raise ValueError("Measured supplier route differs")
        return
    # Gzip headers on Python 3.11 set the OS field according to the encoder,
    # while Python 3.13 always uses 255. Neither changes the measured route.
    compressed = new_path.read_bytes()
    if all(sha256(compressed[:9] + bytes([os_id]) + compressed[10:]).hexdigest() != old_hash
           for os_id in (compressed[9], 255, 3)):
        raise ValueError("Selected sphere supplier route differs from its registered digest")


def compare_journal(old_path, result, output):
    old = load(old_path)
    compare_route(old["route_file_sha256"], output/result["route"], old_path.parent/old["route"])
    for key in ("raw_origin_rows_sha256", "origin_count", "last_exact_version",
                "first_halo_version", "supplier_offsets_by_native_slot"):
        if old[key] != result[key]:
            raise ValueError(f"Classical journal does not reproduce the registered {key}")
    if "complete_graph_census" in old and old["complete_graph_census"] != result["complete_graph_census"]:
        raise ValueError("Complete enrolled component census differs from the registered sphere")
    if "enrolled_seams_on_sphere" in old and old["enrolled_seams_on_sphere"] != result["complete_graph_census"]["enrolled_seams"]:
        raise ValueError("Direct enrolled-seam count differs from the registered Level 8 sphere")


def staging(key, facts):
    work, root, _ = environment()
    output = root/key
    electric = load(output/"material/electric-summary.json")
    summary = load(output/"material/summary.json")
    owners, reporting = electric["owners"], electric["reported_owners"]
    if (electric["release"] != RELEASE or owners != summary["owners_including_halo"]
            or reporting != summary["reported_owners"]
            or (output/"material/rows.u8").stat().st_size != 48*owners
            or (output/"material/electric.i8").stat().st_size != 8*owners):
        raise ValueError(f"Incomplete material and electric records for {key}")
    prefix = f"runs/{RELEASE}/observations/"
    archives = (p for directory in (output, root/"api"/key) for p in sorted(directory.rglob("*"))
                if p.is_file() and p != output/"manifest.json")
    client = boto3.client("s3", region_name=REGION)
    announce(f"Verifying AWS staging for {key}")
    files = {}
    for archive in archives:
        path = archive.relative_to(root).as_posix()
        files[path] = upload(client, BUCKET, prefix+path, archive)
    for keyname, hashname in (("electric.i8", "electric_sha256"), ("rows.u8", None)):
        checksum = electric[hashname] if hashname else electric["input_sha256"][keyname]
        if checksum != files[f"{key}/material/{keyname}"]["sha256"]:
            raise ValueError("Sharp electric record failed input-binding audit")
    manifest = {"schema":"oph.reciprocal-seam.observations.run.v1", "run":key, "release":RELEASE,
                "owners":owners, "reporting_owners":reporting, "seed":electric["seed"],
                "native_kernel_sha256":KERNEL_HASH, "electric_kernel_sha256":electric["producer_sha256"],
                "electric_sha256":electric["electric_sha256"], **facts, "files":files}
    path = output/"manifest.json"
    write_json(path, manifest)
    token = upload(client, BUCKET, prefix+key+"/manifest.json", path)
    write_json(work/f"staged-{key}.json", {"manifest":key+"/manifest.json", "manifest_sha256":token["sha256"],
               "owners":owners, "reporting_owners":reporting, "files":len(files), **facts})
    announce(f"Staged and verified {key} with {owners:,} electric records")


def small_spheres():
    work, root, table = environment()
    assembly = work/"small"
    if not (assembly/"manifest.json").exists():
        announce("Executing all observers through closure on Levels 1 through 4")
        small.generate(SimpleNamespace(output=assembly, levels=[1,2,3,4], seed=PILOT_SEED, table=table))
    for run in load(assembly/"manifest.json")["runs"]:
        key = f"level{run['level']}"
        if (work/f"staged-{key}.json").exists():
            continue
        folder = root/key/"material"
        folder.mkdir(parents=True, exist_ok=True)
        api = root/"api"/key
        api.mkdir(parents=True, exist_ok=True)
        archive = assembly/run["archive"]
        destination = folder.parent/archive.name
        if not destination.exists():
            destination.hardlink_to(archive)
        if digest(archive) != run["archive_sha256"] or not run["ancestral_classical_rows_and_arrivals_match"]:
            raise ValueError("Complete small journal lacks its independent ancestry audit")
        with np.load(archive, allow_pickle=False) as data:
            for name, source in (("rows.u8","primary_rows"), ("electric.i8","electric"), ("neighbors.u32","neighbors"),
                                 ("reverse.u8","reverse"), ("ports.u8","mouths")):
                data[source].tofile(folder/name)
            data["first_receipts"].astype("<u2",copy=False).tofile(api/"first-receipts.u16")
        write_json(folder/"geometry.json", {"level":run["level"], "owners":run["observers"], "address_base":"0",
                                           "geometry_sha256":run["native_provenance"]["geometry_sha256"]})
        write_json(folder/"summary.json", run["material_summary"])
        write_json(folder/"electric-summary.json", run["electric_summary"])
        write_json(folder.parent/"settlement.json",run)
        staging(key, {"closure_certified":True,"journal_scope":"all native observers through closure",
                      "largest_last_exact_version":run["local_updates_min_median_max"][-1],
                      "receipt":key+"/settlement.json","journal":key+"/"+archive.name})


def full(level):
    work, root, table = environment()
    key = f"level{level}"
    if (work/f"staged-{key}.json").exists():
        return
    folder, output = work/f"l{level}", root/key
    output.mkdir(parents=True, exist_ok=True)
    old_path = LAW/"runs"/f"level{level}-observer0.json"
    old = load(old_path)
    if level == 13:
        geo = load(folder/"geometry.json")
        expected = old["native_geometry"]["geometry_sha256"]
        if geo["geometry_digest"] != old["native_geometry"]["geometry_digest"] or geo["owners"] != old["reporting_owners"]:
            raise ValueError("Level 13 native geometry identity differs")
        # prepare recomputes and authenticates every array against this registered control.
        geo["geometry_sha256"] = expected
        write_json(folder/"geometry.json",geo)
    else:
        announce(f"Building the full Level {level} native geometry")
        large_geometry.write_geometry(level,folder)
    announce(f"Computing the full Level {level} native material and electric cohorts")
    base = large_native_primary.prepare(folder,level,PILOT_SEED,table)
    receipt = output/f"{key}-observer0.json"
    announce(f"Computing the Level {level} component census and observer zero through closure")
    result = load(receipt) if receipt.exists() else complete_journal.replay(folder,output,0)
    compare_journal(old_path, result, output)
    if base["release"] != RELEASE or result["release"] != RELEASE:
        raise ValueError("Settlement receipt differs from the current campaign")
    if level in (10,13):
        two_file = output/"all-observers-prefix.json"
        if not two_file.exists():
            binary = work/f"early-level{level}"
            subprocess.run(["c++","-O3","-std=c++17",LAW/"early_versions.cpp","-o",binary],check=True)
            data = json.loads(subprocess.check_output([binary,folder,str(base["owners"]),"0",
                                                      output/"observer0-prefix.txt"],text=True))
            census = result["complete_graph_census"]
            if (data["version_one"]["attempted"] != base["owners"]
                    or data["version_one"]["new_origin_readings"] != 2*census["enrolled_seams"]
                    or data["version_two"]["attempted"] != data["version_one"]["productive_updates"]):
                raise ValueError("Literal all-observer two-step control failed")
            data.update(release=RELEASE, rows_sha256=base["rows_sha256"])
            write_json(two_file,data)
    if level == 13:
        index = root/"api"/key
        if not (index/"bands.json").exists():
            temp = Path(tempfile.mkdtemp(prefix="index-level13-",dir=work))
            reader_bands.build(receipt,output/result["journal"],temp)
            index.parent.mkdir(exist_ok=True)
            temp.replace(index)
    else:
        derive_index(folder,root,key,result)
    bind(folder,output/"material")
    staging(key, {"closure_certified":True, "journal_scope":"selected native observer through closure",
                  "last_exact_version":result["last_exact_version"], "origin_count":result["origin_count"],
                  "receipt":key+"/"+receipt.name,"journal":key+"/"+result["journal"]})


def patch():
    work, root, table = environment()
    key = "level15-patch"
    if (work/f"staged-{key}.json").exists():
        return
    output = root/key
    announce("Rerunning the Level 15 pointed patch on two independent halo sizes")
    info = load(output/"level15.json") if (output/"level15.json").exists() else patches.run(
        15,None,output,table_path=table,release=RELEASE)
    folder = output/"material"
    folder.mkdir(exist_ok=True)
    item = info["counts"][-1]
    report = item["central_prefix"]
    old = load(LAW/"refined_patch/level15.json")
    compare_route(old["archived_sha256"]["level15-route.txt.gz"],output/"level15-route.txt.gz",LAW/"refined_patch/level15-route.txt.gz")
    if old["counts"][-1]["central_prefix"] != report:
        raise ValueError("Level 15 measured journal ancestry changed")
    with np.load(output/"level15-native.npz", allow_pickle=False) as data:
        for name, column in (("keys.u64","global_keys"),("core-mask.u8","reporting"),("neighbors.u32","neighbors"),
                             ("reverse.u8","reverse"),("ports.u8","mouths"),("rows.u8","primary_rows")):
            data[column].tofile(folder/name)
        center = int(np.searchsorted(data["global_keys"], int(info["native_address"])))
    write_json(folder/"summary.json",item["material_counts"])
    write_json(folder/"geometry.json",{"owners":item["embedded_owners"],"core":item["reporting_owners"],"level":15,
                                      "center_index":center,"center":info["native_address"],"address_base":"0"})
    acquire(folder,PILOT_SEED)
    report = {**report,"observer_native_address":info["native_address"],"key_offset_base":"0",
              "journal":"level15-journal.npz","journal_file_sha256":info["archived_sha256"]["level15-journal.npz"],
              "closure_certified":report["first_halo_version"] is None}
    derive_index(folder,root,key,report)
    staging(key, {"closure_certified":report["closure_certified"],"journal_scope":"selected native observer certified prefix",
                  "last_exact_version":report["last_exact_version"],"origin_count":report["origin_count"],
                  "receipt":key+"/level15.json","journal":key+"/level15-journal.npz"})


def slices():
    work, root, table = environment()
    binary, boundary = work/"coupled-slice", work/"boundary-slice"
    subprocess.run(["c++","-O3","-std=c++17",LAW/"coupled/coupled_run.cpp","-o",binary],check=True)
    subprocess.run(["c++","-O3","-std=c++17",work/"legacy/deps/boundary/closure_check.cpp","-o",boundary],check=True)
    for radius in (2582,3000):
        key = f"level202-r{radius}"
        if (work/f"staged-{key}.json").exists():
            continue
        folder, output = work/f"l202-r{radius}", root/key
        geo = load(folder/"geometry.json")
        announce(f"Rerunning Level 202 radius {radius} material, electric cohort and journal")
        audit = json.loads(subprocess.check_output([boundary,folder,str(SLICE_SEED),"3"],text=True))
        if not audit["core_certified"] or audit["core_owners"] != geo["core"]:
            raise ValueError("Dependency closure did not certify the slice core")
        write_json(folder/"boundary.json",audit)
        if not (folder/"electric-summary.json").exists():
            subprocess.run([binary,"--geometry",folder,"--owners",str(geo["owners"]),"--seed",str(SLICE_SEED),
                            "--keys",folder/"keys.u64","--core",folder/"core-mask.u8","--tables",table,
                            "--rows",folder/"rows.u8","--summary",folder/"summary.json"],check=True)
        acquire(folder,SLICE_SEED)
        receipt = output/"level202-central.json"
        previous = root/"level202-r2582/level202-central.json"
        if receipt.exists():
            result = load(receipt)
        elif radius == 3000:
            result = expanded_slice.run(folder,previous,output,release=RELEASE)
        else:
            hashes = {name:digest(folder/name) for name in level202_observer.HASHES}
            result = level202_observer.replay(folder,output,input_hashes=hashes,release=RELEASE,base_release=RELEASE)
        old_path = LAW/"runs"/("level202-central.json" if radius==2582 else "level202-r3000/level202-central.json")
        old = load(old_path)
        compare_journal(old_path,result,output)
        if geo["core"] != old["reporting_owners"] or geo["owners"] != old["buffered_owners"]:
            raise ValueError("Level 202 domain differs from its registered Atlas entry")
        facts = {"closure_certified":False,"journal_scope":"selected native observer certified prefix",
                 "last_exact_version":result["last_exact_version"],"origin_count":result["origin_count"],
                 "receipt":key+"/level202-central.json","journal":key+"/"+result["journal"]}
        if radius == 3000:
            if not (output/"face-field/manifest.json").exists():
                face_history.run(folder,output/"face-field",3000)
            field = load(output/"face-field/manifest.json")
            if field["ticks"] != 3000:
                raise ValueError("Separate field instrument did not cover all requested ticks")
            facts.update(face_field_manifest=key+"/face-field/manifest.json",face_field_ticks=field["ticks"])
        derive_index(folder,root,key,result)
        bind(folder,output/"material")
        staging(key, facts)


def main():
    if RELEASE != os.environ["RS_RELEASE"] or digest(LAW/"coupled/coupled_run.cpp") != KERNEL_HASH:
        raise ValueError("AWS campaign and audited native release differ")
    work, root, table = environment()
    scratch = work/"temporary"
    scratch.mkdir(exist_ok=True)
    tempfile.tempdir = str(scratch)
    os.environ["TMPDIR"] = str(scratch)
    with ThreadPoolExecutor(max_workers=4) as pool:
        jobs = [pool.submit(full,13),pool.submit(slices),pool.submit(small_spheres),pool.submit(patch)]
        for job in jobs[2:]:
            job.result()
        for level in (8,10):
            full(level)
        for job in jobs[:2]:
            job.result()
    runs = {key:load(work/f"staged-{key}.json") for key in RUN_IDS}
    if len(runs) != 10 or runs["level202-r3000"]["face_field_ticks"] != 3000:
        raise ValueError("Publication gate requires ten complete archives and the separate Level 202 field record")
    write_json(root/"catalogue.json",{"schema":"oph.reciprocal-seam.observations.v1","release":RELEASE,
               "aws_source_bundle_sha256":os.environ["RS_BUNDLE_SHA256"],"runs":runs})
    token = upload(boto3.client("s3",region_name=REGION),BUCKET,
                   f"runs/{RELEASE}/observations/catalogue.json",root/"catalogue.json")
    print("All ten privately staged and authenticated", token, flush=True)


if __name__ == "__main__":
    main()
