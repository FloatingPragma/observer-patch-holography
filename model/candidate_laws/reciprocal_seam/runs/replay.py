"""Regenerate, verify or read the versioned journals on complete Reciprocal Seam electric spheres.

From the RER root use python3 -m model.candidate_laws.reciprocal_seam.runs.replay
followed by 'generate', 'verify ARCHIVE' or 'read ARCHIVE OWNER VERSION'.
"""
import argparse
from hashlib import file_digest, sha256
import json
from pathlib import Path
import subprocess
from struct import pack
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np

from .. import RELEASE
from ..engine import native_inputs, simulate


HERE = Path(__file__).resolve().parent
ANCESTOR = "20261201-versioned-v3"
DEFAULT_SEED = 2026120113
MISSING = np.uint16(65535)


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2) + "\n")


def verify_arrays(arrays, *, schedules):
    graph, reverse = arrays["neighbors"], arrays["reverse"]
    ports, loads = native_inputs(graph, reverse, arrays["primary_rows"])
    packed = arrays["first_receipts"]
    n = len(graph)
    if packed.dtype != np.dtype("<u2") or packed.shape != (n,n):
        raise ValueError("Invalid first-receipt table")
    measured = np.asarray(loads, dtype=np.uint8)

    def check_owner(owner, distance, slot):
        row = packed[owner]
        obtained = row != MISSING
        if (not np.array_equal(obtained, distance != np.iinfo(np.uint32).max)
                or not np.array_equal(row[obtained] >> 4, distance[obtained])
                or not np.array_equal(row[obtained] & 3, slot[obtained])
                or not np.array_equal(row[obtained] >> 2 & 3, measured[obtained])):
            raise ValueError(f"Archived observer {owner} disagrees on a reading, version or native supplier")

    began = perf_counter()
    result = simulate(ports, loads, on_owner=check_owner)
    compiled_seconds = perf_counter() - began
    async_runs = []
    for policy in schedules:
        began = perf_counter()
        check = simulate(ports, loads, schedule=policy, on_owner=check_owner)
        seconds = perf_counter() - began
        if check["journal_sha256"] != result["journal_sha256"]:
            raise ValueError("Different schedules gave different public observer histories")
        async_runs.append({"policy": policy, "journal_sha256": check["journal_sha256"],
                           "dispatch_sha256": check["dispatch_sha256"], "elapsed_seconds": round(seconds,4)})
    if len({x["dispatch_sha256"] for x in async_runs}) != len(async_runs):
        raise ValueError("Requested asynchronous controls have identical dispatches")
    return result, round(compiled_seconds,4), async_runs


def joint_readings(packed, ports):
    """Find updates whose distinct arriving facts are available at distinct ports only."""
    multiport = necessary_joins = 0
    first = None
    for owner, enrolled in enumerate(ports):
        if len(enrolled) < 2:
            continue
        row = packed[owner]
        arrivals = (row != MISSING) & ((row >> 4) > 0)
        depth = (row >> 4).astype(np.int32)
        alternatives = np.zeros(len(row), dtype="u1")
        for _, peer in enrolled:
            parent = packed[peer]
            alternatives += arrivals & (parent != MISSING) & ((parent >> 4) == depth-1)
        used = np.zeros(int(depth[arrivals].max())+1 if arrivals.any() else 1,dtype="u1")
        needed = np.zeros_like(used)
        for slot,_ in enrolled:
            via = arrivals & ((row & 3) == slot)
            used[np.unique(depth[via])] += 1
            needed[np.unique(depth[via & (alternatives == 1)])] += 1
        multiport += int(np.count_nonzero(used >= 2))
        joint = np.flatnonzero(needed >= 2)
        necessary_joins += len(joint)
        if len(joint) and first is None:
            step = int(joint[0])
            inputs = []
            for slot, peer in enrolled:
                exclusive = np.flatnonzero(arrivals & (depth==step) & (alternatives==1) & ((row & 3)==slot))
                if len(exclusive):
                    origin = int(exclusive[0])
                    inputs.append({"origin":origin,"value":int(row[origin]>>2)&3,
                                   "supplier":peer,"native_slot":slot,"supplier_version":step-1})
            first = {"owner":owner,"version":step,"exclusive_readings":inputs}
    return {"updates_acquiring_facts_from_multiple_ports":multiport,
            "updates_with_exclusive_facts_at_multiple_ports":necessary_joins,
            "first_example":first}


def generate(args):
    from ..runner import prepared_sphere

    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="reciprocal-seam-v3-data-") as temp:
        scratch = Path(temp)
        scheduled = scratch/"scheduled"
        subprocess.run(["c++","-O3","-std=c++17",HERE/"scheduled.cpp","-o",scheduled],check=True)
        results = []
        for level in args.levels:
            began = perf_counter()
            sphere = prepared_sphere(level, seed=args.seed, table=args.table)
            primary_seconds = perf_counter() - began
            graph = np.asarray(sphere.graph, dtype="<u4")
            reverse = np.asarray(sphere.reverse, dtype=np.uint8)
            rows = np.asarray(sphere.rows, dtype=np.uint8)
            n = len(rows)
            if n != 20 * 4**level or len(graph) != n:
                raise ValueError("Incomplete sphere")
            ports, loads = native_inputs(graph, reverse, rows)
            peers = np.full((n,3),-1,dtype="<i4")
            for i, enrolled in enumerate(ports):
                for slot, j in enrolled:
                    peers[i,slot] = j
            peers.tofile(scratch/"peers.i32")
            np.asarray(loads,dtype=np.uint8).tofile(scratch/"readings.u8")
            began = perf_counter()
            proc = subprocess.run([scheduled,str(n),scratch/"peers.i32",scratch/"readings.u8",scratch/"journal.u16"],
                                  check=True,capture_output=True,text=True)
            elapsed = perf_counter() - began
            updated, seals = map(int,proc.stdout.split())
            packed = np.memmap(scratch/"journal.u16",dtype="<u2",mode="r",shape=(n,n))
            arrays = {"level":np.array(level,dtype="<i2"), "seed":np.array(args.seed,dtype="<u8"),
                      "neighbors":graph, "reverse":reverse, "mouths":np.asarray(sphere.ports,dtype="u1"),
                      "primary_rows":rows, "first_receipts":packed, "electric":sphere.electric}
            result, compiled_seconds, async_runs = verify_arrays(arrays, schedules=["ascending","descending"] if level <= 2 else [])
            joined = joint_readings(packed, ports)
            if result["productive_updates"] != updated or result["terminal_seals"] != seals:
                raise ValueError("Full-sphere event counts disagree")
            source_hash = sha256(rows.tobytes()).hexdigest()
            name = f"level{level}-seed{args.seed}.npz"
            ancestor = HERE/name
            compared = False
            release_rows_match = None
            if ancestor.is_file():
                with np.load(ancestor, allow_pickle=False) as previous:
                    compared = all(np.array_equal(previous[k], arrays[k]) for k in
                                   ("neighbors", "reverse", "mouths", "first_receipts"))
                    if "electric" in previous:
                        release_rows_match = np.array_equal(previous["primary_rows"], rows) and np.array_equal(previous["electric"], sphere.electric)
                        if not release_rows_match:
                            raise ValueError("Fresh detector and electric outputs disagree with the current release")
                    if not compared or not np.array_equal(previous["primary_rows"][:, :22], rows[:, :22]):
                        raise ValueError("Native geometry, classical repairs or first arrivals changed against ancestry")
            temporary_archive = scratch/name
            np.savez_compressed(temporary_archive, **arrays)
            archive = out/name
            archive.write_bytes(temporary_archive.read_bytes())
            results.append({"level":level,"seed":args.seed,"scope":"complete native sphere",
                            "primary_rows_sha256":source_hash,"ancestral_classical_rows_and_arrivals_match":compared,
                            "current_release_material_and_electric_match":release_rows_match,
                            "material_summary":sphere.summary, "electric_summary":sphere.electric_summary,
                            "native_provenance":sphere.provenance,
                            "observers":n,"enrolled_seams":result["enrolled_seams"],"component_sizes":result["component_sizes"],
                            "productive_updates":updated,"terminal_seals":seals,
                            "origin_memberships":result["origin_memberships"],
                            "local_updates_min_median_max":result["local_updates_min_median_max"],
                            "joint_readings":joined,
                            "journal_sha256":result["journal_sha256"],
                            "archive":name,"archive_bytes":archive.stat().st_size,"archive_sha256":digest(archive),
                            "primary_generation_seconds":round(primary_seconds,4),"scheduled_repair_seconds":round(elapsed,4),
                            "complete_independent_receipt_verification_seconds":compiled_seconds,
                            "asynchronous_controls":async_runs})
            del packed, arrays
            print(f"Level {level}, {n} observers: {updated} updates, {seals} seals, "
                  f"max depth {result['local_updates_min_median_max'][-1]}",flush=True)
    summary = {"release":RELEASE,"ancestral_journal_release":ANCESTOR,
               "method":"Execute versioned local comparisons over the frozen mutually enrolled seams. Within each available version this scheduler visits unsealed owners in ascending address order. It copies each acquired sharp load from the selected peer snapshot and seals at the first empty update. Receiver and supplier versions are observer records. Simulator dispatch and wall time are implementation metadata.",
               "verification":"Every first-receipt value, logical version, native ingress and reachable origin is matched against the canonical distance calculation for every observer. At levels 1 and 2 two additional asynchronous schedules independently check those same journals.",
               "scheduled_source_sha256":digest(HERE/"scheduled.cpp"),
               "runs":results}
    write_json(out/"manifest.json", summary)


def read_archive(path, owner, version):
    with np.load(path,allow_pickle=False) as archive:
        graph = archive["neighbors"]
        if not 0 <= owner < len(graph):
            raise ValueError("Owner outside archive")
        row = archive["first_receipts"][owner]
        settled = row != MISSING
        closure = int(np.max(row[settled] >> 4)) + 1
        if not 0 <= version <= closure:
            raise ValueError(f"Owner seals at version {closure}")
        receipts = []
        for origin in np.flatnonzero(settled & ((row >> 4)==version)):
            word=int(row[origin])
            slot=word & 3
            receipts.append({"origin":int(origin),"observed_sharp_load":(word>>2)&3,
                             "native_slot":slot if version else None,
                             "supplier_owner":int(graph[owner,slot]) if version else None,
                             "supplier_version":version-1 if version else None})
        return {"level":int(archive["level"]),"seed":int(archive["seed"]),"owner":owner,"version":version,
                "sealed":version==closure,"new_readings":receipts}


def verify_electric_sphere(arrays):
    """Reconstruct the native eight signed bytes for all owners from the primary receipts."""
    from ..electric import CHARGE_THIRDS, DOUBLE, VACANT, repair_terms
    from ..electric_archive import ABSENT

    rows, graph, back = arrays["primary_rows"], arrays["neighbors"], arrays["reverse"]
    seed = int(arrays["seed"])
    observed = arrays["electric"]
    if observed.dtype != np.int8 or observed.shape != (len(rows), 8):
        raise ValueError("Invalid sharp electric records")
    expected = np.full(observed.shape, ABSENT, dtype=np.int8)
    for a, row in enumerate(rows):
        load = int(row[0])
        if load == 1:
            attempt = 0
            while True:
                value = sha256(b"reciprocal-seam-electric-stock\0" + pack("<4Q", seed, 0, a, attempt)).digest()[0]
                if value < 255:
                    break
                attempt += 1
            q = CHARGE_THIRDS[1 + value % 5]
        else:
            q = CHARGE_THIRDS[DOUBLE if load == 2 else VACANT]
        expected[a,5:7] = q
        for slot, peer in enumerate(graph[a]):
            tag = int(row[4+slot])
            if tag >> 4 == 0:
                expected[a, slot] = 0
            elif tag >> 4 == 1:
                peer = int(peer)
                left = DOUBLE if (tag & 3) == 2 else VACANT
                right = VACANT if left == DOUBLE else DOUBLE
                branches = sorted({term.flux for term in repair_terms(left, right)})
                bit = sha256(b"reciprocal-seam-electric\0" + pack("<4Q", seed, 0, min(a, peer), max(a, peer))).digest()[0] & 1
                change = branches[bit ^ (a > peer)]
                expected[a,slot] = change
                expected[a,6] = q + change
    for a in np.flatnonzero(rows[:,22] == 1):
        s = int(rows[a,23])
        peer, t = int(graph[a,s]), int(back[a,s])
        q = int(expected[peer,6]) - int(expected[a,6])
        for home, slot, delta in ((a,s,q),(peer,t,-q)):
            initial = int(expected[home,slot])
            if initial == ABSENT or expected[home,7] != ABSENT:
                raise ValueError("Missing or overlapping booked electric reading")
            expected[home,3:5] = initial+delta, initial
            expected[home,7] = slot
    if not np.array_equal(observed, expected):
        raise ValueError("Sharp charges, flux changes or booked electric readings disagree with their material source")
    return sha256(observed).hexdigest()


def verify_archive(path):
    with np.load(path, allow_pickle=False) as archive:
        result,_,_ = verify_arrays(archive, schedules=[])
        electric_hash = verify_electric_sphere(archive) if "electric" in archive else None
        primary_hash = sha256(archive["primary_rows"].tobytes()).hexdigest()
    file_hash = digest(path)
    registered = False
    manifest = path.parent/"manifest.json"
    if manifest.is_file():
        receipt = next((r for r in json.loads(manifest.read_text())["runs"] if r["archive"] == path.name), None)
        if receipt is not None:
            if (receipt["archive_sha256"] != file_hash or receipt["primary_rows_sha256"] != primary_hash
                    or receipt["journal_sha256"] != result["journal_sha256"]
                    or receipt.get("electric_summary", {}).get("electric_sha256") != electric_hash):
                raise ValueError("Archive identity differs from the adjacent run manifest")
            registered = True
    return {**result, "archive_sha256":file_hash,"primary_rows_sha256":primary_hash,
            "adjacent_manifest_matched":registered, "electric_sha256":electric_hash}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    commands = cli.add_subparsers(required=True,dest="action")
    generation = commands.add_parser("generate")
    generation.add_argument("--output",type=Path,default=HERE/RELEASE)
    generation.add_argument("--levels",type=int,nargs="+",default=[1,2,3,4])
    generation.add_argument("--seed",type=int,default=DEFAULT_SEED)
    generation.add_argument("--table",type=Path)
    verification = commands.add_parser("verify")
    verification.add_argument("archive",type=Path)
    reader = commands.add_parser("read")
    reader.add_argument("archive",type=Path)
    reader.add_argument("owner",type=int)
    reader.add_argument("version",type=int)
    args=cli.parse_args()
    try:
        if args.action=="generate":
            generate(args)
        elif args.action=="verify":
            print(json.dumps(verify_archive(args.archive),indent=2))
        else:
            print(json.dumps(read_archive(args.archive,args.owner,args.version),indent=2))
    except ValueError as error:
        cli.exit(2, f"{cli.prog}: {error}\n")


if __name__=="__main__":
    main()
