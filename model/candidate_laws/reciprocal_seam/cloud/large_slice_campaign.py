"""Calibrate, register and execute a larger, independently timed native Level 202 cut."""
import argparse
import json
import math
import os
from pathlib import Path
import platform
import subprocess
import sys
import tempfile
import threading
from time import monotonic

import boto3

from .. import RELEASE
from ..experiments.neutral_current.native_preparation import TABLE_HASH
from .. import level202_observer
from . import expanded_slice
from .electric_campaign import LAW, SLICE_SEED, announce, bind, derive_index, digest, environment, load, staging
from .electric_storage import BUCKET, REGION, upload, write_json
from model.experiments.mamenas_visser_formation.lss202_geometry.topology import source_fingerprints

PACKAGE = "model.candidate_laws.reciprocal_seam"
CENTER = 56601947985446557142046047589214066294664252941931586740751162929564500292164119447400570899889168912278343529357548623758
HALO = 96
PILOT = 1152
TARGET = 3600
BINARY_SOURCES = ("coupled/coupled_run.cpp", "coupled/electric_run.cpp", "level202_observer.cpp")


def sample_pss(pid):
    queue = [pid]
    total = 0
    while queue:
        pid = queue.pop()
        directory = Path("/proc")/str(pid)
        try:
            for line in (directory/"smaps_rollup").read_text().splitlines():
                if line.startswith("Pss:"):
                    total += int(line.split()[1]) * 1024
                    break
            queue.extend(map(int,(directory/f"task/{pid}/children").read_text().split()))
        except (FileNotFoundError,ProcessLookupError,PermissionError):
            pass
    return total


def measure(args, directory, label, output=None):
    work, _, _ = environment()
    destination = output or directory/f"{label}.log"
    stage = directory/f"{label}-profile.json"
    if stage.is_file():
        return load(stage)
    announce(f"{directory.name}: {label}")
    ncpu = len(os.sched_getaffinity(0))
    started = monotonic()
    maximum = [0]
    done = threading.Event()
    with destination.open("wb") as sink:
        proc = subprocess.Popen(args,stdout=sink)
        def monitor():
            while not done.is_set():
                maximum[0] = max(maximum[0], sample_pss(proc.pid))
                done.wait(2)
        thread = threading.Thread(target=monitor)
        thread.start()
        try:
            _, status, usage = os.wait4(proc.pid, 0)
            proc.returncode = os.waitstatus_to_exitcode(status)
        finally:
            done.set()
            thread.join()
        if proc.returncode:
            raise RuntimeError(f"{label} exited {proc.returncode}: {destination.read_bytes()[-1000:]!r}")
    seconds = monotonic()-started
    cpu = usage.ru_utime + usage.ru_stime
    report = {"wall_seconds":round(seconds,3),"cpu_seconds":round(cpu,3),
              "elapsed_core_equivalents":round(cpu/seconds,3),"fraction_of_available_cpu":cpu/seconds/ncpu,
              "kernel_max_individual_rss_bytes":usage.ru_maxrss*1024,
              "peak_process_tree_pss_bytes_sampled":maximum[0],"pss_sample_seconds":2}
    write_json(stage,report)
    print(label,report,flush=True)
    return report


def command(*args):
    return [sys.executable,"-B","-m",*args]


def register(work, pilot):
    tokens = pilot["stages"]
    measured = sum(s["wall_seconds"] for s in tokens.values())
    pilot_rows = pilot["owners"]
    pilot_peak = max(s["peak_process_tree_pss_bytes_sampled"] for s in tokens.values())
    available = int(next(line for line in Path("/proc/meminfo").read_text().splitlines()
                         if line.startswith("MemTotal:")).split()[1])*1024
    # The geometry compiler, address map and source record census scale with the finite ball's area.
    # Reserve one quarter of physical memory for the OS, allocator overhead and sampling error.
    nrows = min(pilot_rows * TARGET / measured, pilot_rows * .75 * available / max(pilot_peak,1))
    radius = max(3584, min(16384, int((math.sqrt(nrows / 1.5)-HALO)//32)*32))
    forecast = 1+3*(radius+HALO)*(radius+HALO+1)//2
    record = {"schema":"oph.reciprocal-seam.level202.calibrated-cut.v1","release":RELEASE,
              "center":str(CENTER),"seed":SLICE_SEED,"core_radius":radius,"halo_rings":HALO,
              "registered_before_execution":True,"target_scientific_seconds":TARGET,
              "calibration":pilot,"estimated_buffered_owners":forecast,
              "estimated_scientific_seconds":round(measured*forecast/pilot_rows,1),
              "model":"Measured total native geometry, extraction, material, boundary, electric and selected journal wall time per buffered pilot owner; area extrapolation about the same center, rounded down to 32 native hops.",
              "measured_physical_memory_bytes":available,"cpu_affinity_count":len(os.sched_getaffinity(0)),
              "reserved_memory_fraction":0.25,"system":platform.platform(),"instance_type":"r8gd.8xlarge",
              "source_bundle_sha256":os.environ["RS_BUNDLE_SHA256"],
              "base_bundle_sha256":"0bf835b4da614d18fee0afa4b4d38f1b255b45d5b815c90350a168feada4bf62",
              "geometry_sources_sha256":source_fingerprints(),
              "geometry_extractor_sha256":digest(work/"legacy/deps/cloud/geometry/geometry_driver.py"),
              "detector_calibration_sha256":TABLE_HASH,"sources_sha256":{n:digest(LAW/n) for n in BINARY_SOURCES},
              "compiled_binaries_sha256":{n:digest(work/n) for n in ("coupled-material","boundary-closure","pointed-journal","sharp-electric")},
              "compiler_version":subprocess.check_output(["c++","--version"],text=True).splitlines()[0]}
    path = work/"size-registration.json"
    write_json(path,record)
    upload(boto3.client("s3",region_name=REGION),BUCKET,f"runs/{RELEASE}/supplement-control/size-registration.json",path)
    return record


def journal_worker(folder, output, parent):
    if parent:
        expanded_slice.run(folder,parent,output,release=RELEASE)
    else:
        inputs = {n:digest(folder/n) for n in level202_observer.HASHES}
        level202_observer.replay(folder,output,input_hashes=inputs, release=RELEASE,base_release=RELEASE)


def run_science(radius, production=False):
    work, root, table = environment()
    folder = work/("science-core-"+str(radius))
    folder.mkdir(exist_ok=True)
    data = folder/"l202"
    inputs = folder/"inputs"
    inputs.mkdir(exist_ok=True)
    protocol = work/"inputs/topology-protocol.json"
    if not (inputs/"topology-protocol.json").exists():
        (inputs/"topology-protocol.json").hardlink_to(protocol)
    package = "model.experiments.mamenas_visser_formation.lss202_geometry.topology"
    worker_count = len(os.sched_getaffinity(0))
    stages = {}
    stages["geometry_certification"] = measure(
        command(package, protocol,str(CENTER),str(radius+HALO),inputs/"L202.npz","--workers",str(worker_count),
                "--compare-reference","128"),folder,"geometry-certification",folder/"geometric-certificate.json")
    stages["geometry_materialization"] = measure(
        [sys.executable,work/"legacy/deps/cloud/geometry/geometry_driver.py","--work",folder,
         "--only","slice","--core-radius",str(radius),"--halo",str(HALO)],folder,"geometry-materialization")
    geo = load(data/"geometry.json")
    stages["boundary_closure"] = measure([work/"boundary-closure",data,str(SLICE_SEED),"3"],
                                         folder,"boundary-closure",data/"boundary.json")
    stages["material"] = measure([work/"coupled-material","--geometry",data,"--owners",str(geo["owners"]),
                                  "--seed",str(SLICE_SEED),"--keys",data/"keys.u64","--core",data/"core-mask.u8",
                                  "--tables",table,"--rows",data/"rows.u8","--summary",data/"summary.json"],
                                 folder,"material")
    stages["electric"] = measure(command(PACKAGE+".electric_archive",data,"--seed",str(SLICE_SEED)),folder,"electric")
    output = root/f"level202-r{radius}" if production else folder/"journal"
    args = command(PACKAGE+".cloud.large_slice_campaign","--journal",data,output)
    if production:
        args.extend(["--parent",work/"prior/level202-central.json"])
    stages["journal"] = measure(args,folder,"selected-journal")
    certificate = load(folder/"geometric-certificate.json")
    if geo["owners"] != certificate["owners"] or certificate["archived_certificates_compared"] != 128:
        raise ValueError("Native Level 202 layout and independently certified angular ports differ")
    if not load(data/"boundary.json")["core_certified"]:
        raise ValueError("Material reader cannot certify the full reporting core")
    return {"radius":radius,"owners":geo["owners"],"reporting_owners":geo["core"],"stages":stages,
            "geometry_certificate":certificate,"geometry_receipt_sha256":digest(data/"geometry.json"),
            "scientific_wall_seconds":round(sum(s["wall_seconds"] for s in stages.values()),3)}


def main():
    work, root, table = environment()
    scratch = work/"tmp"
    scratch.mkdir(exist_ok=True)
    os.environ["TMPDIR"] = tempfile.tempdir = str(scratch)
    bins = {"coupled-material": LAW/BINARY_SOURCES[0],"sharp-electric": LAW/BINARY_SOURCES[1],
            "pointed-journal":LAW/BINARY_SOURCES[2],"boundary-closure":work/"legacy/deps/boundary/closure_check.cpp"}
    for name,source in bins.items():
        subprocess.run(["c++","-O3","-std=c++17",source,"-o",work/name]+(["-lcrypto"] if name=="sharp-electric" else []),check=True)
    ref = work/"prior"
    ref.mkdir(exist_ok=True)
    client = boto3.client("s3",region_name=REGION)
    prefix = f"runs/{RELEASE}/observations/"
    for name in ("level202-central.json","level202-central-journal.npz"):
        client.download_file(BUCKET,prefix+"level202-r3000/"+name,str(ref/name))
    prior = load(ref/"level202-central.json")
    if prior["release"] != RELEASE or digest(ref/prior["journal"]) != prior["journal_file_sha256"]:
        raise ValueError("Nested comparator does not match the canonical new electric release")
    plan = load(work/"size-registration.json") if (work/"size-registration.json").exists() else register(work,run_science(PILOT))
    radius = plan["core_radius"]
    key = f"level202-r{radius}"
    measure_data = run_science(radius,True)
    output = root/key
    folder = work/f"science-core-{radius}"
    data = folder/"l202"
    result = load(output/"level202-central.json")
    if result["last_exact_version"] != radius or result["nested_control"]["unchanged_through_version"] != 3000:
        raise ValueError("Native expanded journal did not reach its certified horizon")
    write_json(output/"execution.json",measure_data)
    write_json(output/"size-registration.json",plan)
    derive_index(data,root,key,result)
    bind(data,output/"material")
    staging(key,{"closure_certified":result["closure_certified"],"journal_scope":"selected native observer certified prefix",
                 "last_exact_version":result["last_exact_version"],"origin_count":result["origin_count"],
                 "receipt":key+"/level202-central.json","journal":key+"/"+result["journal"],
                 "scientific_wall_seconds":measure_data["scientific_wall_seconds"],
                 "execution":key+"/execution.json","preparation":key+"/size-registration.json"})
    write_json(root/"supplementary.json",{"schema":"oph.reciprocal-seam.observations.supplementary.v1","release":RELEASE,
               "runs":{key:load(work/f"staged-{key}.json")}})
    upload(client,BUCKET,prefix+"supplementary.json",root/"supplementary.json")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--journal",nargs=2,type=Path)
    cli.add_argument("--parent",type=Path)
    args = cli.parse_args()
    if args.journal:
        journal_worker(*args.journal,args.parent)
    else:
        main()
