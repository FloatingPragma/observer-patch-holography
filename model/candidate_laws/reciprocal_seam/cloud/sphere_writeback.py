"""Temporarily cache the full Level 13 native output on its dedicated Linux production worker."""
from hashlib import file_digest
import json
import os
from pathlib import Path
from random import Random
import signal
import subprocess
import time

import boto3

from .electric_storage import BUCKET, REGION, upload, write_json

N = 1_342_177_280
GIB = 2**30
GEOMETRY = Path("/mnt/reciprocal-seam-electric/l13")
CONTROL = Path("/var/tmp/reciprocal-seam-electric")
KEY = "runs/20261203-electric-seams-v1/"
KERNEL = "18e3153e4cdb4ee1e436a6807e6e43aa17cc34e5f7e7bee6fe30abab2518ebc1"
NAMES = ("dirty_bytes", "dirty_ratio", "dirty_background_bytes", "dirty_background_ratio",
         "dirty_expire_centisecs", "dirty_writeback_centisecs")
LIMITS = {"dirty_expire_centisecs":3_600_000, "dirty_bytes":88*GIB, "dirty_background_bytes":72*GIB}
POINTS = Random(2026120324).sample(range(N),2048)


def settings():
    return {name:int((Path("/proc/sys/vm")/name).read_text()) for name in NAMES}


def set_value(name, value):
    (Path("/proc/sys/vm")/name).write_text(str(value)+"\n")


def memory():
    info = {}
    for line in Path("/proc/meminfo").read_text().splitlines():
        name,value = line.split(":",1)
        if name in {"MemTotal","MemAvailable","Dirty","Writeback","AnonPages","Mapped"}:
            info[name]=int(value.split()[0])*1024
    return info


def producer():
    live=[]
    for file in Path("/proc").glob("[0-9]*/cmdline"):
        try:
            args=file.read_bytes().rstrip(b"\0").decode(errors="replace").split("\0")
        except (FileNotFoundError,ProcessLookupError,PermissionError):
            continue
        if (args and Path(args[0]).name=="coupled_run" and "--rows" in args and "--owners" in args
                and "--geometry" in args and Path(args[args.index("--geometry")+1]).resolve()==GEOMETRY
                and int(args[args.index("--owners")+1])==N):
            output=Path(args[args.index("--rows")+1]).resolve()
            if GEOMETRY not in output.parents or output.stat().st_size!=48*N:
                raise ValueError("Different native output")
            live.append((file.parent,output))
    if len(live)!=1:
        raise ValueError("Expected one active registered full-sphere producer")
    return live[0]


def sample(file, proc, device):
    fd=os.open(file,os.O_RDONLY)
    try:
        rows=[os.pread(fd,48,48*i) for i in POINTS]
    finally:
        os.close(fd)
    if any(len(row)!=48 for row in rows):
        raise ValueError("Short operational sample")
    done=[sum(v!=255 for v in row[4:7]) for row in rows]
    fields=(proc/"stat").read_text().rsplit(")",1)[1].split()
    counters={k:int(v) for k,v in (line.split(": ") for line in (proc/"io").read_text().splitlines())}
    disk=list(map(int,(device/"stat").read_text().split()))
    return {"utc":time.strftime("%FT%TZ",time.gmtime()),"sampled_station_rows":len(rows),
            "sampled_three_slot_comparisons":3*len(rows),"written_decision_ends":sum(done),
            "stations_with_three_decisions":sum(v==3 for v in done),"owner_probe_markers":sum(r[47]==1 for r in rows),
            "process_cpu_seconds":(int(fields[11])+int(fields[12]))/os.sysconf("SC_CLK_TCK"),
            "process_write_bytes":counters["write_bytes"],"device_written_bytes":disk[6]*512,"memory_bytes":memory()}


def main():
    subprocess.run(["systemctl","is-active","--quiet","oph-electric-deadline.timer"],check=True)
    cpu_source=Path("/mnt/reciprocal-seam-electric/science-1/rer/model/candidate_laws/reciprocal_seam/coupled/coupled_run.cpp")
    with cpu_source.open("rb") as stream:
        source=file_digest(stream,"sha256").hexdigest()
    if source!=KERNEL or os.geteuid()!=0:
        raise ValueError("Dedicated root-operated production source required")
    proc,output=producer()
    birth=(proc/"stat").read_text().rsplit(")",1)[1].split()[19]
    devnum=GEOMETRY.stat().st_dev
    device=Path("/sys/dev/block")/f"{os.major(devnum)}:{os.minor(devnum)}"
    prev=settings();first=sample(output,proc,device)
    if first["memory_bytes"]["MemAvailable"]<128*GIB or first["memory_bytes"]["MemTotal"]<200*GIB:
        raise ValueError("Insufficient measured memory headroom")
    s3=boto3.client("s3",region_name=REGION);folder=CONTROL/"writeback-controls";folder.mkdir(exist_ok=True)
    def emit(tag,report):
        local=folder/(tag+".json");write_json(local,report)
        upload(s3,BUCKET,KEY+"audits/level13-writeback/"+local.name,local)
    start={"schema":"oph.aws.native-sphere.writeback-start.v1","release":"20261203-electric-seams-v1","run":"level13",
           "producer_source_sha256":source,"native_output_bytes":48*N,"previous_vm_settings":prev,
           "selected_vm_settings":LIMITS,"minimum_available_guard_bytes":96*GIB,"maximum_wall_seconds":5400,
           "sample_before":first,"sample_scope":"Fixed transfer-progress slots only. Physical results are taken from finalized committed archives."}
    emit("start",start)
    points=[];stop=False;reason="";last=first
    def terminate(signum,frame):
        nonlocal stop
        stop=True
    signal.signal(signal.SIGTERM,terminate);signal.signal(signal.SIGINT,terminate)
    initialized=time.monotonic()
    try:
        for name,value in LIMITS.items():
            set_value(name,value)
        if any(settings()[name]!=value for name,value in LIMITS.items()):
            raise RuntimeError("Kernel rejected temporary limits")
        while not stop:
            if time.monotonic()-initialized>5400:
                reason="bounded VM caching interval elapsed";break
            if not (proc/"stat").exists() or (proc/"stat").read_text().rsplit(")",1)[1].split()[19]!=birth:
                reason="registered material producer exited";break
            if memory()["MemAvailable"]<96*GIB:
                reason="memory headroom guard";break
            try:
                last=sample(output,proc,device)
            except (FileNotFoundError,ProcessLookupError):
                reason="registered material producer exited";break
            points.append(last)
            s3.put_object(Bucket=BUCKET,Key=KEY+"control/writeback-monitor.json",Body=json.dumps(last).encode(),ContentType="application/json")
            time.sleep(30)
    finally:
        # Writing a *_bytes limit resets its corresponding *_ratio, and vice versa.
        # Restore the original representation of each pair on the dedicated host.
        for stem in ("dirty","dirty_background"):
            key = stem+("_bytes" if prev[stem+"_bytes"] else "_ratio")
            set_value(key,prev[key])
        set_value("dirty_expire_centisecs",prev["dirty_expire_centisecs"])
        restored=settings()
        if restored!=prev:
            raise RuntimeError("Original sysctls did not restore")
        finish={"schema":"oph.aws.native-sphere.writeback-finish.v1","release":"20261203-electric-seams-v1","run":"level13",
                "producer_source_sha256":source,"reason":reason or "coordinator stopped","previous_vm_settings":prev,
                "restored_vm_settings":restored,"wall_seconds":round(time.monotonic()-initialized,3),"samples":points}
        emit("finish",finish)


if __name__=="__main__":
    main()
