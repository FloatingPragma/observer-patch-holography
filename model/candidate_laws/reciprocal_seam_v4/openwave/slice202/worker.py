"""One new private run. Shared primary, certified journal, then v4 comparisons."""

from concurrent.futures import ThreadPoolExecutor
from hashlib import file_digest
import gzip
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

from model.candidate_laws.reciprocal_seam import RELEASE

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
LAW = ROOT / "model/candidate_laws/reciprocal_seam"
NATIVE = "model.candidate_laws.reciprocal_seam"
EXPERIMENT = "model.candidate_laws.reciprocal_seam_v4.openwave.slice202"
SEED = 2026120202
RADIUS = 13952
HALO = 96
NAME = f"level202-r{RADIUS}"
OLD = "level202-r7904"
MATERIAL = (
    "keys.u64",
    "geometry.json",
    "neighbors.u32",
    "ports.u8",
    "reverse.u8",
    "core-mask.u8",
    "boundary.json",
    "summary.json",
    "rows.u8",
    "electric.i8",
    "electric-summary.json",
)


def digest(path):
    with path.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def load(path):
    return json.loads(path.read_bytes())


def write(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def main():
    import boto3
    from model.candidate_laws.reciprocal_seam.cloud.electric_storage import (
        BUCKET,
        upload,
    )

    job = os.environ["JOB"]
    assert job.startswith("20261213-v4-r13952-") and job.split("-")[-1].isdigit()
    client = boto3.client("s3", region_name="us-east-1")
    home = ROOT.parent
    deps = home / "deps"
    work = home / "work"
    work.mkdir()
    base = work / "inputs"
    base.mkdir()
    shutil.copyfile(
        deps / "cloud/geometry/topology-protocol.json", base / "topology-protocol.json"
    )
    ref = home / "input"
    old = load(ref / "level202-central.json")
    assert old["last_exact_version"] == 7904 and old["base_seed"] == SEED
    assert old["journal_file_sha256"] == digest(ref / old["journal"])
    out = work / NAME
    out.mkdir()
    data = work / "l202"
    reports = work / "reports"
    reports.mkdir()
    elapsed = {}
    start = time.monotonic()

    def stage(label, *args, result=None):
        before = time.monotonic()
        print("Starting", label, round(before - start, 2), flush=True)
        if result:
            with result.open("w") as f:
                subprocess.run(args, stdout=f, check=True)
        else:
            subprocess.run(args, check=True)
        elapsed[label] = round(time.monotonic() - before, 3)
        print("Completed", label, elapsed[label], flush=True)

    def send(path):
        key = str(path.relative_to(work))
        return key, upload(client, BUCKET, f"runs/{job}/results/{key}", path)

    py = [sys.executable, "-B", "-u"]
    table = work / "tables.bin"
    with gzip.open(LAW / "coupled/tables.bin.gz", "rb") as f, table.open("wb") as dst:
        shutil.copyfileobj(f, dst)
    assert (
        digest(table)
        == "7537d4f64fd7e4e39cc2ed1dc9587b0639efaa67f6c8f4ee206e61fcf82be13a"
    )
    for name, source in [
        ("boundary", deps / "boundary/closure_check.cpp"),
        ("primary", LAW / "coupled/coupled_run.cpp"),
    ]:
        stage(
            name + "-compile",
            "c++",
            "-O3",
            "-std=c++17",
            "-mcpu=native",
            source,
            "-o",
            work / name,
        )
    registration = dict(
        job=job,
        instance_type=os.environ["BOX"],
        core_radius=RADIUS,
        halo=HALO,
        seed=SEED,
        observer_address=old["observer_native_address"],
        parent_sha256=old["journal_file_sha256"],
        release=RELEASE,
        bundle_sha256=os.environ["BUNDLE"],
        primary="shared v3 and v4",
        release_comparisons="separate v4 copies, no self-starting free evolution assumed",
    )
    write(out / "registration.json", registration)
    send(out / "registration.json")
    stage(
        "geometry",
        *py,
        "-m",
        EXPERIMENT + ".fast",
        base / "topology-protocol.json",
        str(old["observer_native_address"]),
        str(RADIUS + HALO),
        base / "L202.npz",
        "--compare-reference",
        "128",
        result=out / "geometry-certificate.json",
    )
    stage(
        "materialize",
        *py,
        deps / "cloud/geometry/geometry_driver.py",
        "--work",
        work,
        "--only",
        "slice",
        "--core-radius",
        str(RADIUS),
        "--halo",
        str(HALO),
    )
    cert = load(out / "geometry-certificate.json")
    geo = load(data / "geometry.json")
    assert (
        geo["owners"]
        == cert["owners"]
        == 1 + 3 * (RADIUS + HALO) * (RADIUS + HALO + 1) // 2
    )
    assert (
        cert["archived_certificates_compared"] == 128
        and geo["address_base"] == old["key_offset_base"]
    )
    assert geo["core"] == 1 + 3 * RADIUS * (RADIUS + 1) // 2
    stage(
        "boundary",
        work / "boundary",
        data,
        str(SEED),
        "3",
        result=data / "boundary.json",
    )
    assert load(data / "boundary.json")["core_certified"]
    stage(
        "primary",
        work / "primary",
        "--geometry",
        data,
        "--owners",
        str(geo["owners"]),
        "--seed",
        str(SEED),
        "--keys",
        data / "keys.u64",
        "--core",
        data / "core-mask.u8",
        "--tables",
        table,
        "--rows",
        data / "rows.u8",
        "--summary",
        data / "summary.json",
    )
    assert load(data / "summary.json")["all_core_dependencies_certified"]

    # Both readers now have the same immutable primary. The journal reads
    # initial loads and ingress, independent of terminal electric shot 0.
    with ThreadPoolExecutor(max_workers=2) as readers:
        a = readers.submit(
            stage,
            "electric",
            *py,
            "-m",
            NATIVE + ".electric_archive",
            data,
            "--seed",
            str(SEED),
        )
        b = readers.submit(
            stage,
            "journal",
            *py,
            "-c",
            "from pathlib import Path; import sys; from model.candidate_laws.reciprocal_seam import RELEASE; from model.candidate_laws.reciprocal_seam.cloud.expanded_slice import run; run(*map(Path,sys.argv[1:]),release=RELEASE)",
            data,
            ref / "level202-central.json",
            out,
        )
        a.result()
        b.result()
    r = load(out / "level202-central.json")
    e = load(data / "electric-summary.json")
    assert (
        r["last_exact_version"] == RADIUS
        and r["nested_control"]["unchanged_through_version"] == 7904
    )
    assert e["owners"] == geo["owners"] and e["shot"] == 0 and e["seed"] == SEED
    material = out / "material"
    material.mkdir()
    for name in MATERIAL:
        (material / name).hardlink_to(data / name)
    write(
        out / "execution.json",
        dict(stages=elapsed, wall_seconds=time.monotonic() - start),
    )
    print("Uploading certified products", flush=True)
    with ThreadPoolExecutor(max_workers=8) as workers:
        files = dict(
            workers.map(
                send,
                sorted(
                    f
                    for f in out.rglob("*")
                    if f.is_file() and f.name != "registration.json"
                ),
            )
        )
    reg = out / "registration.json"
    files[str(reg.relative_to(work))] = dict(
        bytes=reg.stat().st_size, sha256=digest(reg)
    )
    manifest = dict(
        schema="reciprocal-seam-v4.shared-primary.v1",
        run=NAME,
        job=job,
        release=RELEASE,
        owners=geo["owners"],
        reporting_owners=geo["core"],
        seed=SEED,
        native_kernel_sha256=digest(LAW / "coupled/coupled_run.cpp"),
        electric_kernel_sha256=digest(LAW / "coupled/electric_run.cpp"),
        last_exact_version=r["last_exact_version"],
        origin_count=r["origin_count"],
        journal_scope=r["scope"],
        closure_certified=r["closure_certified"],
        files=files,
    )
    write(out / "manifest.json", manifest)
    send(out / "manifest.json")
    print("Journal certified", r["nested_control"], flush=True)
    stage(
        "follow",
        *py,
        "-m",
        EXPERIMENT + ".follow",
        "--run",
        out,
        "--output",
        reports / "follow.json",
    )
    send(reports / "follow.json")
    with ThreadPoolExecutor(max_workers=2) as readers:
        a = readers.submit(
            stage, "census", *py, "-m", EXPERIMENT + ".census", out, reports
        )
        b = readers.submit(
            stage,
            "arrival",
            *py,
            "-m",
            EXPERIMENT + ".follow_arrival",
            "--run",
            out,
            "--input",
            reports / "follow.json",
            "--output",
            reports / "arrival.json",
        )
        a.result()
        send(reports / "census.json")
        b.result()
        send(reports / "arrival.json")
    write(
        reports / "complete.json",
        dict(
            job=job,
            manifest_sha256=digest(out / "manifest.json"),
            seconds=time.monotonic() - start,
            stages=elapsed,
            reports={p.name: digest(p) for p in sorted(reports.glob("*.json"))},
        ),
    )
    send(reports / "complete.json")
    print("DONE", time.monotonic() - start, flush=True)


if __name__ == "__main__":
    main()
