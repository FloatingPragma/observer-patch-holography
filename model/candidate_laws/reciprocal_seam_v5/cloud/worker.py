"""Generate v5 records from native wiring. Only the explicitly pinned geometry is inherited."""

import argparse
import gzip
import json
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from hashlib import file_digest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"
LAW = "reciprocal_seam_v5"
RELEASE = "20261216-recorded-seam-v5"
ORDER = ["level1", "level2", "level3", "level4", "level8", "level10", "level202-r13952"]
START = time.monotonic()
Q = [0, 1, 1, 1, 0, -3, -3]
L = [0, 1, 1, 1, 1, 1, 2]
FIELDS = np.dtype([("key", "<u8"), ("version", "<u4"), ("load", "u1"), ("port", "u1")])


def log(*v):
    print(round(time.monotonic() - START, 2), *v, flush=True)


def digest(path):
    with path.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def write(path, record):
    path.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")


def read(path):
    return json.loads(path.read_bytes())


def run(tool, *args, result=False):
    log(tool, *(str(x) for x in args[:3]))
    if result:
        return json.loads(subprocess.check_output([ROOT / tool, *map(str, args)]))
    subprocess.run([ROOT / tool, *map(str, args)], check=True)


def compile_sources(spec):
    assert (
        spec["law"] == LAW and spec["release"] == RELEASE and sys.byteorder == "little"
    )
    for key, sha in spec["sources"].items():
        assert digest(ROOT / key) == sha
    table = ROOT / "tables.bin"
    with gzip.open(ROOT / "tables.bin.gz", "rb") as src, table.open("wb") as dest:
        shutil.copyfileobj(src, dest)
    assert (
        digest(table)
        == "7537d4f64fd7e4e39cc2ed1dc9587b0639efaa67f6c8f4ee206e61fcf82be13a"
    )

    def compile_one(label):
        extra = ["-lcrypto"] if label == "primary" and sys.platform != "darwin" else []
        subprocess.run(
            [
                "c++",
                "-O3",
                "-std=c++17",
                "-pthread",
                "-I",
                ROOT,
                ROOT / (label + ".cpp"),
                "-o",
                ROOT / label,
                *extra,
            ],
            check=True,
        )

    with ThreadPoolExecutor(max_workers=5) as pool:
        list(
            pool.map(
                compile_one,
                ["primary", "level202_observer", "journal_all", "catalogue", "peers"],
            )
        )


def wiring(spec, name, mat, remote):
    def get(item):
        k, meta = item
        file = mat / k
        source = ROOT / "wiring" / name / k
        if source.is_file():
            shutil.copyfile(source, file)
        elif remote:
            from electric_storage import ACCOUNT, BUCKET

            remote.download_file(
                BUCKET,
                f"runs/{os.environ['JOB']}/input/geometry/{name}/material/{k}",
                str(file),
                ExtraArgs={"ExpectedBucketOwner": ACCOUNT},
            )
        else:
            raise FileNotFoundError(source)
        assert (
            file.stat().st_size == meta["bytes"] and digest(file) == meta["sha256"]
        ), k

    with ThreadPoolExecutor(max_workers=5) as pool:
        list(pool.map(get, spec["wiring"].items()))
    if spec["level"] == 202:
        geom = read(mat / "geometry.json")
        bound = read(mat / "boundary.json")
        assert geom["owners"] == spec["owners"] and geom["core"] == 292008385
        assert geom["core_radius"] == 13952 and geom["halo_rings"] == 96
        assert (
            bound["core_certified"]
            and bound["seed"] == spec["seed"]
            and bound["terminal_read_owner_radius"] >= 3
        )
        return geom
    return {
        "center_index": 0,
        "owners": spec["owners"],
        "core": spec["owners"],
        "address_base": "0",
        "center": "0",
    }


def primary(spec, mat):
    large = spec["level"] == 202
    run(
        "primary",
        "--geometry",
        mat,
        "--owners",
        spec["owners"],
        "--seed",
        spec["seed"],
        "--shot",
        0,
        "--keys",
        mat / "keys.u64" if large else "implicit",
        "--core",
        mat / "core-mask.u8" if large else "all",
        "--tables",
        ROOT / "tables.bin",
        "--rows",
        mat / "rows.u8",
        "--visits",
        mat / "visits.u8",
        "--electric",
        mat / "electric.i8",
        "--summary",
        mat / "summary.json",
        "--electric-summary",
        mat / "electric-summary.json",
    )
    s = read(mat / "summary.json")
    assert s["all_core_dependencies_certified"] and s["law"] == LAW and s["passes"] == 1
    assert s["seed"] == spec["seed"] and s["shot"] == 0
    assert s["initial_squares"] - s["terminal_squares"] == 2 * s["strict_all_owners"]
    assert s["owners_including_halo"] == spec["owners"]
    log(
        "primary strict, odd, residual",
        s["strict_all_owners"],
        s["odd_all_owners"],
        s["residual_strict_all_owners"],
    )
    return s


def mapped(mat, f, dt, cols):
    return np.memmap(mat / f, dtype=dt, mode="r").reshape(-1, cols)


def all_journals(spec, mat, out):
    n = spec["owners"]
    path = out / "receipts.u16"
    totals = run("journal_all", mat, n, path, result=True)
    assert digest(path) == spec["first_receipts_raw_sha256"]
    path_npz = out / f"level{spec['level']}-seed{spec['seed']}.npz"
    np.savez_compressed(
        path_npz,
        level=np.int16(spec["level"]),
        seed=np.uint64(spec["seed"]),
        neighbors=mapped(mat, "neighbors.u32", "<u4", 3),
        reverse=mapped(mat, "reverse.u8", "u1", 3),
        mouths=mapped(mat, "ports.u8", "u1", 3),
        primary_rows=mapped(mat, "rows.u8", "u1", 48),
        first_receipts=mapped(out, path.name, "<u2", n),
        electric=mapped(mat, "electric.i8", "i1", 8),
        visits=mapped(mat, "visits.u8", "u1", 12),
        law=LAW,
        release=RELEASE,
        shot=np.int32(0),
    )
    with np.load(path_npz, allow_pickle=False) as data:
        assert np.array_equal(data["first_receipts"], mapped(out, path.name, "<u2", n))
    path.unlink()
    return totals


def journal(spec, mat, out, geo):
    large = spec["level"] == 202
    extra = [] if large else ["--complete"]
    raw = out / "origins.bin"
    stats = run(
        "level202_observer",
        mat,
        spec["owners"],
        geo["center_index"],
        out,
        *extra,
        result=True,
    )
    pin = digest(raw)
    if "raw_origin_rows_sha256" in spec:
        assert pin == spec["raw_origin_rows_sha256"]
    else:
        stats["all_observers"] = all_journals(spec, mat, out)
    if large:
        assert (
            stats["first_halo_version"] == 13953
            and stats["last_exact_version"] == 13952
        )
    tag = "level202-central" if large else f"level{spec['level']}-observer0"
    route = out / (tag + "-route.txt.gz")
    route.write_bytes(gzip.compress((out / "route.txt").read_bytes(), mtime=0))
    (out / "route.txt").unlink()
    file = out / (tag + "-journal.npz")
    origins = np.memmap(raw, mode="r", dtype=FIELDS)
    assert len(origins) == stats["origin_count"]
    keys, versions = origins["key"], origins["version"].astype("<i4")
    assert (keys[1:] > keys[:-1]).all()
    np.savez_compressed(
        file,
        offset_delta=np.diff(keys, prepend=np.uint64(0)),
        version_delta=np.diff(versions, prepend=np.int32(0)),
        port_and_load=origins["port"] * 4 + origins["load"],
    )
    with np.load(file, allow_pickle=False) as d:
        assert np.array_equal(np.cumsum(d["offset_delta"], dtype="<u8"), keys)
        assert np.array_equal(np.cumsum(d["version_delta"], dtype="<i4"), versions)
        assert np.array_equal(d["port_and_load"] % 4, origins["load"])
        assert np.array_equal(d["port_and_load"] // 4, origins["port"])
    raw.unlink()
    stats.update(
        law=LAW,
        release=RELEASE,
        level=spec["level"],
        seed=spec["seed"],
        shot=0,
        raw_origin_rows_sha256=pin,
        journal=file.name,
        journal_file_sha256=digest(file),
        route=route.name,
        route_sha256=digest(route),
        observer_index=geo["center_index"],
        observer_native_address=geo["center"],
        key_offset_base=geo["address_base"],
        observer_key=int(geo["center"]) - int(geo["address_base"]),
        closed_journal=not large,
        scope="Initial home loads at first receipt. The receiver's own record starts at zero. Terminal labels and branch choices are separate records.",
    )
    if not large:
        stats["seal_version"] = stats["last_exact_version"] + 1
    write(out / (tag + ".json"), stats)
    return stats


def peer_journals(mat, out, reference):
    path = out / "journals"
    path.mkdir()
    run("peers", mat, path)
    subprocess.run([sys.executable, "-B", ROOT / "peers.py", path], check=True)
    reports = read(path / "histories.json")
    centre = [v for v in reports["records"] if v["receiver"] == 1597151118]
    assert len(centre) == 1 and centre[0]["raw_origin_rows_sha256"] == reference
    for p in path.iterdir():
        if p.suffix in {".bin", ".csv", ".tsv"}:
            p.unlink()
    return reports


def sample(mat, geo):
    """Every internal offer among the first three graph rings on the same central chart."""
    g = mapped(mat, "neighbors.u32", "<u4", 3)
    r = mapped(mat, "reverse.u8", "u1", 3)
    p = mapped(mat, "ports.u8", "u1", 3)
    rows = mapped(mat, "rows.u8", "u1", 48)
    visits = mapped(mat, "visits.u8", "u1", 12)
    e = mapped(mat, "electric.i8", "i1", 8)
    keys = np.memmap(mat / "keys.u64", mode="r", dtype="<u8")
    core = np.memmap(mat / "core-mask.u8", mode="r", dtype="u1")
    center = geo["center_index"]
    level = {center: 0}
    for h in range(1, 4):
        for u in list(level):
            for j in g[u]:
                level.setdefault(int(j), h)
    pairs = []
    for i in sorted(level):
        assert core[i]
        for s in range(3):
            j = int(g[i, s])
            if i >= j or j not in level:
                continue
            t = int(r[i, s])
            tag = int(rows[i, 4 + s]) >> 4
            k = ["quiet", "strict", "tie", "abstain"][tag]
            v = [int(visits[a, 2 + b]) for a, b in [(i, s), (j, t)]]
            w = [int(visits[a, 5 + b]) for a, b in [(i, s), (j, t)]]
            f = lambda c, tab: [tab[z] if z < 7 else None for z in c]
            pairs.append(
                {
                    "panel": "central",
                    "id": int(keys[i]) * 3 + s,
                    "owners": [int(keys[i]), int(keys[j])],
                    "slots": [s, t],
                    "ports": [int(p[i, s]), int(p[j, t])],
                    "rings": [level[i], level[j]],
                    "incoming": f(v, L),
                    "outgoing": f(w, L),
                    "charges_in": f(v, Q),
                    "charges_out": f(w, Q),
                    "depth": int(rows[i, 8 + 2 * s]) + 256 * int(rows[i, 9 + 2 * s]),
                    "kind": k,
                    "residual_strict": tag != 3
                    and abs(int(rows[i, 1]) - int(rows[j, 1])) == 2,
                    "flux": int(e[i, s]) if tag != 3 else None,
                }
            )
    return pairs


def catalogue(spec, mat, out, geo, primary_data):
    d = out / "catalogue"
    d.mkdir()
    large = spec["level"] == 202
    totals = run(
        "catalogue", mat, d, spec["owners"], "slice" if large else "whole", result=True
    )
    for name, source in {
        "all_strict": "strict_all_owners",
        "all_odd": "odd_all_owners",
        "all_quiet": "quiet_all_owners",
        "all_abstained": "abstained_all_owners",
        "all_exchanges": "exchanges_all_owners",
        "residual_strict": "residual_strict_both_core",
        "strict": "strict_both_core",
        "core": "reported_owners",
    }.items():
        assert totals[name] == primary_data[source], (
            name,
            totals[name],
            primary_data[source],
        )
    assert totals["booked"] == primary_data["core_probe_status_counts"][1]
    assert totals["offers"] == sum(totals["group_counts"].values())
    assert 2 * totals["offers"] + totals["crossing"] == 3 * totals["core"]
    for key, count in totals["group_counts"].items():
        path = d / (key + ".bin")
        assert path.stat().st_size == count * 24
        if count == 0:
            path.unlink()
    assert (d / "footprints.bin").stat().st_size == 40 * totals["footprint_edges"]
    assert (d / "formations.bin").stat().st_size == 32 * (
        totals["complete_footprints"] + totals["rim_footprints"]
    )
    if large:
        write(d / "central.json", sample(mat, geo))
    write(d / "counts.json", totals)
    return totals


def execute(small, remote):
    plan = read(ROOT / "inputs.json")
    assert __debug__
    job = os.environ.get("JOB", "local")
    if remote:
        import boto3
        from botocore.config import Config
        from electric_storage import BUCKET, upload

        assert job.startswith("20261216-v5-r13952-") and job.rsplit("-", 1)[1].isdigit()
        s3 = boto3.client(
            "s3",
            region_name="us-east-1",
            config=Config(max_pool_connections=64, retries={"max_attempts": 6}),
        )
    else:
        s3 = None

    def send(path):
        key = path.relative_to(OUT).as_posix()
        if remote:
            return key, upload(s3, BUCKET, f"runs/{job}/results/{key}", path)
        return key, {"bytes": path.stat().st_size, "sha256": digest(path)}

    OUT.mkdir()
    compile_sources(plan)
    receipt = {
        "schema": "oph.seam-v5.campaign.v1",
        "law": LAW,
        "release": RELEASE,
        "job": job,
        "runs": {},
    }
    write(OUT / "inputs.json", plan)
    receipt["inputs"] = send(OUT / "inputs.json")[1]
    for name in ORDER[:4] if small else ORDER:
        log("start", name)
        started = time.monotonic()
        spec = plan["preparation"][name]
        out = OUT / name
        mat = out / "material"
        mat.mkdir(parents=True)
        geo = wiring(spec, name, mat, s3)
        s = primary(spec, mat)
        with ThreadPoolExecutor(max_workers=3) as pool:
            record = pool.submit(journal, spec, mat, out, geo)
            census = pool.submit(catalogue, spec, mat, out, geo, s)
            if spec["level"] == 202:
                peers = pool.submit(
                    peer_journals, mat, out, spec["raw_origin_rows_sha256"]
                )
                log("peer reports", len(peers.result()["records"]))
            j = record.result()
            counts = census.result()
        log("written, checked", name, counts["offers"], j["origin_count"])
        with ThreadPoolExecutor(max_workers=8) as pool:
            files = dict(
                pool.map(send, sorted(f for f in out.rglob("*") if f.is_file()))
            )
        manifest = {
            "schema": "oph.seam-v5.sharp.v1",
            "job": job,
            "run": name,
            "law": LAW,
            "release": RELEASE,
            "level": spec["level"],
            "seed": spec["seed"],
            "shot": 0,
            "passes": 1,
            "scope": "One fixed-priority pass. Sharp primary records and terminal detector copies. Residual strict edges are counted.",
            "reference_manifest_sha256": spec["reference_manifest_sha256"],
            "owners": spec["owners"],
            "reporting_owners": s["reported_owners"],
            "primary_sha256": plan["sources"]["primary.cpp"],
            "catalogue_sha256": plan["sources"]["catalogue.cpp"],
            "bundle_sha256": os.environ.get("BUNDLE"),
            "instance_type": os.environ.get("BOX"),
            "journal": j,
            "summary": counts,
            "files": files,
        }
        write(out / "manifest.json", manifest)
        rel, stamp = send(out / "manifest.json")
        receipt["runs"][name] = {
            "manifest": rel,
            **stamp,
            "data_bytes": sum(v["bytes"] for v in files.values()),
            "files": len(files),
        }
        log("certified", name, stamp["sha256"], round(time.monotonic() - started, 3))
    write(OUT / "campaign.json", receipt)
    log("complete", send(OUT / "campaign.json"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--aws", action="store_true")
    parser.add_argument("--small", action="store_true")
    options = parser.parse_args()
    execute(options.small, options.aws)
