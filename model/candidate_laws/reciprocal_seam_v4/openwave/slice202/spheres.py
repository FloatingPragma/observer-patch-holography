"""Repeat complete registered primary runs, exact electric shots and selected journals."""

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

import numpy as np

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS
from model.candidate_laws.reciprocal_seam.level202_observer import FIELDS, write_pack

HERE = Path(__file__).resolve().parent
RER = HERE.parents[4]
BASE = RER / "model/candidate_laws/reciprocal_seam"
ARCHIVE = RER.parent
sys.path.insert(0, str(ARCHIVE / "deps/cloud/geometry"))
from registered_geometry import neighbors


def digest(path):
    with path.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def main():
    import boto3
    from model.candidate_laws.reciprocal_seam.cloud.electric_storage import BUCKET, upload

    if not __debug__:
        raise RuntimeError("Requires assertions")
    started = time.monotonic()
    work = ARCHIVE / "complete"
    work.mkdir()
    client = boto3.client("s3", region_name="us-east-1")
    job = os.environ["JOB"]
    expected = json.loads((ARCHIVE / "reference.json").read_bytes())
    topo = json.loads((ARCHIVE / "deps/cloud/geometry/topology-protocol.json").read_bytes())
    root = np.array(topo["root_neighbor"], dtype=np.int32), np.array(topo["root_reciprocal_slot"], dtype=np.uint8)
    table = work / "table"
    with gzip.open(BASE / "coupled/tables.bin.gz", "rb") as f, table.open("wb") as g:
        shutil.copyfileobj(f, g)
    charges = work / "charges"
    charges.write_bytes(bytes(q & 255 for q in CHARGE_THIRDS))
    cc = ["c++", "-O3", "-std=c++17", "-pthread", "-mcpu=native", "-I", BASE]
    for name, src, flags in [
        ("tiles", HERE / "sphere.cpp", []),
        ("journal", BASE / "level202_observer.cpp", []),
        ("flux", BASE / "coupled/electric_run.cpp", ["-lcrypto"]),
    ]:
        subprocess.run([*cc, src, "-o", work / name, *flags], check=True)

    def log(*parts):
        print(round(time.monotonic() - started, 2), *parts, flush=True)

    def send(path):
        name = path.relative_to(work).as_posix()
        info = upload(client, BUCKET, f"runs/{job}/results/{name}", path)
        log("stored", name)
        return name, info

    for level in [8, 10, 13]:
        spec = expected[str(level)]
        b, c = spec["base"], spec["central"]
        n = 20 * 4**level
        assert n == b["owners"] and b["seed"] == 2026120113
        assert digest(BASE / "coupled/coupled_run.cpp") == b["kernel_sha256"]
        assert digest(BASE / "coupled/boundary_closure.hpp") == b["boundary_header_sha256"]
        assert digest(table) == b["table_sha256"]
        out = work / f"level{level}"
        mat = out / "material"
        mat.mkdir(parents=True)
        tile = 4**min(10, level - 1)
        began = time.monotonic()
        log(level, "geometry")
        g = np.memmap(mat / "neighbors.u32", mode="w+", dtype="<u4", shape=(n, 3))
        r = np.memmap(mat / "reverse.u8", mode="w+", dtype="u1", shape=(n, 3))

        def block(i):
            g[i:i+tile], r[i:i+tile] = neighbors(root, level, i, i+tile)

        with ThreadPoolExecutor(max_workers=24) as pool:
            list(pool.map(block, range(0, n, tile)))
        g.flush()
        r.flush()
        del g, r
        with gzip.open(ARCHIVE / f"level{level}-ports.u8.gz", "rb") as f, (mat / "ports.u8").open("wb") as dst:
            shutil.copyfileobj(f, dst)
        with ThreadPoolExecutor(max_workers=3) as pool:
            names = list(b["geometry_sha256"])
            assert dict(zip(names, pool.map(digest, [mat / k for k in names]), strict=True)) == b["geometry_sha256"]
        log(level, "primary")
        start = time.monotonic()
        subprocess.run([work / "tiles", mat, table, str(n), str(tile), "96", "96"], check=True)
        elapsed = time.monotonic() - start
        log(level, "electric and journal")

        def electric():
            result = subprocess.check_output([work / "flux", mat, str(n), "implicit", "2026120113", "0", charges, mat / "electric.i8"])
            assert digest(mat / "electric.i8") == b["electric_sha256"]
            log(level, "electric matched")
            return json.loads(result)

        def selected():
            stats = json.loads(subprocess.check_output([work / "journal", mat, str(n), "0", out, "--complete"]))
            raw = out / "origins.bin"
            assert digest(raw) == c["raw_origin_rows_sha256"]
            assert stats["origin_count"] == c["origin_count"]
            assert stats["last_exact_version"] + 1 == c["seal_version"]
            assert stats["first_halo_version"] is None
            log(level, "all raw origins matched")
            trace = out / "route.txt"
            (out / "route.txt.gz").write_bytes(gzip.compress(trace.read_bytes(), mtime=0))
            path = out / f"level{level}-observer0-journal.npz"
            write_pack(path, np.memmap(raw, mode="r", dtype=FIELDS))
            log(level, "journal packed and decoded")
            return stats

        with ThreadPoolExecutor(max_workers=8) as pool:
            a = pool.submit(selected)
            e = pool.submit(electric)
            assert digest(mat / "rows.u8") == b["rows_sha256"]
            log(level, "all primary rows matched")
            handles = [pool.submit(send, mat / name) for name in [*names, "rows.u8"]]
            counts = e.result()
            handles.append(pool.submit(send, mat / "electric.i8"))
            stats = a.result()
            handles.extend(pool.submit(send, out / name) for name in [f"level{level}-observer0-journal.npz", "route.txt.gz"])
            files = dict(f.result() for f in handles)
        assert stats["complete_graph_census"] == c["complete_graph_census"]
        result = dict(
            schema="reciprocal-seam-v4.sphere.v1", job=job, level=level,
            primary="shared v3 and v4", reference_manifest_sha256=spec["manifest_sha256"],
            release=b["release"], seed=b["seed"], shot=0, owners=n, tile=tile,
            rings=96, primary_seconds=elapsed, total_seconds=time.monotonic()-began,
            kernel_sha256=b["kernel_sha256"], worker_sha256=os.environ["BUNDLE"],
            raw_origin_rows_sha256=c["raw_origin_rows_sha256"], seal_version=c["seal_version"],
            observer=0, journal=stats, electric=counts, files=files,
        )
        marker = out / "manifest.json"
        marker.write_text(json.dumps(result, indent=2) + "\n")
        send(marker)
    log("DONE")


if __name__ == "__main__":
    main()
