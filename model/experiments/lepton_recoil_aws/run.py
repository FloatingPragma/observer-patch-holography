"""Run staged experiment commands within an absolute EC2 deadline."""

import argparse
import base64
from contextlib import suppress
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import re
import signal
import subprocess
import sys
import tarfile
import time
from urllib.parse import urlparse


UPLOAD_RESERVE_SECONDS = 150
CHECKPOINT_SECONDS = 120
PHASE_GRACE_SECONDS = 20
AWS_CALL_TIMEOUT_SECONDS = 25


def timestamp():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def write_json(path, data):
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
    temporary.replace(path)


def aws_json(*arguments):
    response = subprocess.check_output(
        ["aws", "--no-cli-pager", "--output", "json", "s3api", *arguments],
        timeout=AWS_CALL_TIMEOUT_SECONDS,
    )
    return json.loads(response)


def put_verified(uri, path):
    with path.open("rb") as body:
        digest = hashlib.file_digest(body, "sha256").digest()
        byte_count = os.fstat(body.fileno()).st_size
    checksum = base64.b64encode(digest).decode("ascii")
    location = urlparse(uri)
    destination = ("--bucket", location.netloc, "--key", location.path.lstrip("/"))
    aws_json("put-object", *destination, "--body", str(path), "--checksum-sha256", checksum)
    check = aws_json("head-object", *destination, "--checksum-mode", "ENABLED")
    if check.get("ChecksumSHA256") != checksum or check["ContentLength"] != byte_count:
        raise ValueError(f"S3 verification failed for {uri}")
    return {"s3_uri": uri, "sha256": digest.hex(), "bytes": byte_count}


def make_records(archive_path, run_dir, log):
    with tarfile.open(archive_path, "w:gz") as archive:
        for path in sorted((run_dir / "records").rglob("*.json")):
            if path.is_symlink() or not path.is_file():
                continue
            try:
                with path.open("rb") as record:
                    member = tarfile.TarInfo(path.relative_to(run_dir).as_posix())
                    member.size = os.fstat(record.fileno()).st_size
                    archive.addfile(member, record)
            except FileNotFoundError:
                continue
        for path in (Path("plan.json"), Path("source.json"), run_dir / "status.json"):
            archive.add(path, path.name)
        if log is not None:
            archive.add(log, "bootstrap.log")


def checkpoint(run_dir, uri, receipt, *, archive):
    status_path = run_dir / "status.json"
    try:
        if archive:
            for phase in receipt["phases"]:
                progress = run_dir / "records" / phase["name"] / "progress.json"
                with suppress(FileNotFoundError, json.JSONDecodeError):
                    phase["progress"] = json.loads(progress.read_text())
            checkpoint_path = run_dir / "checkpoint.tar.gz"
            make_records(checkpoint_path, run_dir, None)
            receipt["checkpoint"] = put_verified(f"{uri}/checkpoint.tar.gz", checkpoint_path)
        write_json(status_path, receipt)
        put_verified(f"{uri}/status.json", status_path)
    except (OSError, ValueError, subprocess.SubprocessError, tarfile.TarError) as error:
        print(f"Checkpoint publication failed: {error}", file=sys.stderr)
    return receipt


def stop_phase(process):
    if process.poll() is not None:
        return process.returncode
    try:
        with suppress(ProcessLookupError):
            os.killpg(process.pid, signal.SIGTERM)
        return process.wait(timeout=5)
    except subprocess.TimeoutExpired:
        pass
    finally:
        with suppress(ProcessLookupError):
            os.killpg(process.pid, signal.SIGKILL)
    return process.wait()


def execute(args):
    plan = json.loads(Path("plan.json").read_text())
    commands = plan["commands"]
    names = [command["name"] for command in commands]
    if not names or len(set(names)) != len(names):
        raise ValueError("Expected at least one distinct experiment name")
    if any(not re.fullmatch(r"[a-z][a-z0-9_]*", name) for name in names):
        raise ValueError("Expected experiment names with lowercase letters, digits and underscores")

    run_dir = args.run_dir.resolve()
    records_dir = run_dir / "records"
    records_dir.mkdir()
    workers = len(os.sched_getaffinity(0))
    requirements = Path(__file__).with_name("requirements.txt").read_text().splitlines()
    receipt = {
        "started_at_utc": timestamp(),
        "status": "running",
        "source_sha256": args.source_sha256,
        "hard_deadline_unix": args.deadline_unix,
        "workers_available": workers,
        "python": platform.python_version(),
        "architecture": platform.machine(),
        "python_packages": {
            package: importlib.metadata.version(package)
            for package in (requirement.split("==")[0] for requirement in requirements)
        },
        "phases": [],
    }
    for command in commands:
        name = command["name"]
        available = int(args.deadline_unix - time.time()) - UPLOAD_RESERVE_SECONDS
        seconds = min(available, int(command["timeout_seconds"]))
        phase = {"name": name, "allowed_seconds": max(0, seconds)}
        receipt["phases"].append(phase)
        if seconds <= PHASE_GRACE_SECONDS:
            phase["status"] = "skipped_deadline"
            continue
        output_dir = records_dir / name
        output_dir.mkdir()
        substitutions = {
            "output": str(output_dir),
            "workers": workers,
            "seconds": seconds - PHASE_GRACE_SECONDS,
        }
        argv = [sys.executable, "-B", "-m", command["module"]]
        argv.extend(arg.format_map(substitutions) for arg in command["args"])
        phase.update({"status": "running", "argv": argv, "started_at_utc": timestamp()})
        checkpoint(run_dir, args.publish_uri, receipt, archive=False)
        cutoff = min(
            time.monotonic() + seconds,
            time.monotonic() + args.deadline_unix - time.time() - UPLOAD_RESERVE_SECONDS,
        )
        print(f"Starting {name} with {seconds} seconds on {workers} CPUs")
        process = subprocess.Popen(argv, start_new_session=True)
        try:
            while True:
                remaining = cutoff - time.monotonic()
                if remaining <= 0:
                    phase["status"] = "timeout"
                    break
                try:
                    code = process.wait(timeout=min(remaining, CHECKPOINT_SECONDS))
                    phase["status"] = "finished" if code == 0 else "failed"
                    break
                except subprocess.TimeoutExpired:
                    if cutoff - time.monotonic() > 4 * AWS_CALL_TIMEOUT_SECONDS:
                        checkpoint(run_dir, args.publish_uri, receipt, archive=True)
        finally:
            phase["exit_code"] = stop_phase(process)
            phase["finished_at_utc"] = timestamp()

    receipt["finished_at_utc"] = timestamp()
    successful = all(phase["status"] == "finished" for phase in receipt["phases"])
    receipt["status"] = "finished" if successful else "partial"
    write_json(run_dir / "status.json", receipt)
    result_path = run_dir / "records.tar.gz"
    make_records(result_path, run_dir, args.log)
    receipt["records"] = put_verified(f"{args.publish_uri}/records.tar.gz", result_path)
    complete_path = run_dir / "complete.json"
    write_json(complete_path, receipt)
    put_verified(f"{args.publish_uri}/complete.json", complete_path)
    return int(not successful)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--deadline-unix", required=True, type=int)
    parser.add_argument("--publish-uri", required=True)
    parser.add_argument("--source-sha256", required=True)
    parser.add_argument("--run-dir", required=True, type=Path)
    parser.add_argument("--log", type=Path)
    return execute(parser.parse_args())


if __name__ == "__main__":
    raise SystemExit(main())
