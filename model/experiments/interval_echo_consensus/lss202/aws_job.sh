#!/usr/bin/env bash
# Cloud-init sets LSS_RUN, LSS_BUNDLE, LSS_BUNDLE_SHA256 and LSS_BASE_REVISION.
set -Eeuo pipefail
export AWS_DEFAULT_REGION=us-east-1 AWS_PAGER='' AWS_MAX_ATTEMPTS=3
export PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=192

root=/var/tmp/interval-echo-lss202
mkdir -p "$root/src" "$root/records"
exec > >(tee -a "$root/bootstrap.log") 2>&1
finish() {
    status=$?
    trap - EXIT
    if (( status != 0 )); then
        printf '{"status":"failed","exit_code":%s}\n' "$status" > "$root/failed.json"
        timeout 45 aws s3 cp --only-show-errors "$root/bootstrap.log" "$LSS_RUN/bootstrap.log" || true
        timeout 20 aws s3 cp --only-show-errors "$root/failed.json" "$LSS_RUN/failed.json" || true
    fi
    systemctl poweroff
}
trap finish EXIT
systemd-run --unit=interval-echo-lss202-deadline --on-active=40m /usr/sbin/poweroff

dnf install -y awscli-2 gcc-c++ openssl-devel python3.11 python3.11-pip
aws s3 cp --only-show-errors "$LSS_BUNDLE" "$root/bundle.tar.gz"
printf '%s  %s\n' "$LSS_BUNDLE_SHA256" "$root/bundle.tar.gz" | sha256sum -c -
tar -xzf "$root/bundle.tar.gz" -C "$root/src"
cd "$root/src"
python3.11 -m venv "$root/venv"
"$root/venv/bin/pip" install --disable-pip-version-check --only-binary=:all: numpy==2.3.5 scipy==1.16.3 boto3
python="$root/venv/bin/python"
reference=s3://oph-lss202-484819296236-us-east-1/runs/20261130-c091c67393-visser-10m-1000sweep
work="$root/records"
aws s3 cp --only-show-errors "$reference/full.topology.npz" "$work/full.topology.npz"
printf '%s  %s\n' f0e754d1f4c3df90ae2750b4a8e5779cf1e02cfe42a2edabe2ab71186b458e39 "$work/full.topology.npz" | sha256sum -c -

"$python" -B -m model.experiments.interval_echo_consensus.lss202 run \
    "$work/full.topology.npz" "$work" --radius 2582 --sweeps 1000 --expected-owners 10003960 \
    --expected-topology dfab41270907b65ccefe1db8819e8b532913a6ce5924d395bef95fcaeb7c6097 \
    --source-revision "$LSS_BASE_REVISION"

cd "$work"
sha256sum full.records.npz full.topology.npz full.run.json center.records.json > archive.sha256
for name in full.records.npz full.topology.npz full.run.json center.records.json archive.sha256; do
    aws s3 cp --only-show-errors --checksum-algorithm CRC64NVME "$name" "$LSS_RUN/$name"
done

"$python" - "$LSS_RUN" "$LSS_BUNDLE" "$LSS_BUNDLE_SHA256" <<'PY'
from pathlib import Path
from urllib.parse import urlsplit
import json
import sys

import boto3

run, bundle, digest = sys.argv[1:]
uri = urlsplit(run)
client = boto3.client("s3")
names = ("full.records.npz", "full.topology.npz", "full.run.json", "center.records.json", "archive.sha256")
objects = {}
for name in names:
    head = client.head_object(Bucket=uri.netloc, Key=uri.path[1:] + "/" + name, ChecksumMode="ENABLED")
    if head["ContentLength"] != Path(name).stat().st_size or not head.get("ChecksumCRC64NVME"):
        raise ValueError(f"S3 verification failed for {name}")
    objects[name] = {"bytes": head["ContentLength"], "crc64nvme": head["ChecksumCRC64NVME"],
                     "checksum_type": head.get("ChecksumType"), "etag": head["ETag"]}
receipt = json.loads(Path("full.run.json").read_text())
result = {"status": "complete", "schema": receipt["schema"], "law": receipt["law"],
          "artifact": "full.records.npz", "core_owners": receipt["core_owners"], "sweeps": receipt["sweeps"],
          "source_bundle": {"uri": bundle, "sha256": digest}, "objects": objects}
Path("complete.json").write_text(json.dumps(result, indent=2) + "\n")
PY
aws s3 cp --only-show-errors --checksum-algorithm CRC64NVME complete.json "$LSS_RUN/complete.json"
echo "Verified archive at $LSS_RUN"
