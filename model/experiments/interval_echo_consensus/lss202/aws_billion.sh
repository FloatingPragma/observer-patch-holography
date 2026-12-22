#!/usr/bin/env bash
# Cloud-init sets LSS_RUN, LSS_BUNDLE, LSS_BUNDLE_SHA256 and LSS_BASE_REVISION.
set -Eeuo pipefail
export AWS_DEFAULT_REGION=us-east-1 AWS_PAGER='' AWS_MAX_ATTEMPTS=3
export PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=192

root=/var/tmp/interval-echo-billion
work=/mnt/interval-echo-billion
mkdir -p "$root/src" "$work"
exec > >(tee -a "$root/bootstrap.log") 2>&1

publish_progress() {
    local available message
    available=$(awk '/^MemAvailable:/ {print $2}' /proc/meminfo)
    message=$(mktemp "$root/progress.XXXXXX")
    printf '{"phase":"%s","utc":"%s","memory_available_kib":%s}\n' \
        "$(cat "$root/stage")" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$available" > "$message"
    timeout 20 aws s3 cp --only-show-errors "$message" "$LSS_RUN/progress.json" || true
    rm -f "$message"
}
stage() {
    printf '%s\n' "$1" > "$root/stage"
    publish_progress
}
heartbeat=
finish() {
    local result=$?
    trap - EXIT
    if [[ -n $heartbeat ]]; then
        kill "$heartbeat" 2>/dev/null || true
    fi
    if (( result != 0 )); then
        printf '{"status":"failed","exit_code":%s,"phase":"%s"}\n' "$result" "$(cat "$root/stage")" > "$root/failed.json"
        timeout 30 aws s3 cp --only-show-errors "$root/bootstrap.log" "$LSS_RUN/bootstrap.log" || true
        timeout 20 aws s3 cp --only-show-errors "$root/failed.json" "$LSS_RUN/failed.json" || true
    fi
    systemctl poweroff
}
printf 'bootstrap\n' > "$root/stage"
trap finish EXIT
systemd-run --unit=interval-echo-billion-deadline --on-active=4h /usr/sbin/poweroff
dnf install -y awscli-2 gcc-c++ openssl-devel python3.11 python3.11-pip xfsprogs
export AWS_CONFIG_FILE="$root/aws-config"
cat > "$AWS_CONFIG_FILE" <<'EOF'
[default]
region = us-east-1
s3 =
    preferred_transfer_client = crt
    multipart_chunksize = 64MB
    max_concurrent_requests = 32
EOF

stage "preparing"
(while sleep 90; do publish_progress; done) &
heartbeat=$!
device=$(lsblk -dn -o NAME,MODEL | awk '/Amazon EC2 NVMe Instance Storage/ && !seen {print "/dev/" $1; seen=1}')
if [[ -n "$device" ]]; then
    # Only provision a fresh, unmounted EC2 instance-store disk.
    [[ $(lsblk -nr -o TYPE "$device") == disk ]]
    [[ -z $(lsblk -nr -o MOUNTPOINT "$device") ]]
    [[ -z $(lsblk -nr -o FSTYPE "$device") ]]
    mkfs.xfs "$device"
    mount "$device" "$work"
fi
available=$(df -B1 --output=avail "$work" | tail -1)
(( available >= 100000000000 ))

base_bundle=s3://oph-lss202-484819296236-us-east-1/bootstrap/20261130-interval-echo-10m-1000sweep-e4d9a8/bundle.tar.gz
base_sha=aaa2e70a77d900c11c9004b6dec4ff819094b9497a471f20e005b447b531086f
aws s3 cp --only-show-errors "$base_bundle" "$root/base.tar.gz"
printf '%s  %s\n' "$base_sha" "$root/base.tar.gz" | sha256sum -c -
aws s3 cp --only-show-errors "$LSS_BUNDLE" "$root/extension.tar.gz"
printf '%s  %s\n' "$LSS_BUNDLE_SHA256" "$root/extension.tar.gz" | sha256sum -c -
tar -xzf "$root/base.tar.gz" -C "$root/src"
tar -xzf "$root/extension.tar.gz" -C "$root/src"
cd "$root/src"
python3.11 -m venv "$root/venv"
"$root/venv/bin/pip" install --disable-pip-version-check --only-binary=:all: numpy==2.3.5 scipy==1.16.3 boto3
python="$root/venv/bin/python"
package=model.experiments.interval_echo_consensus.lss202
carrier_source=s3://oph-lss202-484819296236-us-east-1/runs/20261130-48sweep-iqYe4d-linear/full.topology.npz
prior_source=s3://oph-lss202-484819296236-us-east-1/runs/20261130-interval-echo-10m-1000sweep-e4d9a8/full.records.npz

stage "certifying carrier"
aws s3 cp --only-show-errors "$carrier_source" "$work/previous.topology.npz"
"$python" -B -m "$package.extend_carrier" --protocol lss202_inputs/protocol.json \
    --previous "$work/previous.topology.npz" \
    --expected-previous 4efbbb2d98d9a9ca8859ab15fa52250dd628f36ac9b1296acfbd1c3d9a865162 \
    --radius 25821 --owners 1000124794 --workers 192 --output "$work/full.topology.npz" \
    | tee "$work/full.geometry.json"

stage "saving carrier"
aws s3 cp --only-show-errors --checksum-algorithm CRC64NVME "$work/full.topology.npz" "$LSS_RUN/full.topology.npz"
aws s3 cp --only-show-errors --checksum-algorithm CRC64NVME "$work/full.geometry.json" "$LSS_RUN/full.geometry.json"
topology_digest=$("$python" -c 'import json,sys; print(json.load(open(sys.argv[1]))["digest"])' "$work/full.geometry.json")

stage "replaying strict writes"
"$python" -B -m "$package" run "$work/full.topology.npz" "$work" \
    --radius 25820 --sweeps 1000 --expected-owners 1000047331 \
    --expected-topology "$topology_digest" --source-revision "$LSS_BASE_REVISION"

stage "checking the 10M overlap"
aws s3 cp --only-show-errors "$prior_source" "$work/prior.records.npz"
"$python" -B -m "$package.check_overlap" "$work/prior.records.npz" "$work/full.records.npz" \
    | tee "$work/overlap.json"

stage "publishing the private archive"
cd "$work"
artifacts=(full.records.npz full.topology.npz full.geometry.json full.run.json center.records.json overlap.json)
sha256sum "${artifacts[@]}" > archive.sha256
for name in full.records.npz full.run.json center.records.json overlap.json archive.sha256; do
    aws s3 cp --only-show-errors --checksum-algorithm CRC64NVME "$name" "$LSS_RUN/$name"
done
"$python" - "$LSS_RUN" "$base_bundle" "$base_sha" "$LSS_BUNDLE" "$LSS_BUNDLE_SHA256" "${artifacts[@]}" archive.sha256 <<'PY'
from pathlib import Path
from urllib.parse import urlsplit
import json
import sys

import boto3

run, bundle, digest, extension, extension_digest, *names = sys.argv[1:]
uri = urlsplit(run)
client = boto3.client("s3")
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
          "expected_settlement_round": 159, "last_reported_write_round": receipt["last_reported_write_round"],
          "source_bundle": {"uri": bundle, "sha256": digest},
          "execution_extension": {"uri": extension, "sha256": extension_digest}, "objects": objects}
Path("complete.json").write_text(json.dumps(result, indent=2) + "\n")
PY
aws s3 cp --only-show-errors --checksum-algorithm CRC64NVME complete.json "$LSS_RUN/complete.json"
stage "complete"
echo "Verified archive at $LSS_RUN"
