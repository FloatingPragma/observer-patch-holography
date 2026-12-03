#!/bin/bash
# User data for the no-ingress, eight-hour electric-seam campaign worker.
set -euo pipefail
umask 077
export AWS_DEFAULT_REGION=us-east-1 AWS_PAGER="" OPENBLAS_NUM_THREADS=1 PYTHONUNBUFFERED=1
export RS_RELEASE=20261203-electric-seams-v1
export RS_WORK=/mnt/reciprocal-seam-electric
export RS_CONTROL_DIR=/var/tmp/reciprocal-seam-electric
export RS_STAGE=s3://oph-lss202-484819296236-us-east-1/runs/$RS_RELEASE
mkdir -p "$RS_CONTROL_DIR" "$RS_WORK"
cd "$RS_CONTROL_DIR"
exec > >(tee -a "$RS_CONTROL_DIR/bootstrap.log") 2>&1
systemd-run --unit=oph-electric-deadline --on-active=8h /usr/sbin/poweroff
phase() { printf '%s\n' "$1" > "$RS_CONTROL_DIR/phase"; }
phase "installing worker runtime"
heartbeat=
finish() {
  rc=$?
  trap - EXIT
  if [[ -n "$heartbeat" ]]; then kill "$heartbeat" || true; fi
  python3 - "$rc" "$RS_CONTROL_DIR" <<'PY'
from pathlib import Path
import json, sys, time
p = Path(sys.argv[2])
(p / "exit.json").write_text(json.dumps({"exit_code":int(sys.argv[1]),"phase":(p/"phase").read_text().strip(),"utc":time.strftime("%FT%TZ",time.gmtime())})+"\n")
PY
  timeout 60 aws s3 cp --only-show-errors "$RS_CONTROL_DIR/exit.json" "$RS_STAGE/control/exit.json" || true
  timeout 60 aws s3 cp --only-show-errors "$RS_CONTROL_DIR/bootstrap.log" "$RS_STAGE/control/bootstrap.log" || true
  /usr/sbin/poweroff
}
trap finish EXIT
(
  while true; do
    python3 - "$RS_CONTROL_DIR" > "$RS_CONTROL_DIR/progress.json" <<'PY'
import json, time,sys
from pathlib import Path
p=Path(sys.argv[1]); print(json.dumps({"phase":(p/"phase").read_text().strip(),"utc":time.strftime("%FT%TZ",time.gmtime())}))
PY
    timeout 30 aws s3 cp --only-show-errors "$RS_CONTROL_DIR/progress.json" "$RS_STAGE/control/progress.json" || true
    timeout 30 aws s3 cp --only-show-errors "$RS_CONTROL_DIR/bootstrap.log" "$RS_STAGE/control/bootstrap.log" || true
    sleep 45
  done
) &
heartbeat=$!
dnf install -y gcc-c++ openssl-devel python3.11 python3.11-pip xfsprogs tar gzip
device=$(lsblk -dn -o NAME,MODEL | awk '/Amazon EC2 NVMe Instance Storage/ && !seen++ {print "/dev/" $1}')
test -b "$device"
if ! blkid "$device"; then mkfs.xfs -q "$device"; fi
mount "$device" "$RS_WORK"
python3.11 -m venv "$RS_CONTROL_DIR/venv"
export PATH="$RS_CONTROL_DIR/venv/bin:$PATH"
pip install --disable-pip-version-check --only-binary=:all: numpy==2.3.5 scipy sympy mpmath boto3==1.44.16
mkdir -p "$RS_WORK/legacy" "$RS_WORK/inputs"
base=s3://oph-lss202-484819296236-us-east-1/runs
old=1a1dff8e14912ac309ad110c8812b526c3322924157a37ba76b1e8053f2e302a
aws s3 cp --only-show-errors "$base/20261201-versioned-v3/worker/$old.tar.gz" "$RS_WORK/legacy.tar.gz"
printf '%s  %s\n' "$old" "$RS_WORK/legacy.tar.gz" | sha256sum -c -
tar -xzf "$RS_WORK/legacy.tar.gz" -C "$RS_WORK/legacy" deps
cp "$RS_WORK/legacy/deps/cloud/geometry/topology-protocol.json" "$RS_WORK/inputs/"
phase "authenticating native sphere geometry"
aws s3 cp --only-show-errors "$base/mamenas-visser-formation-20261129/L13.gates" "$RS_WORK/inputs/L13.gates"
printf '%s  %s\n' fc9303d5488b34aea2faf88ecaf02db0797c3b40474e468b4cccb4b1bf1f8e07 "$RS_WORK/inputs/L13.gates" | sha256sum -c -
python "$RS_WORK/legacy/deps/cloud/geometry/geometry_driver.py" --work "$RS_WORK" --only full --level 13
phase "authenticating both native Level 202 geometries"
aws s3 cp --only-show-errors "$base/20261130-interval-echo-10m-1000sweep-e4d9a8/full.topology.npz" "$RS_WORK/inputs/L202.npz"
printf '%s  %s\n' f0e754d1f4c3df90ae2750b4a8e5779cf1e02cfe42a2edabe2ab71186b458e39 "$RS_WORK/inputs/L202.npz" | sha256sum -c -
for radius in 2582 3000; do
  python "$RS_WORK/legacy/deps/cloud/geometry/geometry_driver.py" --work "$RS_WORK" --only slice --core-radius "$radius" --halo 96
  mv "$RS_WORK/l202" "$RS_WORK/l202-r$radius"
done
# The operator writes each content digest to private IAM-protected storage only
# after that exact bundle passes independent native checks. A failed run can
# be retried on the same worker and the same immutable geometry.
for attempt in 1 2 3 4; do
  phase "awaiting independently audited scientific bundle $attempt"
  gate="$RS_CONTROL_DIR/approved-$attempt.sha256"
  while ! aws s3 cp --only-show-errors "$RS_STAGE/control/approved-$attempt.sha256" "$gate" 2>/dev/null; do sleep 30; done
  hash=$(cat "$gate")
  [[ "$hash" =~ ^[0-9a-f]{64}$ ]]
  aws s3 cp --only-show-errors "$RS_STAGE/worker/$hash.tar.gz" "$RS_CONTROL_DIR/source.tar.gz"
  printf '%s  %s\n' "$hash" "$RS_CONTROL_DIR/source.tar.gz" | sha256sum -c -
  source_dir="$RS_WORK/science-$attempt"
  mkdir -p "$source_dir"
  tar -xzf "$RS_CONTROL_DIR/source.tar.gz" -C "$source_dir"
  export RS_BUNDLE_SHA256="$hash"
  if (cd "$source_dir/rer" && python -B -m model.candidate_laws.reciprocal_seam.cloud.electric_campaign); then
    phase "all ten regenerated archives staged and verified"
    exit 0
  else
    phase "scientific bundle $attempt failed"
    aws s3 cp --only-show-errors "$RS_CONTROL_DIR/bootstrap.log" "$RS_STAGE/control/attempt-$attempt.log"
  fi
done
exit 1
