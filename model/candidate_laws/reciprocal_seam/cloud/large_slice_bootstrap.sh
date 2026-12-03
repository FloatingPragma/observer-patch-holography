#!/bin/bash
# Dedicated, time-limited calibration and larger certified Level 202 preparation.
set -euo pipefail
umask 077
export AWS_DEFAULT_REGION=us-east-1 AWS_PAGER="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONUNBUFFERED=1
export RS_RELEASE=20261203-electric-seams-v1
export RS_WORK=/mnt/reciprocal-seam-electric
export RS_CONTROL_DIR=/var/tmp/reciprocal-seam-electric
export RS_STAGE=s3://oph-lss202-484819296236-us-east-1/runs/$RS_RELEASE
mkdir -p "$RS_CONTROL_DIR" "$RS_WORK"
cd "$RS_CONTROL_DIR"
exec > >(tee -a "$RS_CONTROL_DIR/bootstrap.log") 2>&1
systemd-run --unit=oph-slice-deadline --on-active=2h /usr/sbin/poweroff
printf 'Preparing supplemental worker\n' > phase
heartbeat=
finish() {
  rc=$?
  trap - EXIT
  if [[ -n "$heartbeat" ]]; then kill "$heartbeat" || true; fi
  echo "$rc" > "$RS_CONTROL_DIR/exit-code"
  timeout 40 aws s3 cp --only-show-errors "$RS_CONTROL_DIR/exit-code" "$RS_STAGE/supplement-control/exit-code" || true
  timeout 40 aws s3 cp --only-show-errors "$RS_CONTROL_DIR/bootstrap.log" "$RS_STAGE/supplement-control/bootstrap.log" || true
  /usr/sbin/poweroff
}
trap finish EXIT
(
  while true; do
    timeout 25 aws s3 cp --only-show-errors "$RS_CONTROL_DIR/phase" "$RS_STAGE/supplement-control/phase" || true
    timeout 25 aws s3 cp --only-show-errors "$RS_CONTROL_DIR/bootstrap.log" "$RS_STAGE/supplement-control/bootstrap.log" || true
    sleep 40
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
mkdir -p "$RS_WORK/legacy" "$RS_WORK/inputs" "$RS_WORK/science"
old=1a1dff8e14912ac309ad110c8812b526c3322924157a37ba76b1e8053f2e302a
aws s3 cp --only-show-errors s3://oph-lss202-484819296236-us-east-1/runs/20261201-versioned-v3/worker/$old.tar.gz "$RS_WORK/legacy.tar.gz"
printf '%s  %s\n' "$old" "$RS_WORK/legacy.tar.gz" | sha256sum -c -
tar -xzf "$RS_WORK/legacy.tar.gz" -C "$RS_WORK/legacy" deps
cp "$RS_WORK/legacy/deps/cloud/geometry/topology-protocol.json" "$RS_WORK/inputs/"
base=0bf835b4da614d18fee0afa4b4d38f1b255b45d5b815c90350a168feada4bf62
aws s3 cp --only-show-errors "$RS_STAGE/worker/$base.tar.gz" "$RS_CONTROL_DIR/base.tar.gz"
printf '%s  %s\n' "$base" "$RS_CONTROL_DIR/base.tar.gz" | sha256sum -c -
tar -xzf "$RS_CONTROL_DIR/base.tar.gz" -C "$RS_WORK/science"
for attempt in 1 2 3; do
  printf 'Waiting for supplemental campaign source %s\n' "$attempt" > phase
  while ! aws s3 cp --only-show-errors "$RS_STAGE/supplement-control/approved-$attempt.sha256" "$RS_CONTROL_DIR/approved.sha256" 2>/dev/null; do sleep 15; done
  hash=$(cat "$RS_CONTROL_DIR/approved.sha256")
  [[ "$hash" =~ ^[0-9a-f]{64}$ ]]
  aws s3 cp --only-show-errors "$RS_STAGE/worker/$hash.tar.gz" "$RS_CONTROL_DIR/source.tar.gz"
  printf '%s  %s\n' "$hash" "$RS_CONTROL_DIR/source.tar.gz" | sha256sum -c -
  tar -xzf "$RS_CONTROL_DIR/source.tar.gz" -C "$RS_WORK/science"
  export RS_BUNDLE_SHA256="$hash"
  if (cd "$RS_WORK/science/rer" && python -B -m model.candidate_laws.reciprocal_seam.cloud.large_slice_campaign); then
    printf 'Supplementary run complete and checksummed\n' > phase
    exit 0
  fi
  aws s3 cp --only-show-errors "$RS_CONTROL_DIR/bootstrap.log" "$RS_STAGE/supplement-control/attempt-$attempt.log"
done
exit 1
