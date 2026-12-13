#!/bin/bash
# Substitute JOB, BOX, BUNDLE and BUCKET in the four assignments before launch.
set -euo pipefail
umask 077
export JOB="@JOB@" BOX="@BOX@" BUNDLE="@BUNDLE@" BUCKET="@BUCKET@"
export AWS_DEFAULT_REGION=us-east-1 AWS_PAGER="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONUNBUFFERED=1
base="s3://$BUCKET/runs/$JOB"
input="s3://$BUCKET/runs/20261213-v4-r13952-01/input"
log=/var/tmp/slice202.log
exec > >(tee -a "$log") 2>&1
heartbeat=
finish() {
    rc=$?
    trap - EXIT
    if [[ -n "$heartbeat" ]]; then kill "$heartbeat" || true; fi
    echo "$rc" >/var/tmp/slice202.exit
    timeout 20 aws s3 cp --only-show-errors "$log" "$base/control/worker.log" || true
    timeout 15 aws s3 cp --only-show-errors /var/tmp/slice202.exit "$base/control/exit" || true
    /usr/sbin/poweroff
}
trap finish EXIT
systemd-run --unit=v4-deadline --on-boot=57min --timer-property=AccuracySec=1s /usr/sbin/poweroff
(
    while true; do
        timeout 15 aws s3 cp --only-show-errors "$log" "$base/control/worker.log" || true
        sleep 30
    done
) &
heartbeat=$!
dnf install -y -q python3.11 python3.11-pip gcc-c++ openssl-devel xfsprogs tar gzip
# Only a brand-new, unformatted local instance-store disk qualifies.
dev=$(lsblk -dn -o NAME,MODEL | awk '/Amazon EC2 NVMe Instance Storage/ && !seen++ {print "/dev/" $1}')
test -b "$dev"
test -z "$(lsblk -no FSTYPE "$dev")"
test "$(lsblk -no TYPE "$dev")" = disk
test -z "$(wipefs --noheadings "$dev")"
mkfs.xfs -q "$dev"
mkdir -p /mnt/v4
mount "$dev" /mnt/v4
cd /mnt/v4
mkdir tmp input
export TMPDIR=/mnt/v4/tmp
python3.11 -m venv venv
source venv/bin/activate
pip install -q --disable-pip-version-check --only-binary=:all: numpy==2.3.5 scipy sympy mpmath boto3 networkx
pip freeze
fetch() {
    aws s3 cp --only-show-errors "$input/$1" "$1"
    printf '%s  %s\n' "$2" "$1" | sha256sum -c -
}
fetch source.tar.gz da4982cfe9485d63983e6e926a7558e11b7dfb38f9fe19973c9951d4938ea832
fetch spheres.tar.gz "$BUNDLE"
fetch level8-ports.u8.gz 322bfb28582efc55d3a0d9f8e38add48099c635db8daec80d9a1c8351da00dde
fetch level10-ports.u8.gz 6b9b8a9db9b0f460f871350c537f2f94d58e965ce1b693145f74fceff81cd1c0
fetch level13-ports.u8.gz 63002c34dc836f10410600b1a7b10c6c3b581ce2aef384afdd0c5f77a258cbb2
tar -xzf source.tar.gz
tar -xzf spheres.tar.gz
cd rer
python -B -u -m model.candidate_laws.reciprocal_seam_v4.openwave.slice202.spheres
