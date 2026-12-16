#!/bin/bash
# Single v5 batch. Only an empty, newly attached instance-store device on this
# disposable worker is eligible. There is no login key or inbound listener.
set -euo pipefail
umask 077
export JOB='@JOB@' BOX='@BOX@' BUCKET='@BUCKET@' BUNDLE='@BUNDLE@'
export AWS_DEFAULT_REGION=us-east-1 AWS_PAGER="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONUNBUFFERED=1
base="s3://$BUCKET/runs/$JOB"
log=/var/tmp/recorded-seam.log
exec > >(tee -a "$log") 2>&1
beat=
finish(){
    rc=$?
    trap - EXIT
    if [ -n "$beat" ]; then kill "$beat" || true; fi
    echo "$rc" >/var/tmp/v5.exit
    timeout 30 aws s3 cp --only-show-errors "$log" "$base/control/worker.log" || true
    timeout 15 aws s3 cp --only-show-errors /var/tmp/v5.exit "$base/control/exit" || true
    /usr/sbin/poweroff
}
trap finish EXIT
systemd-run --unit=v5-deadline --on-boot=90min --timer-property=AccuracySec=1s /usr/sbin/poweroff
(
while true; do
    timeout 15 aws s3 cp --only-show-errors "$log" "$base/control/worker.log" || true
    sleep 20
done
) &
beat=$!
dnf install -y -q python3.11 python3.11-pip gcc-c++ openssl-devel xfsprogs tar gzip
dev=$(lsblk -dn -o NAME,MODEL | awk '/Amazon EC2 NVMe Instance Storage/ && !seen++ {print "/dev/" $1}')
test -b "$dev"
test -z "$(lsblk -no FSTYPE "$dev")"
test "$(lsblk -no TYPE "$dev")" = disk
test -z "$(wipefs --noheadings "$dev")"
mkfs.xfs -q "$dev"
mkdir -p /mnt/recorded
mount "$dev" /mnt/recorded
cd /mnt/recorded
mkdir tmp worker
export TMPDIR=$PWD/tmp
python3.11 -m venv runtime
source runtime/bin/activate
pip install -q --disable-pip-version-check --only-binary=:all: numpy==2.3.5 boto3==1.44.13
pip freeze
aws s3 cp --only-show-errors "$base/input/worker.tar.gz" worker.tar.gz
printf '%s  %s\n' "$BUNDLE" worker.tar.gz | sha256sum -c -
tar -xzf worker.tar.gz -C worker
python -B -u worker/worker.py --aws
