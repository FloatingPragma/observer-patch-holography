#!/bin/bash
set -Eeuo pipefail
umask 077
export AWS_REGION=@REGION@ AWS_DEFAULT_REGION=@REGION@ AWS_PAGER='' AWS_MAX_ATTEMPTS=2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 PYTHONUNBUFFERED=1
bundle=@BUNDLE@
bundle_sha=@SHA256@
publish=@PUBLISH_URI@
deadline=@DEADLINE@
root=/var/lib/oph-lepton-recoil
log=/var/log/oph-lepton-recoil.log

finish() {
    status=$?
    trap - EXIT
    set +e
    if [[ "$status" -ne 0 ]] && command -v aws >/dev/null; then
        printf '{"exit_code":%d,"finished_at_utc":"%s"}\n' "$status" "$(date -u +%FT%TZ)" > "$root/bootstrap-exit.json"
        timeout 15s aws s3 cp --only-show-errors "$root/bootstrap-exit.json" "$publish/bootstrap-exit.json" || true
        if [[ -s "$log" ]]; then
            timeout 15s aws s3 cp --only-show-errors "$log" "$publish/bootstrap.log" || true
        fi
    fi
    /usr/sbin/shutdown -h now
    exit "$status"
}

trap finish EXIT
remaining=$((deadline - $(date +%s)))
(( remaining > 150 ))
systemd-run --unit=oph-lepton-recoil-hard-stop --on-active="${remaining}s" \
    --timer-property=AccuracySec=1s /usr/sbin/shutdown -h now

install -d -m 0700 "$root" "$root/source" "$root/run"
touch "$log"
exec > >(tee -a "$log") 2>&1
printf 'Starting recoil bootstrap at %s\n' "$(date -u +%FT%TZ)"
timeout -k 5s 240s dnf -y install python3.12 python3.12-pip tar gzip
if ! command -v aws >/dev/null; then
    timeout -k 5s 90s dnf -y install awscli-2
fi
timeout -k 5s 60s aws s3 cp --only-show-errors "$bundle" "$root/source.tar.gz"
printf '%s  %s\n' "$bundle_sha" "$root/source.tar.gz" | sha256sum --check
tar -xzf "$root/source.tar.gz" -C "$root/source"
cd "$root/source"
pkg=model/experiments/lepton_recoil_aws
python3.12 -m venv "$root/venv"
timeout -k 5s 240s "$root/venv/bin/python" -m pip install \
    --disable-pip-version-check --only-binary=:all: -r "$pkg/requirements.txt"
"$root/venv/bin/python" -B "$pkg/run.py" \
    --deadline-unix "$deadline" --source-sha256 "$bundle_sha" \
    --publish-uri "$publish" --log "$log" --run-dir "$root/run"
