"""Reproduce the off-axis Unison Arc launches with the Large Defect Collider."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess

import numpy as np

from ... import receive
from ..verify import digest

KERNEL = "1510d6f5e11f963990f80451bf813f30eab4ccac"
OBSERVERS = (0, 15, 1279)
LENGTH = 128
# Opening, corner, impulse. The two controls have no external drive.
PLAN = {
    62031: (7, 93, 262144),
    62032: (11, 205, -262144),
    62033: (3, 308, 262144),
    62034: (17, 419, -262144),
    62035: (5, 511, -262144),
    62036: (13, 603, 262144),
    62037: None,
    62038: None,
}


def acquire(ldc, root):
    """Write all Collider files in a fresh directory, including incomplete trials."""
    def check(*args):
        return subprocess.check_output(["git", "-C", str(ldc), *args], text=True).strip()

    if check("rev-parse", "HEAD") != KERNEL or check("status", "--porcelain"):
        raise ValueError("use a clean checkout of the registered Collider revision")
    root.mkdir(parents=True, exist_ok=False)
    cli = ["node", str(ldc/"tools"/"arc.mjs")]
    subprocess.run(["node", str(ldc/"tools"/"verify-arc.mjs"), "--rer", "."], check=True)
    for seed, pulse in PLAN.items():
        out = str(root/str(seed))
        arg = "none" if pulse is None else ",".join(map(str, pulse))
        subprocess.run(cli+["run", "3", str(seed), "--pulse", arg, "--out", out], check=True)
        subprocess.run(cli+["verify", out], check=True)


def extract(root):
    """Keep local rates apart from the drive reports used for scoring."""
    histories, traces = [], {}
    for seed, pulse in PLAN.items():
        folder = root/str(seed)
        pair = json.loads((folder/"receipts.json").read_bytes())
        receipts, local = [], []
        for who in OBSERVERS:
            log, tape, report = receive.load(seed, who, folder=folder)
            if (log["level"] != 3 or {0, 2}.issubset(log["final_loads"])
                    or report["active_sha256"] != pair["first"]["active_sha256"]):
                raise ValueError("unsettled sphere or different active records")
            receipts.append(report)
            local.append(tape["rate"][:LENGTH, log["faces"][who], 1])
        if receipts[0] != pair["first"] or receipts[-1] != pair["last"]:
            raise ValueError("Collider and Python deliveries differ")
        drive = tape["rate"][:, :, 3]
        emitted = [(int(t+1), int(i), float(drive[t, i])) for t, i in zip(*drive.nonzero())]
        expected = [pulse] if pulse and pulse[0] <= len(drive) else []
        if emitted != expected:
            raise ValueError("recorded launch differs from booking")
        trace = np.ascontiguousarray(local, dtype="<f8")
        traces[str(seed)] = trace
        files = {f: digest(folder/f) for f in ("home.json", "pass.npz", "versions.npz", "receipts.json")}
        histories.append(dict(seed=seed, writes=len(drive), drive=emitted,
                              traces=sha256(trace.tobytes()).hexdigest(), files=files, receipts=receipts))
    return dict(law="Unison Arc", collider=KERNEL, observers=OBSERVERS, histories=histories), traces


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--collider", type=Path)
    args = parser.parse_args()
    if args.collider:
        acquire(args.collider, args.folder)
    report, samples = extract(args.folder)
    (args.folder/"beacons.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n",
                                           encoding="utf-8")
    np.savez_compressed(args.folder/"beacons.npz", **samples)
