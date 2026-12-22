"""Repeat each producer's compact scientific checks and feed a counterexample in an isolated copy."""

import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time
import numpy as np

HERE = Path(__file__).resolve().parent
OW = HERE.parents[2]
CASES = {
    19: ("row19_overlap", "headline.py"),
    26: ("row26_stationarity", "replay.py"),
    27: ("row27_metric", "verify.py"),
    28: ("row28_level", "check.py"),
}


def run(path):
    start = time.monotonic()
    p = subprocess.run(
        [sys.executable, "-I", "-B", path],
        cwd=path.parent,
        capture_output=True,
        timeout=60,
        env={**os.environ, "OPENBLAS_NUM_THREADS": "1"},
    )
    return p, round(time.monotonic() - start, 3)


def alter(row, folder, root):
    if row == 19:
        file = folder / "polarization-records.json"
        s = json.loads(file.read_bytes())
        for lab in s["labs"]:
            low, high = lab["arms"]
            high["panels"]["32"]["native"] = low["panels"]["32"]["native"]
            lab["contrasts"]["32"]["native"]["tagged"][0] = 0.0
        note = "The held high mixture gives the same complete late native tag bank as the low mixture."
    elif row == 26:
        file = folder / "full-clock.json"
        s = json.loads(file.read_bytes())
        for p in s["panels"]:
            if p["name"] == "unscaled_volume" and p["t"] > 0:
                p["belt"] = 0.5
        note = "Both positive volume-matched arms use the unadjusted belt population."
    elif row == 27:
        path = folder / "native-times.npz"
        with np.load(path) as f:
            s = {key: f[key] for key in f.files}
        for direction in (0, 1):
            s[f"b1_d{direction}_c9_s1"] = s[f"b1_d{direction}_c9_s0"].copy()
        np.savez_compressed(path, **s)
        # Replace the corresponding digests in the scratch receipt to exercise
        # the scientific decoder rather than stop at correct custody detection.
        card = folder / "radar.json"
        metadata = json.loads(card.read_bytes())
        for direction in (0, 1):
            name = f"b1_d{direction}_c9_s1"
            metadata["raw_sha256"][name] = hashlib.sha256(s[name].tobytes()).hexdigest()
        card.write_text(json.dumps(metadata) + "\n")
        # Update observed counts, while retaining the scientific admissibility
        # predicates and their integer candidate pulse/background models.
        witness = folder / "witnesses.json"
        hold = json.loads(witness.read_bytes())
        for direction, label in enumerate(("forward", "return")):
            units = np.concatenate([s[f"b{b}_d{direction}_c9_s1"] for b in (0, 1)])
            bins = np.searchsorted(hold["deadlines"], units)
            new = np.bincount(6 * bins[:, 0] + bins[:, 1], minlength=36).tolist()
            hold["results"][label]["sources"]["high"]["observed_counts"][1] = new
        witness.write_text(json.dumps(hold) + "\n")
        return "Every high-collar held launch has the complete sham timing history in both directions."
    else:
        path = root / "row_28/submission/inputs-desi.txt.gz"
        lines = []
        for line in gzip.decompress(path.read_bytes()).decode().splitlines():
            if line.startswith("#"):
                lines.append(line)
                continue
            chain, w, h, om = line.split()
            lines.append(f"{chain} {w} {float(h) * 1.04:.13g} {om}")
        path.write_bytes(gzip.compress(("\n".join(lines) + "\n").encode(), mtime=0))
        sky = folder / "sky.json"
        receipt = json.loads(sky.read_bytes())
        mean = receipt["posterior_mean"] * 1.04**2
        dispersion = receipt["posterior_sd"] * 1.04**2
        for field, point in [
            ("whole_offset_posterior_sd", receipt["whole_screen"]),
            ("at_mean_loss_offset_posterior_sd", receipt["amplitude_at_mean_loss"]),
        ]:
            receipt[field] = (point - mean) / dispersion
        sky.write_text(json.dumps(receipt) + "\n")
        return "All released H0 readings move up four percent, with chain labels, sample weights and vacuum fractions retained."
    file.write_text(json.dumps(s) + "\n")
    if row == 26:
        card = folder / "RECEIPT.json"
        metadata = json.loads(card.read_bytes())
        metadata["study_files"][file.name] = hashlib.sha256(
            file.read_bytes()
        ).hexdigest()
        card.write_text(json.dumps(metadata) + "\n")
    return note


def main():
    reports = {}
    with tempfile.TemporaryDirectory() as home:
        root = Path(home) / "openwave"
        (root / "row_28/submission").mkdir(parents=True)
        for src in (OW / "row_28/submission").glob("inputs*"):
            shutil.copy2(src, root / "row_28/submission" / src.name)
        for row, (dirname, name) in CASES.items():
            folder = root / "gravity_geometry" / dirname / "full_credit"
            src = OW / "gravity_geometry" / dirname / "full_credit"
            shutil.copytree(
                src,
                folder,
                ignore=shutil.ignore_patterns(
                    "__pycache__", ".ruff_cache", ".DS_Store"
                ),
            )
            one, sec = run(folder / name)
            two, _ = run(folder / name)
            if one.returncode or one.stdout != two.stdout or two.returncode:
                raise RuntimeError(one.stderr.decode() or two.stderr.decode())
            condition = alter(row, folder, root)
            bad, _ = run(folder / name)
            assert bad.returncode, (
                f"Altered scientific experiment unexpectedly passed for {row}"
            )
            # Digest checks alone cannot demonstrate the scientific discriminator.
            msg = bad.stderr.decode()
            assert (
                "sha256" not in msg.lower()
                and "hash mismatch" not in msg.lower()
                and "frozen study file" not in msg.lower()
            ), msg
            reports[row] = dict(
                command=f"python -I -B {name}",
                seconds=sec,
                clean_exit=one.returncode,
                repeat_stdout_sha256=hashlib.sha256(one.stdout).hexdigest(),
                alteration=condition,
                perturbation_exit=bad.returncode,
                scientific_gate="\n".join(
                    line
                    for line in msg.splitlines()[-3:]
                    if not line.lstrip().startswith("File ")
                ),
            )
    print(json.dumps(reports, indent=2))


if __name__ == "__main__":
    main()
