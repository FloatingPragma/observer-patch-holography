"""Re-extract the four compact inputs from the scientific commit and test isolated headline executables."""

import gzip
import hashlib
import io
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time

HERE = Path(__file__).resolve().parent
OPENWAVE = HERE.parents[1]
RER = HERE.parents[5]
MODEL = "model/candidate_laws/mamenas_visser"
SCIENCE = json.loads((HERE.parent / "SCIENCE.json").read_text())


def sha(data):
    return hashlib.sha256(data).hexdigest()


def run(folder, program, *args):
    started = time.monotonic()
    child = subprocess.run(
        [sys.executable, "-I", "-B", str(folder / program), *args],
        cwd=folder,
        capture_output=True,
        timeout=60,
        env={
            **os.environ,
            "OPENBLAS_NUM_THREADS": "1",
            "OMP_NUM_THREADS": "1",
            "VECLIB_MAXIMUM_THREADS": "1",
        },
    )
    return child, round(time.monotonic() - started, 3)


def agree(observed, reference):
    if isinstance(reference, dict):
        return observed.keys() == reference.keys() and all(
            agree(observed[k], v) for k, v in reference.items()
        )
    if isinstance(reference, list):
        return len(observed) == len(reference) and all(
            agree(x, y) for x, y in zip(observed, reference)
        )
    if isinstance(reference, float):
        return math.isclose(observed, reference, rel_tol=2e-8, abs_tol=1e-9)
    return observed == reference


def defeat_scientific_gate(folder, row, original):
    """Alter a scientifically possible input in the disposable copy. Keep the actual predicates."""
    data = json.loads(original)
    input_file = folder / "inputs.json"
    if row == 19:
        held = data["terminal_hit_miss"]["spectral"]
        held[-1] = held[-2]
        change = "Held terminal response made identical in both source mixtures."
        expected = "remote source transfer"
    elif row == 26:
        low, high = data["records"][0]["arms"]
        high["labels"] = low["labels"]
        change = "One held arm retains the ordinary material-label counts of its paired low arm."
        expected = "assert band[0] < float(v) < band[1]"
    elif row == 27:
        data["events"]["pair9_probe0"] = data["events"]["pair8_probe0"]
        change = "The two held source-only histories have identical time distributions."
        expected = "AssertionError"
    else:
        posterior = folder / "inputs-desi.txt.gz"
        lines = []
        for line in gzip.decompress(posterior.read_bytes()).decode().splitlines():
            if line.startswith("#"):
                lines.append(line)
                continue
            chain, weight, hubble, omega = line.split()
            lines.append(f"{chain} {weight} {0.97 * float(hubble):.12g} {omega}")
        posterior.write_bytes(
            gzip.compress(("\n".join(lines) + "\n").encode(), mtime=0)
        )
        change = "Every H0 sample is reduced by 3% with all chain labels, weights and dark-energy fractions retained."
        expected = "released weighted amplitude discrepancy"
    if row != 28:
        input_file.write_text(json.dumps(data) + "\n")
    if row in (26, 27):
        program = folder / "headline.py"
        old = sha(original)
        script = program.read_text()
        assert script.count(old) == 1
        program.write_text(script.replace(old, sha(input_file.read_bytes())))
    # The two programs with a hard-coded custody digest need the new digest in
    # this throw-away copy to reach the physical tests. All predicates remain intact.
    child, _ = run(folder, "headline.py")
    error = child.stderr.decode()
    assert (
        child.returncode
        and expected in error
        and "Input integrity check failed" not in error
    ), error
    return {
        "change": change,
        "exit": child.returncode,
        "observed_gate": expected,
        "disposable_custody_digest_updated": row in (26, 27),
    }


def check_packet(row, archive, fresh_directory):
    packet = OPENWAVE / f"row_{row}/submission"
    destination = archive / packet.relative_to(RER)
    destination.mkdir(parents=True)
    for item in packet.iterdir():
        if item.is_file():
            shutil.copyfile(item, destination / item.name)
    # Recreate compact inputs using only the frozen scientific tree, comparison
    # source, submitted extractor and installed Python dependencies.
    verification, _ = run(destination, "EXTRACT.py")
    if verification.returncode:
        raise ValueError(verification.stderr.decode() or verification.stdout.decode())
    # The headline runs in its own empty directory with only the bounded payload.
    self_contained = fresh_directory / f"row-{row}"
    self_contained.mkdir()
    for item in [
        packet / "headline.py",
        packet / "RECEIPT.json",
        *packet.glob("inputs*"),
    ]:
        shutil.copyfile(item, self_contained / item.name)
    first, took = run(self_contained, "headline.py")
    if first.returncode:
        raise ValueError(first.stderr.decode() or first.stdout.decode())
    second, _ = run(self_contained, "headline.py")
    if second.returncode or first.stdout != second.stdout:
        raise ValueError(f"Nonrepeatable headline on {row}")
    if row in (26, 27):
        receipt = json.loads((self_contained / "RECEIPT.json").read_bytes())
        assert agree(json.loads(first.stdout), receipt["results"])
    elif run(self_contained, "headline.py", "--require-full")[0].returncode != 2:
        raise ValueError(f"Full criterion unexpectedly passed on {row}")
    p = self_contained / "inputs.json"
    original = p.read_bytes()
    data = json.loads(original)
    if row == 19:
        data["cap"]["trials_per_bank"] += 1
    elif row == 26:
        data["records"][0]["arms"][0]["labels"][0] += 1
    elif row == 27:
        data["horizon"] = 95
    else:
        data["pixel"] = str(4 * float(data["pixel"]))
    p.write_text(json.dumps(data) + "\n")
    rejection, _ = run(self_contained, "headline.py")
    if not rejection.returncode:
        raise ValueError(f"Changed input passed unexpectedly on {row}")
    p.write_bytes(original)
    science_rejection = defeat_scientific_gate(self_contained, row, original)

    cell = (packet / "CELL.md").read_text()
    body = re.sub(r"\[[^\]]*\]\([^)]*\)", " ", cell)
    body = body.replace(chr(96), "").replace("*", "")
    words = [w for w in body.split() if re.search(r"[0-9A-Za-zα-ωΑ-Ω]", w)]
    assert len(words) <= 65
    return dict(
        verified_extraction_from_scientific_commit=True,
        clean_headline_exit=first.returncode,
        clean_seconds=took,
        repeat_stdout_identical=True,
        receipt_results_agree=True,
        stdout_sha256=sha(first.stdout),
        altered_input_exit=rejection.returncode,
        altered_measurement=science_rejection,
        cell_words=len(words),
        file_sha256={
            p.name: sha(p.read_bytes()) for p in sorted(packet.iterdir()) if p.is_file()
        },
    )


def main():
    refs = [
        "model/__init__.py",
        "model/candidate_laws/__init__.py",
        "model/executable_model",
        MODEL + "/candidate.py",
        MODEL + "/__init__.py",
        MODEL + "/openwave/gravity_geometry",
        "Lean/lean-toolchain",
        "code/cosmology/rar_deep_regime/data",
    ]
    with tempfile.TemporaryDirectory() as t:
        scratch = Path(t)
        odb = scratch / "git"
        subprocess.run(["git", "init", "--bare", "--quiet", str(odb)], check=True)
        source_objects = subprocess.check_output(
            ["git", "rev-parse", "--path-format=absolute", "--git-path", "objects"],
            cwd=RER,
            text=True,
        ).strip()
        env = {
            **os.environ,
            "GIT_ALTERNATE_OBJECT_DIRECTORIES": source_objects,
            "GIT_TERMINAL_PROMPT": "0",
        }
        git = ["git", "--git-dir", str(odb)]
        subprocess.run(
            [
                *git,
                "fetch",
                "--quiet",
                str(HERE.parent / "SCIENCE.bundle"),
                SCIENCE["local_ref"] + ":refs/heads/assessment",
            ],
            check=True,
            env=env,
        )
        archive = scratch / "research"
        archive.mkdir()
        packed = subprocess.check_output(
            [*git, "archive", SCIENCE["local_commit"], *refs], env=env
        )
        with tarfile.open(fileobj=io.BytesIO(packed)) as snapshot:
            snapshot.extractall(archive, filter="data")
        for source in archive.rglob("*"):
            if source.is_file():
                source.chmod(0o444)
        rows = {row: check_packet(row, archive, scratch) for row in (19, 26, 27, 28)}
    print(
        json.dumps(
            dict(
                scientific_source=SCIENCE["local_commit"],
                python=sys.version.split()[0],
                rows=rows,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
