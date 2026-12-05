"""Writer of the result files of this folder: release name, seed, digests of the inputs, compact JSON.

It holds no part of the law and no reader. Every script of the folder imports it for its header and its output.
"""
import hashlib
import json
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
RELEASE = "20261203-electric-seams-v1"
SEED = 2026120113                      # seed of the registered Level 1 run of the release

LAW = "model/candidate_laws/reciprocal_seam/electric.py"
STRICT_WRITE = "model/experiments/joined_seam/replay.py"
CARRIER = "model/executable_model/carrier.py"
ARCHIVE = "model/candidate_laws/reciprocal_seam/runs/level1-seed2026120113.npz"
MANIFEST = "model/candidate_laws/reciprocal_seam/runs/manifest.json"
NATIVE_INPUTS = "model/candidate_laws/reciprocal_seam/engine.py"


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def header(inputs, seed=None):
    """Release name, seed of the registered run that the script reads (None when it reads no run) and the
    SHA-256 of every input file, keyed by its path from the repository root."""
    return {"release": RELEASE, "seed": seed, "inputs_sha256": {path: digest(ROOT / path) for path in inputs}}


def compact(value, depth=0):
    """JSON with one key per line. A list without objects stays on one line; a long list of rows is wrapped."""
    pad, close = " " * (depth + 1), " " * depth
    if isinstance(value, dict) and value:
        body = ",\n".join(f"{pad}{json.dumps(str(key))}: {compact(item, depth + 1)}" for key, item in value.items())
        return "{\n" + body + "\n" + close + "}"
    if isinstance(value, list) and any(isinstance(item, dict) for item in value):
        return "[\n" + ",\n".join(pad + compact(item, depth + 1) for item in value) + "\n" + close + "]"
    text = json.dumps(value)
    if isinstance(value, list) and len(text) > 120 and all(isinstance(item, list) for item in value):
        lines, line = [], ""
        for item in map(json.dumps, value):
            if line and len(line) + len(item) > 116:
                lines.append(line)
                line = ""
            line += (", " if line else "") + item
        return "[\n" + ",\n".join(pad + part for part in lines + [line]) + "\n" + close + "]"
    return text


def write(name, result):
    """Write the result file beside the scripts and return its text."""
    text = compact(result) + "\n"
    (HERE / name).write_text(text)
    return text
