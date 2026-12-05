"""Writer of the result files of this folder: release name, seed, digests of the inputs, compact JSON.

It holds no part of the law and no reader. Every Python script of the folder imports it for its header and its
output.
"""
import hashlib
import json
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
RELEASE = "20261203-electric-seams-v1"
WIDTH = 118


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def header(inputs, seed=None, local=()):
    """Release name, seed of the registered run that the script reads (None: no run is read and no random number
    of the law is drawn) and the SHA-256 of every input file: files of the repository keyed by their path from the
    RER root, files of this folder (`local`) by their name."""
    out = {"release": RELEASE, "seed": seed,
           "inputs_sha256": {str(path): digest(ROOT / path) for path in inputs}}
    for name in local:
        out["inputs_sha256"][name] = digest(HERE / name)
    return out


def compact(value, depth=0, lead=0):
    """JSON text. A value whose one-line form fits the line stays on one line. A longer object gets one key per
    line, and a longer list one item per line or, where its items are short, as many items per line as fit."""
    text = json.dumps(value)
    if not isinstance(value, (dict, list)) or depth + lead + len(text) <= WIDTH:
        return text
    pad, close = " " * (depth + 1), " " * depth
    if isinstance(value, dict):
        rows = []
        for key, item in value.items():
            name = json.dumps(str(key)) + ": "
            rows.append(pad + name + compact(item, depth + 1, len(name)))
        return "{\n" + ",\n".join(rows) + "\n" + close + "}"
    items = [compact(item, depth + 1) for item in value]
    if any("\n" in item for item in items):
        return "[\n" + ",\n".join(pad + item for item in items) + "\n" + close + "]"
    lines, line = [], ""
    for item in items:
        if line and depth + 1 + len(line) + 2 + len(item) > WIDTH:
            lines.append(line)
            line = ""
        line += (", " if line else "") + item
    return "[\n" + ",\n".join(pad + part for part in lines + [line]) + "\n" + close + "]"


def write(name, result):
    """Write the result file beside the scripts and return its text."""
    text = compact(result) + "\n"
    assert json.loads(text) == json.loads(json.dumps(result))
    (HERE / name).write_text(text)
    return text
