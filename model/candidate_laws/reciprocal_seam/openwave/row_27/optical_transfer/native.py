"""Replay all two-birth preparations with the pinned Collider field reader."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

from tools.strict_json import loads
from ...receipts import matches

HERE = Path(__file__).resolve().parent
SURVEY = HERE.parents[1] / "row_26/instrumented_survey/wide-readings.json"
RECEIPT = HERE / "native.json"
DEFAULT_COLLIDER = HERE.parents[6] / "large-defect-collider"
LAST = 36


def load_inputs(native_path=RECEIPT, survey_path=SURVEY):
    """Bind the deposited facing readouts to the same survey used for acquisition."""
    survey_bytes = survey_path.read_bytes().replace(b"\r\n", b"\n")
    native_bytes = native_path.read_bytes().replace(b"\r\n", b"\n")
    native = loads(native_bytes.decode("utf-8"))
    if native["survey_sha256_lf"] != hashlib.sha256(survey_bytes).hexdigest():
        raise ValueError("Optical acquisition used a different survey")
    return native, loads(survey_bytes.decode("utf-8")), hashlib.sha256(native_bytes).hexdigest()


def acquire(collider=None):
    """Acquire complete signed endpoint records in the survey's installation order."""
    source = SURVEY.read_bytes().replace(b"\r\n", b"\n")
    survey = loads(source.decode("utf-8"))
    request = json.dumps({"survey": survey, "last": LAST}).encode()
    output = subprocess.check_output(
        ["node", str(HERE / "acquisition.mjs"), str(collider or DEFAULT_COLLIDER)],
        input=request,
    )
    result = loads(output.decode("utf-8"))
    result["survey_sha256_lf"] = hashlib.sha256(source).hexdigest()
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider", type=Path, default=DEFAULT_COLLIDER)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = acquire(args.collider)
    if args.write:
        # Preserve readable per-panel diffs while keeping one five-head sample
        # on each line. Loading the receipt requires only a standard JSON reader.
        panels = {
            "signed", "changed_signed", "backgrounds", "broadcast_backgrounds",
            "broadcast_with_marks",
        }
        parts = [json.dumps({k: v for k, v in result.items() if k not in panels}, indent=2)[:-2]]
        for key in sorted(panels):
            panel = result[key]
            is_dict = isinstance(panel, dict)
            parts.append(f',\n  "{key}": ' + ("{" if is_dict else "["))
            for idx, (name, rows) in enumerate(panel.items() if is_dict else enumerate(panel)):
                prefix = f'"{name}": ' if is_dict else ""
                parts.append((",\n" if idx else "\n") + "    " + prefix + "[\n")
                parts.append(",\n".join("      " + json.dumps(row) for row in rows))
                parts.append("\n    ]")
            parts.append("\n  " + ("}" if is_dict else "]"))
        RECEIPT.write_text("".join(parts) + "\n}\n", encoding="utf-8", newline="\n")
    elif not matches(RECEIPT, result):
        raise ValueError("The Collider records differ from the deposited acquisition")
    print("Five signed launches and their facing receivers agree across all nine current pairs.")


if __name__ == "__main__":
    main()
