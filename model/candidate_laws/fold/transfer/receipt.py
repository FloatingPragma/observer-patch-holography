"""Write new Fold counts once. Existing measurements must replay exactly."""

import json
import re


def render(data):
    """Keep each integer row on one line so signed counts can be compared."""
    text = json.dumps(data, indent=2)
    result = re.sub(
        r"\[\s*-?\d+(?:,\s*-?\d+)*\s*\]",
        lambda m: json.dumps(json.loads(m.group())),
        text,
    )
    if json.loads(result) != data:
        raise ValueError("Lossy count format")
    return result + "\n"


def verify(path, data):
    if path.exists():
        if json.loads(path.read_text()) != data:
            raise ValueError(f"Replay differs from {path}")
        return
    with path.open("x", encoding="utf-8", newline="\n") as f:
        f.write(render(data))
