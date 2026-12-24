"""Compare numerical replays after the caller checks the committed receipt bytes."""

import hashlib
import json
import math
from pathlib import Path
from typing import Any


def first_difference(expected: Any, actual: Any, path: str = "$", *,
                     rel_tol: float = 1e-10, fields: frozenset[str] | None = None) -> str | None:
    """Locate the first mismatch in JSON values. Only finite floats may round.

    A field list restricts rounding to the named outputs, including their arrays.
    No absolute floor is safe here. Some accelerations are of order 1e-11.
    """
    def compare(a, b, location, field):
        if type(a) is not type(b):
            return f"{location}: type {type(a).__name__} vs {type(b).__name__}"
        if isinstance(a, dict):
            if a.keys() != b.keys():
                return f"{location}: different keys {sorted(a.keys() ^ b.keys())}"
            for key in a:
                diff = compare(a[key], b[key], f"{location}.{key}", key)
                if diff:
                    return diff
            return None
        if isinstance(a, list):
            if len(a) != len(b):
                return f"{location}: length {len(a)} vs {len(b)}"
            for i, (x, y) in enumerate(zip(a, b)):
                diff = compare(x, y, f"{location}[{i}]", field)
                if diff:
                    return diff
            return None
        if isinstance(a, float):
            tolerance = rel_tol if fields is None or field in fields else 0.0
            if math.isfinite(a) and math.isfinite(b) and math.isclose(a, b, rel_tol=tolerance, abs_tol=0.0):
                return None
        elif a == b:
            return None
        return f"{location}: {a!r} vs {b!r}"

    return compare(expected, actual, path, None)


def pinned_json(path: Path, digest: str):
    """Check the reference bytes before comparing any computed values."""
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"Changed reference receipt: {path}")
    return json.loads(data)


def check_replay(expected, result, *, rel_tol=1e-10):
    """Compare JSON values after encoding the producer's NumPy scalars."""
    actual = json.loads(json.dumps(result, allow_nan=False))
    difference = first_difference(expected, actual, rel_tol=rel_tol)
    if difference:
        raise AssertionError(difference)
