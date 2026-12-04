"""Verify rim receipts with absolute roundoff only on declared measurement fields."""

import json
from math import isfinite

from tools.strict_json import load, loads


def verify_receipt(path, replay, measured_fields, abs_tol):
    """Compare the complete JSON trees. [] denotes a list element in a field path."""
    saved = load(path)
    # Apply the same JSON encoding as the CLI (tuple paths and integer observer keys).
    actual = loads(json.dumps(replay, allow_nan=False))

    def compare(expected, received, field):
        if type(expected) is type(received):
            if isinstance(expected, dict) and expected.keys() == received.keys():
                for key in expected:
                    compare(expected[key], received[key], f"{field}.{key}" if field else key)
                return
            if isinstance(expected, list) and len(expected) == len(received):
                for left, right in zip(expected, received, strict=True):
                    compare(left, right, f"{field}[]")
                return
            if isinstance(expected, float):
                tolerance = abs_tol if field in measured_fields else 0
                if isfinite(expected) and abs(expected - received) <= tolerance:
                    return
            elif not isinstance(expected, (dict, list)) and expected == received:
                return
        raise ValueError(f"{path.name} differs at {field or 'root'}")

    compare(saved, actual, "")
