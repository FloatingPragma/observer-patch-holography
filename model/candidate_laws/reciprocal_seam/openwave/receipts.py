"""Compare recomputed observer records against their typed, compact JSON receipts."""

import json
from pathlib import Path
from typing import Any

from tools.strict_json import load


def matches(path: Path, expected: Any) -> bool:
    """Compare a receipt to a computed JSON value, including scalar types."""
    # Python equates False with 0 and integer counts with floats. Serialize
    # both values to distinguish these while allowing layout and key order.
    return (json.dumps(load(path), sort_keys=True, allow_nan=False)
            == json.dumps(expected, sort_keys=True, allow_nan=False))
