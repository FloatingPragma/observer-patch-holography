"""Emit binary records and forecasts for both receiver families."""

import json

from . import replay

if __name__ == "__main__":
    print(json.dumps(replay.run(), allow_nan=False, indent=2))
