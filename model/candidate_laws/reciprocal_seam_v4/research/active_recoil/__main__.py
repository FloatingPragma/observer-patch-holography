"""Reproduce the active-receiver comparison."""

import json

from . import replay

if __name__ == "__main__":
    print(json.dumps(replay.run(), indent=2, allow_nan=False))
