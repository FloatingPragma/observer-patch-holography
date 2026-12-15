"""Reproduce the active-receiver comparison."""

import json

from . import compensation, controls, replay

if __name__ == "__main__":
    result = dict(**replay.run(), challenges=controls.run(), supply=compensation.run())
    print(json.dumps(result, indent=2, allow_nan=False))
