"""Reproduce the active-receiver comparison."""

import json

from . import controls, replay

if __name__ == "__main__":
    print(json.dumps(dict(**replay.run(), challenges=controls.run()), indent=2, allow_nan=False))
