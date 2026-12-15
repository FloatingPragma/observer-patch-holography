"""Replay all junction and terminal records."""

import json

from . import experiment

if __name__ == "__main__":
    print(json.dumps(experiment.run(), indent=2, allow_nan=False))
