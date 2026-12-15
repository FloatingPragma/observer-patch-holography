"""Emit binary records and forecasts for both receiver families."""

import json

from . import arrival, bearings, ground, parking, replay, turns

if __name__ == "__main__":
    result = dict(**replay.run(), parking=parking.run(), arrival=arrival.run(),
                  ground=ground.run(), bearings=bearings.run(),
                  rotations=[turns.census(q) for q in (-3, 3)])
    print(json.dumps(result, allow_nan=False, indent=2))
