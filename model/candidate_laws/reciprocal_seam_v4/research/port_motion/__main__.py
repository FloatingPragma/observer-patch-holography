"""Reproduce the two receivers and the changed-law controls."""

import json

from . import controls, replay, switch


if __name__ == "__main__":
    results = replay.run()
    print(json.dumps(dict(records=results, switch=switch.sample(results["target"]),
                          direction=controls.direction(),
                          alternatives=controls.alternatives()), indent=2, allow_nan=False))
