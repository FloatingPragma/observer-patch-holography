"""Reproduce the two receivers and the changed-law controls."""

import json

from . import controls, replay


if __name__ == "__main__":
    print(json.dumps(dict(records=replay.run(), direction=controls.direction(),
                          alternatives=controls.alternatives()), indent=2, allow_nan=False))
