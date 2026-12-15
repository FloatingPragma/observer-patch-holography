"""Reproduce the two receivers and the changed-law controls."""

import json

from . import controls, handover, handover_plan, replay, switch


if __name__ == "__main__":
    results = replay.run()
    print(json.dumps(dict(records=results, switch=switch.sample(results["target"]),
                          forecast=handover_plan.predict_delivery(), transfer=handover.run(),
                          direction=controls.direction(),
                          alternatives=controls.alternatives()), indent=2, allow_nan=False))
