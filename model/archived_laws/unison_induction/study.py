"""Named deliveries, masked forecasts and independent kinetic readings."""

import numpy as np
from . import apparatus, remote, score
from .forecast import prob
from .records import receive, forecast, cut0, require
from .slot import CHARGE

CASES = [
    ("minus", "early", 1024),
    ("minus", "left", 1024),
    ("minus", "deep", 1024),
    ("minus", "loop", 768),
    ("plus", "early", 512),
    ("neutral", "early", 256),
    ("idle", "early", 512),
    ("erased", "early", 512),
]
REMOTE = [("minus", 3072), ("plus", 768), ("neutral", 512), ("erased", 768)]


def bookings(group):
    if group == "example":
        for flip in (False, True):
            yield 0, 2000545, "minus", apparatus.Relay("left", True, flip)
    elif group == "ordinary":
        for level, seeds in [(0, range(29010001, 29010013)), (1, range(29011001, 29011007))]:
            for seed in seeds:
                for arm in ("minus", "spindle", "loom"):
                    yield level, seed, arm, None
    elif group == "repeat":
        for seed in range(29200000, 29204096):
            yield 0, seed, "minus", apparatus.Setting("left")
    elif group.startswith("remote"):
        r = int(group[6:])
        arm, n = REMOTE[r]
        for k in range(n):
            seed = 29300000 + 4000 * r + k
            yield 0, seed, arm, apparatus.setting(seed)
    else:
        r = int(group)
        arm, route, n = CASES[r]
        for k in range(n):
            experiment = (
                apparatus.Setting("left", True) if route == "early" else apparatus.Setting(route)
            )
            yield 0, 29100000 + 2000 * r + k, arm, experiment


def measure(sample, arm, experiment):
    relay = isinstance(experiment, apparatus.Relay)
    receiver = 15 if relay else 6
    d = receive(sample, arm, (0, 6, 15) if relay else (0, 6))
    t = experiment.delay
    require(len(d["lab"]) == (6 if relay else t + 1), "wrong duration")
    require(d["lab"][0, 0, 4] == 1 and np.all(d["lab"][:, 4, 5] == experiment.earlier), "apparatus")
    require((d["codes"][t, [0, 6], 0] == 80).all(), "lost encounter")
    require(
        (d["hands"] > 0).sum() == 1 and d["hands"][t, receiver] == -d["hands"][t, 0] != 0,
        "lost deposit",
    )
    # Evaluate without handing the predictor a detector answer.
    y = int(d["hands"][t, receiver] > 0)
    if relay:
        q = CHARGE[arm]
        x = forecast(d, t, q)
        require(x["path"] == [0, 4, 0] and x["d"] == -1, "wrong relay")
        return dict(x=x, z=remote.measured(sample), work=remote.work(d, q), y=y, flip=experiment.flip)
    # Cache all three alternatives. The calibration sees no charge label.
    predictions = [forecast(d, t, q) for q in (-1, 0, 1)]
    require(abs(cut0(sample) - predictions[0]["source"]) < 1.0e-10, "local charge")
    route = "early" if experiment.earlier else experiment.run
    require(predictions[0]["d"] == dict(early=-1, left=-2, deep=-4, loop=-4)[route], "wrong exposure")
    require(predictions[0]["same"] == (route != "loop"), "wrong circulation")
    return dict(pred=predictions, y=y)


def summarize(groups):
    if "example" in groups:
        return [
            dict(flip=r["flip"], forecast=float(prob(r["x"], -1)), deposit=r["y"], electric=r["z"])
            for r in groups["example"]
        ]
    panels = [groups[str(i)] for i in range(len(CASES))]
    result = score.evaluate(panels, CASES)
    for name, panel in [("original", panels[1]), ("repeat", groups["repeat"])]:
        xs, y = score.values(panel, -1)
        result[name] = score.deposits(y, score.predict_all(xs, -1))
    result["remote"] = {
        arm: remote.summarize(groups[f"remote{i}"], arm, result["calibration"]["peak"])
        for i, (arm, _) in enumerate(REMOTE)
    }
    result["ordinary"] = groups["ordinary"]
    return result
