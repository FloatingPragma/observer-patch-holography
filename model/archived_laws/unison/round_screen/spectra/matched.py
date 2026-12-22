"""Recheck L3 motion with geometry-dependent reference levels. See MATCHED.md."""
import argparse
import json
from pathlib import Path

import numpy as np

from . import packet
from .. import geometry, receive

# Three full windows are available even on the shortest enrollment.
BANDS = 3
STOP = BANDS * packet.WIDTH


def classes(chart):
    """Group positions by the unordered angular distances to fivefold centres."""
    five = np.bincount(chart.edges.ravel()) == 5
    if five.sum() != 12:
        raise ValueError("requires twelve fivefold corners")
    signature = np.sort(chart.xyz @ chart.xyz[five].T, axis=1)
    labels = np.unique(signature.round(9), axis=0, return_inverse=True)[1].ravel()
    near = five.copy()
    near[chart.edges[five[chart.edges].any(axis=1)].ravel()] = True
    return labels, near


def moments(frames, labels):
    """Population mean and spread within a geometry class over all rows."""
    if frames.ndim != 2 or frames.shape[1] != len(labels) or not np.isfinite(frames).all():
        raise ValueError("expected finite maps on the same sphere")
    rows = [frames[:, labels == c] for c in range(int(labels.max()) + 1)]
    return np.array([[v.mean(), v.std()] for v in rows])


def reference(scores, labels, held_seed):
    """Calibrate only from three other histories, giving each equal weight."""
    other = [x for seed, x in scores.items() if seed != held_seed]
    if len(other) != 3 or held_seed not in scores or min(map(len, other)) < STOP:
        raise ValueError("need three separate histories with 96 active frames")
    return np.stack([
        moments(np.concatenate([x[i:i + packet.WIDTH] for x in other]), labels)
        for i in range(0, STOP, packet.WIDTH)
    ])


def correct(frame, labels, calibration=None):
    """Correct by other enrollments or by the whole current frame."""
    if calibration is None:
        stats = np.stack([moments(x[None], labels) for x in frame])
    else:
        stats = calibration[np.minimum(np.arange(len(frame)) // packet.WIDTH, BANDS - 1)]
    mean, sd = stats[:, labels, 0], stats[:, labels, 1]
    if np.any(sd <= 0):
        raise ValueError("unresolved calibration spread")
    return (frame - mean) / sd


def _summarize(records):
    def avg(values):
        return float(np.mean(values))
    return dict(
        windows=len(records), fixed_near=sum(w["stationary_near_fivefold"] for w in records),
        slowest=sum(w["speed_fraction"] == min(packet.SPEEDS) for w in records),
        gates={k: sum(w["gates"][k] for w in records) for k in records[0]["gates"]},
        passed=sum(w["passed"] for w in records),
        means=dict(training=avg([w["training"] for w in records]),
                   motion=avg([w["held_mean"] for w in records]),
                   shuffle=avg([w["shuffled_mean"] for w in records]),
                   **{k: avg([w["controls"][k] for w in records])
                      for k in records[0]["controls"]}),
        wins={k: sum(w["held_mean"] > w["controls"][k] for w in records)
              for k in records[0]["controls"]},
    )


def audit(root):
    scores, trials = {}, []
    faces = None
    for seed in packet.SEEDS:
        log, tape, receipts = receive.both(seed, folder=Path(root) / f"L3-{seed}")
        if log["level"] != 3 or (0 in log["final_loads"] and 2 in log["final_loads"]):
            raise ValueError("requires complete L3 settlements")
        if faces is None:
            faces = log["faces"]
            chart = geometry.chart(faces)
            labels, near = classes(chart)
            bank = packet.paths(chart)
        if log["faces"] != faces:
            raise ValueError("incompatible incidence")
        scores[seed] = packet.score(chart, tape)
        trials.append(dict(seed=seed, receipts=receipts, active=log["passes"],
                           remainder=log["passes"] % packet.WIDTH))
    if len({t["receipts"]["first"]["active_sha256"] for t in trials}) != 4:
        raise ValueError("expected four different active histories")
    variants = ("original", "external", "concurrent")
    for t in trials:
        values = scores[t["seed"]]
        calibration = reference(scores, labels, t["seed"])
        t["external_calibration"] = calibration.tolist()
        for key, data in zip(variants, (values, correct(values, labels, calibration),
                                        correct(values, labels)), strict=True):
            windows = []
            for i in range(0, len(values) - packet.WIDTH + 1, packet.WIDTH):
                w = packet.forecast(data[i:i + packet.WIDTH], bank)
                w["stationary_near_fivefold"] = bool(near[w["stationary_corner"]])
                windows.append(dict(opening=i + 1, **w))
            t[key] = windows
    summary = {}
    for key in variants:
        rows = [r for trial in trials for r in trial[key]]
        summary[key] = dict(all=_summarize(rows),
                            through_96=_summarize([r for r in rows if r["opening"] <= STOP]),
                            after_96=_summarize([r for r in rows if r["opening"] > STOP]))
    return dict(level=3, class_sizes=np.bincount(labels).tolist(), near_count=int(near.sum()),
                summary=summary, trials=trials)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    result = audit(parser.parse_args().root)
    Path(__file__).with_suffix(".json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(result["class_sizes"])
    for name, row in result["summary"].items():
        print(name, row)
