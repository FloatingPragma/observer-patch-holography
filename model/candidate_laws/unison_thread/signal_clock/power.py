"""Separate paired sensitivity and ideal single-shot discrimination limits."""

import json
import numpy as np
from scipy.special import ndtr

from . import detect, read, return_packet


def report():
    training, _ = detect.packet.load()
    training.update(return_packet.load()[0])
    out = detect.read()
    result = {}
    for k, t in [("b15", 16), ("b109", 110), ("reply", 174)]:
        p = "b" if k == "reply" else "a"
        stats = read.scores(training["base"], training[k]) if k == "reply" else out[k]
        src = read.TEST if k == "reply" else detect.TEST
        stop = stats["before_contacts"]["last"]
        train = [detect.features(training[n], p)[t:stop] for n in ("base", k)]
        y = []
        for i in (0, 1):
            with np.load(src / (k + f"-{i}.npz")) as a:
                y.append(detect.features(a, p if k == "reply" else "")[: stop - t])
        d = train[1] - train[0]
        paired = float(np.sum((y[1] - y[0]) * d) / np.sqrt(6 * np.sum(d * d)))
        np.testing.assert_allclose(
            paired, np.diff(stats["before_contacts"]["scores"])[0], rtol=1e-12
        )
        result[k] = dict(
            last=stop,
            paired=paired,
            ideal_correct={
                str(r["last"]): float(ndtr(r["distance"] / np.sqrt(12)))
                for r in stats.values()
            },
        )
    return result


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
