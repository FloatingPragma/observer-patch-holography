"""Conditional predictions for the split after 39 matching contacts."""

import json
import numpy as np
from scipy.special import ndtr
from .. import records, response
from . import loops
from .prepare import HERE
from .read import ROOT


def compare():
    name = "L2-117093"
    setting = json.loads((HERE / "settings.json").read_bytes())[name]
    data = json.loads((ROOT / "manifest.json").read_bytes())["cases"]
    out = {}
    for label in ("a", "b", "sham"):
        key = "shuttle/" + name + "/" + label
        info, tape, hands, _ = records.receive(ROOT, key, data[key])
        suffix = "b" if label == "b" else "a"
        chart, d, masked, u, paths = loops.hide(info, tape, setting)
        # E after write 13, before closing noise on 13 or the opening on 14.
        prefix = masked[:14].copy()
        prefix[-1] = 0
        _, E = loops.predict(chart, d, prefix, u, paths[int(suffix == "b")])
        start, _, f, mesh = response.observed(info, tape)
        peers = [55, 134, 61]
        index = {tuple(pair): i for i, pair in enumerate(mesh.pair.tolist())}
        edges = [index[53, p] for p in peers]
        assert start[13, 53] == 2 and np.all(start[13, peers] == 1)
        close = tape["close"][12, edges]
        forecast = E[-1, edges]
        assert len(E) == 13 - u
        score = close - 0.5
        order = response.schedules(info, tape, mesh, start)[1][13:14]
        mu = response.forecast(
            mesh.pair, response.layers(mesh.pair, order, mesh.n), start[13:14]
        )[0]
        h = tape["lo"][13, edges] - tape["hi"][13, edges]
        out[label] = dict(
            peers=peers,
            score=score.tolist(),
            order=tape["lab"][13, 53].tolist(),
            pre_noise=forecast.tolist(),
            chance_134_before_61=float(ndtr((forecast[1] - forecast[2]) / np.sqrt(6))),
            opening_differences=h.tolist(),
            forecast=mu[edges].tolist(),
            gain=f[13, edges].tolist(),
            hands=hands[13, [53, 134, 61]].tolist(),
        )
    return out


if __name__ == "__main__":
    d = compare()
    (HERE / "turn.json").write_text(json.dumps(d, indent=1) + "\n")
    print(d)
