"""Conditional forecasts from delivered contacts and opening contrasts."""
import json

import numpy as np

from ..chime import sphere
from ..unison_dwell.read import receive
from .law import BOOKINGS, HERE
from .reader import layout, replay, S

WINDOW = 24
MODELS = {
    "full": {},
    "no_force": dict(force=0.),
    "no_source": dict(source=0.),
    "flat_opening": dict(initial=False),
    "no_carriage": dict(carry=False),
    "central_force": dict(central_only=True),
}


def quiet_rings(info, count):
    """No previous load transfer on this boundary, even if net flux vanishes."""
    grid = layout(info)
    codes = sphere._codes(info).reshape(grid.n, info["passes"], 3).astype(int)
    c = codes[grid.pair[:, 0], :count, grid.slot[:, 0]].T
    moved = c//27 != c//3 % 3
    quiet = np.ones((count, grid.corners), bool)
    for corners, ids, _ in grid.rings:
        quiet[1:, corners] = ~np.logical_or.accumulate(moved[:-1, ids].any(axis=2), axis=0)
    quiet[:2] = False
    return quiet


def observe(info, tape, signs):
    diff = (tape["lo"] - tape["hi"])/2
    public = {k: info[k] for k in ("level", "faces", "partners", "passes",
                                  "initial_loads", "records", "records_sha256")}
    return {k: replay(public, {"lo": diff, "hi": -diff}, signs != 0, stop=WINDOW, **v)
            for k, v in MODELS.items()}


def gaussian(values, means):
    ref = means["full"]
    residual = values-ref
    result = dict(n=values.size, chi2=S*float(np.sum(residual**2)), gains={})
    for key, pred in means.items():
        gap = ref-pred
        expected = S*float(np.sum(gap**2))/2
        actual = expected + S*float(np.sum(gap*residual))
        result["gains"][key] = [actual, expected]
    return result


def bernoulli(signs, means):
    mask = signs != 0
    y = signs[mask] > 0
    out = {}
    for key, mean in means.items():
        p = mean[mask]
        likelihood = np.where(y, p, 1-p)
        out[key] = [float(-np.log(np.maximum(likelihood, 1e-15)).sum()),
                    float(np.sum((p-y)**2)), int(np.sum(likelihood < 1e-15))]
    return dict(n=y.size, losses=out)


def trial(path):
    info, tape, signs, _ = receive(path)
    preds = observe(info, tape, signs)
    t = min(WINDOW, len(signs))
    quiet = quiet_rings(info, t)
    def field(name, mask=slice(None)):
        return {k: p[name][mask] for k, p in preds.items()}
    return dict(writes=len(signs), used=t, gauss_max=preds["full"]["gauss_max"],
                signs=bernoulli(signs[:t], field("prob")),
                closing=gaussian(tape["close"][:t], field("electric")),
                loops=gaussian(tape["rate"][:t], field("loop")),
                distant=gaussian(tape["rate"][:t][quiet], field("loop", quiet)))


def pool(rows):
    out = {}
    for name in ("closing", "loops", "distant"):
        n = sum(v[name]["n"] for v in rows)
        out[name] = dict(n=n, chi2_per_value=sum(v[name]["chi2"] for v in rows)/n,
                         gains={k: np.sum([v[name]["gains"][k] for v in rows], axis=0).tolist()
                                for k in MODELS})
    n = sum(v["signs"]["n"] for v in rows)
    loss = {k: np.sum([v["signs"]["losses"][k] for v in rows], axis=0) for k in MODELS}
    out["signs"] = dict(n=n, models={k: dict(log_gain=float(v[0]-loss["full"][0]),
                          brier=float(v[1]/n), floored=int(v[2])) for k, v in loss.items()})
    out["gauss_max"] = max(v["gauss_max"] for v in rows)
    return out


def run():
    report = {}
    for level in (1, 2):
        runs = {f"L{l}-{s}": trial(HERE/"records"/f"L{l}-{s}")
                for l, s in BOOKINGS if l == level}
        drop = max(runs, key=lambda k: runs[k]["writes"])
        report[str(level)] = dict(runs=runs, aggregate=pool(list(runs.values())), drop=drop,
                                  shorter=pool([v for k,v in runs.items() if k != drop]))
    return report


if __name__ == "__main__":
    result = run()
    (HERE/"score.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    print(json.dumps(result["2"]["aggregate"], indent=2))
