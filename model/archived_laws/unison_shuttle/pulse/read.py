"""Retarded-response comparison on genuinely new, separately sealed meter readings."""

import json
from pathlib import Path
import numpy as np
from scipy.stats import chi2
from .. import records
from ..range import read as timing
from ..relay import read as pilot
from .run import TAGS

HERE = Path(__file__).parent
ROOT = HERE / "sample"
PIN = "5fb6f12b0cdd4ddcb0edac0cfd4b1a032c4508890222db85770f739278d769fb"


def paired():
    case = json.loads((pilot.HERE / "result.json").read_bytes())
    if (
        records.booking.digest(pilot.ROOT / "manifest.json") != case["manifest"]
        or records.booking.digest(ROOT / "manifest.json") != PIN
    ):
        raise ValueError("changed measurements")
    f = json.loads((ROOT / "manifest.json").read_bytes())
    if f["fresh_meters"] != TAGS or f["pulse_plan"] != records.booking.digest(
        HERE / "PLAN.md"
    ):
        raise ValueError("unplanned instruments")
    settings = json.loads((pilot.HERE / "settings.json").read_bytes())
    out = {}
    for (k, i, p), (name, info, tape) in zip(
        records.cases(pilot.ROOT), records.cases(ROOT), strict=True
    ):
        if k != name or i != info:
            raise ValueError("transactions disagree")
        _, seed, arm = k.split("/")
        release = settings[seed]["write"]
        np.testing.assert_array_equal(p["close"], tape["close"])
        np.testing.assert_array_equal(p["lab"], tape["lab"])
        np.testing.assert_allclose(
            p["lo"] - p["hi"], tape["lo"] - tape["hi"], rtol=0, atol=1e-12
        )
        for key in ("rate", "lo", "hi"):
            np.testing.assert_array_equal(p[key][:release], tape[key][:release])
        out[arm] = (info, p, tape)
        if arm == "sham":
            yield seed, settings[seed], case["cases"][seed], out
            out = {}
    if out:
        raise ValueError("incomplete triple")


def supports(info, pair, homes):
    allowed = homes[:, pair].all(2)
    corners = np.asarray(info["faces"])
    rings = np.ones((len(homes), corners.max() + 1), bool)
    for j, vertices in enumerate(corners):
        rings[:, vertices] &= homes[:, j, None]
    return np.concatenate([allowed, np.repeat(rings, 4, axis=1)], axis=1)


def eligible(info, tape, r, stop, mode):
    pair, visits, _ = timing.passes(info, tape)
    n = len(info["faces"])
    w = r["write"]
    count = stop - w
    markers = np.zeros(n, int)
    markers[r["ring"]] = 1 << np.arange(len(r["ring"]))
    full = markers.sum()
    flags = np.zeros((count, n), bool)
    for t in range(w, stop - 1):
        # Commitment at label t is a complete timelike write before
        # the close preceding meters on label t+2.
        flags[t + 1 - w] = markers == full
        if mode == "versions":
            markers |= np.bitwise_or.reduce(markers[info["neighbors"]], axis=1)
        else:
            for e in visits[t]:
                i, j = pair[e].T
                markers[i] = markers[j] = markers[i] | markers[j]
    outside = np.ones((1, n), bool)
    outside[0, r["ring"]] = False
    return supports(info, pair, flags), supports(info, pair, outside)[0], len(pair)


def rows(tape, lo, hi):
    means = (tape["lo"][lo:hi] + tape["hi"][lo:hi]) / 2
    return np.hstack([means, tape["rate"][lo:hi].reshape(len(means), -1)])


def channel(triple, r, stop, mode):
    a, b, c = [triple[x] for x in ("a", "b", "sham")]
    masks = [eligible(info, tape, r, stop, mode) for info, _, tape in (a, b)]
    valid = masks[0][0] & masks[1][0]
    outside, m = masks[0][1:]
    opening = np.arange(len(outside)) < m
    low = r["write"]
    p, q, z = [rows(arm[1], low, stop) for arm in (a, b, c)]
    np.testing.assert_array_equal(p, z)
    u, v, y = [rows(arm[2], low, stop) for arm in (a, b, c)]
    # A−B and A−control each have variance six. They share A.
    return {
        k: np.stack([(p - q)[mask], (u - v)[mask], (u - y)[mask]])
        for k, mask in dict(
            all=valid,
            outside=valid & outside,
            opening=valid & opening,
            loop=valid & ~opening,
            unrestricted=np.ones_like(valid),
        ).items()
    }


def statistic(data):
    d, y, control = data
    var = 6
    scale = float(np.linalg.norm(d))
    if not scale:
        return dict(n=len(d), expected=0)

    def tail(v):
        e = float(v @ v / var)
        return float(2 * min(chi2.cdf(e, len(d)), chi2.sf(e, len(d))))

    return dict(
        n=len(d),
        expected=scale / np.sqrt(var),
        observed=float(d @ y / (scale * np.sqrt(var))),
        control=float(d @ control / (scale * np.sqrt(var))),
        residual_tail=tail(y - d),
        control_tail=tail(control),
    )


def run():
    trials = {}
    for name, setting, history, triple in paired():
        trials[name] = {}
        for k in ("first_order", "first_gain"):
            for mode in ("versions", "slots"):
                data = channel(triple, setting, history[k], mode)
                for panel, x in data.items():
                    trials[name]["/".join([k, mode, panel])] = x
    overall = {
        k: statistic(np.hstack([row[k] for row in trials.values()]))
        for k in next(iter(trials.values()))
    }
    return dict(
        manifest=PIN,
        combined=overall,
        individual={
            name: {k: statistic(x) for k, x in row.items()}
            for name, row in trials.items()
        },
    )


if __name__ == "__main__":
    result = run()
    (HERE / "result.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
    for name, s in result["combined"].items():
        print(
            name,
            s["n"],
            *(
                round(s[k], 3)
                for k in (
                    "expected",
                    "observed",
                    "control",
                    "residual_tail",
                    "control_tail",
                )
            ),
        )
