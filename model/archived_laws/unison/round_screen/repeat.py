"""Prespecified repeat of the 50-axis post-prefix diagnostic."""

import json
from pathlib import Path

import numpy as np
from scipy.stats import chi2
from .. import candidate, observer, versions
from . import quiet, series, radar


def supported(crossings, name, stop):
    """Restrict an existing readout to ages with a calibration for every prior hit."""
    if not crossings:
        return [], stop
    last = min(stop, crossings[0] + len(series.template(name)))
    return [t for t in crossings if t <= last], last


def trial(seed):
    meter = series.Series()
    log, data, book = candidate.simulate(3, seed, meter=meter)
    versions.audit(log, data, book)
    common, tape, _, home = observer.delivered(log, data, book, 0, corner_bundle=True)
    relay = observer.delivered(log, data, book, radar.B, corner_bundle=True)[3]
    if home["active_sha256"] != relay["active_sha256"]:
        raise ValueError("mismatched receipts")
    receipts = dict(home=home, relay=relay)
    r = dict(
        seed=seed,
        duration=common["passes"],
        strict=common["strict_repairs"],
        receipts=receipts,
    )
    if r["duration"] >= 195:
        analysis = quiet.read(common, tape, receipts)
        values = tape["rate"]
        a, b = common["faces"][0][1:]
        listener = series.Listen("tx", radar.RETURN)
        c, d = common["faces"][radar.B][:2]
        relay_listener = series.Listen("rx", radar.TRIGGER)
        for frame in values:
            relay_listener.accept(frame[c, 1] - frame[d, 1])
            listener.accept(frame[a, 1] - frame[b, 1])
        i, j = np.nonzero(values[:, :, 3])
        r.update(
            analysis=analysis,
            back=listener.crossings,
            receive=relay_listener.crossings,
            drives=[[int(t + 1), int(x), float(values[t, x, 3])] for t, x in zip(i, j)],
        )
    print(seed, r["duration"], len(r.get("back", [])), flush=True)
    return r


def run():
    attempts = []
    scores = []
    for seed in range(6804, 26804, 1000):
        result = trial(seed)
        attempts.append(result)
        if "analysis" in result:
            scores.append(result["analysis"]["check"][-1]["chi2"])
            if len(scores) == 2:
                break
    total = sum(scores)
    p = (
        float(2 * min(chi2.sf(total, 100), chi2.cdf(total, 100)))
        if len(scores) == 2
        else None
    )
    return dict(attempts=attempts, scores=scores, total=total, p=p)


if __name__ == "__main__":
    r = run()
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(r, indent=2, allow_nan=False) + "\n"
    )
    print(r["scores"], r["total"], r["p"])
