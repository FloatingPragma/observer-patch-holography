"""Compare delivered send/receive/return marks with free spin readings."""

import json
from pathlib import Path
from hashlib import sha256

import numpy as np

from ..unison import observer, versions
from ..unison.round_screen import radar, series
from . import candidate, probe, receive

DATA = Path(__file__).with_suffix(".json")


def _sensor(h, plus, minus, name, threshold, pulse):
    impulse = h[:, plus, 3]
    used = np.flatnonzero(impulse)
    if not (
        np.array_equal(impulse, -h[:, minus, 3]) and np.all(impulse[used] == pulse)
    ):
        raise ValueError("unpaired or wrong launch")
    detector = series.Listen(name, threshold)
    trace = h[:, plus, 1] - h[:, minus, 1]
    for sample in trace:
        detector.accept(sample)
    return {
        "launch": used.tolist(),  # opening after this many completed writes
        "hits": detector.crossings,  # closing after this many completed writes
        "input": trace.tolist(),
        "residual": detector.samples,
        "threshold": threshold,
    }


def detect(log, tape):
    _, a, d = log["faces"][0]
    b, c = log["faces"][radar.B][:2]
    h = tape["rate"]
    tx = _sensor(h, a, d, "tx", radar.RETURN, radar.OUT)
    rx = _sensor(h, b, c, "rx", radar.TRIGGER, radar.BACK)
    return {"tx": tx, "rx": rx}


def muted(name, budget):
    _, seed, delay, start, stream = next(r for r in candidate.RUNS if r[0] == name)
    meter = series.Series() if delay else candidate.ShortSeries()

    # Keep the listener and all outgoing launches. Disable later actuations.
    def listen(rate):
        if len(meter.listener.crossings) < budget:
            series.Series.commit_rate(meter, rate)
        else:
            meter.listener.accept(rate[meter.b] - rate[meter.c])

    meter.commit_rate = listen
    log, data, book = candidate.unison.simulate(
        3, seed, meter=meter, lab=candidate.Transition(delay, start, stream)
    )
    versions.audit(log, data, book)
    common, tape, _, here = observer.delivered(log, data, book, 0, corner_bundle=True)
    there = observer.delivered(log, data, book, radar.B, corner_bundle=True)[-1]
    if here["active_sha256"] != there["active_sha256"]:
        raise ValueError("mute receivers disagree")
    return {
        "receipts": {"home": here, "relay": there},
        "allocation": common["records_sha256"],
        "lab_sha256": sha256(tape["lab"].tobytes()).hexdigest(),
        "detection": detect(common, tape),
    }


def marks(d):
    tx, rx = d["tx"], d["rx"]
    if not (rx["launch"] == rx["hits"] and len(tx["launch"]) == 5):
        raise ValueError("missing or untriggered reply")
    table = np.asarray(list(zip(tx["launch"], rx["launch"], tx["hits"], strict=True)))
    if not (np.diff(table, axis=1) > 0).all():
        raise ValueError("event order is inconsistent")
    return table


def clock(counts):
    """Input [age, home, axis]. Conditional simultaneous 95% bound per reader."""
    n = candidate.COPIES * counts.shape[1]
    xy = 2 * counts[:, :, :2].sum(axis=1) / n - 1
    angles = np.arctan2(xy[:, 1], xy[:, 0])
    if not np.all((angles > 0) & (angles < np.pi)):
        raise ValueError("unresolved measured turn")
    eps = np.sqrt(2 * np.log(4 * len(counts) / 0.05) / n)
    relative = np.sqrt(2) * eps / np.linalg.norm(xy, axis=1)
    if np.max(relative) >= 1:
        raise ValueError("direction uncertainty spans the origin")
    return (
        np.r_[0, angles.cumsum()] / candidate.MU,
        np.r_[0, np.arcsin(relative).cumsum()] / candidate.MU,
    )


def coefficients(times):
    """Fit using only the first two send and return readings."""
    (u, v), (w, z) = np.exp(times[:2, ::2])
    b = ((z - w) - (v - u)) / (z * w - v * u)
    return v - u - b * v * u, b


def ds(x, a, b, half=False):
    if min(a, b) <= 0:
        return None
    if half:
        divisor = 1 + np.sqrt(1 + a * b)
        a, b = a / divisor, b / divisor
    y = np.exp(x)
    if b * y >= 1:
        return None
    return float(np.log((y + a) / (1 - b * y)))


def rms(errors):
    if not errors or any(e is None for e in errors):
        return None
    return float(np.sqrt(np.mean(np.square(errors))))


def score(times, bounds, mass_clock, launch, lag, du, relay):
    intervals = times[:, 2] - times[:, 0]
    widths = bounds[:, 2] - bounds[:, 0]
    result = dict(
        marks=times.tolist(),
        duration=intervals.tolist(),
        duration_error95=widths.tolist(),
        constant_excluded=bool(max(intervals - widths) > min(intervals + widths)),
    )
    if len(times) < 3:
        return result
    a, b = coefficients(times)
    duration = intervals[:2].mean()
    (x0, _, z0), (x1, _, z1) = times[:2]
    slope = (z1 - z0) / (x1 - x0)
    result["ds_coefficients"] = [float(a), float(b)]
    result["ds_effective_angle"] = (
        float(np.arctan(np.sqrt(a * b))) if min(a, b) > 0 else None
    )
    errors = {}
    halfway = []
    for j, (x, mid, z) in enumerate(times[2:], start=2):
        s = launch[j]
        stop = s + lag
        travel = mass_clock[stop] - mass_clock[s] if stop < len(mass_clock) else None
        predictions = {
            "ds": ds(x, a, b),
            "constant": x + duration,
            "affine": z0 + slope * (x - x0),
            "unit_per_angle": x + lag * du,
            "probe": x + travel if travel is not None else None,
        }
        for model, pred in predictions.items():
            errors.setdefault(model, []).append(
                float(pred - z) if pred is not None else None
            )
        q = ds(x, a, b, half=True)
        halfway.append(float(q - relay[j]) if q is not None else None)
    result.update(
        error=errors,
        rms={k: rms(v) for k, v in errors.items()},
        ds_half_to_relay_error=halfway,
        ds_half_to_relay_rms=rms(halfway),
    )
    return result


def assess(name):
    log, tape, _, receipts, lab = receive.load(name)
    detected = detect(log, tape)
    surface, du, active, counts, waves = receive.laboratory(log, lab)
    start = int(np.flatnonzero(active)[0])
    if name == "quiet":
        return dict(
            receipts=receipts,
            detection=detected,
            event_table=[],
            service=[start + 1, start + len(counts)],
        )
    table = marks(detected)
    age = table - start
    keep = (age[:, 0] >= 0) & (age[:, 2] <= len(counts))
    first_lags = table[:2, 2] - table[:2, 0]
    if first_lags[0] != first_lags[1]:
        raise ValueError("no common training lag")
    lag = int(first_lags[0])
    result = dict(
        receipts=receipts,
        allocation=log["records_sha256"],
        lab_sha256=sha256(lab.tobytes()).hexdigest(),
        detection=detected if name in ("rise", "late") else None,
        service=[start + 1, start + len(counts)],
        event_table=table.tolist(),
        complete=keep.tolist(),
        lag=lag,
        held_count_error=(table[2:, 0] + lag - table[2:, 2]).tolist(),
        du=float(du),
    )
    if not keep.any():
        return result
    if not np.all(keep[:2]):
        raise ValueError("training trips outside window")
    m2 = probe.read(surface, waves)
    if np.any(m2 <= 0):
        raise ValueError("unresolved positive probe mass")
    mass_clock = du * np.r_[0, np.sqrt(m2).cumsum()]
    labels = age[keep]
    c = {
        "home": clock(counts[:, :1]),
        "relay": clock(counts[:, 15:16]),
        "pooled": clock(counts),
    }
    result["clocks"] = {}
    for k, (t, err) in c.items():
        # Check the midpoint at the actual relay for home 0. Else use one clock.
        relay = c["relay"][0] if k == "home" else t
        result["clocks"][k] = score(
            t[labels],
            err[labels],
            mass_clock,
            labels[:, 0],
            lag,
            du,
            relay[labels[:, 1]],
        )
    return result


def run():
    records = {k: assess(k) for k in receive.RUNS}
    controls = {}
    for name in ("rise", "late"):
        base = records[name]
        controls[name] = []
        for budget in range(5):
            c = muted(name, budget)
            if any(c[k] != base[k] for k in ("allocation", "lab_sha256")):
                raise ValueError("changed allocation or clock in reply control")
            d = c["detection"]
            if d["tx"]["launch"] != base["detection"]["tx"]["launch"]:
                raise ValueError("changed launches")
            if d["rx"]["launch"] != base["detection"]["rx"]["launch"][:budget]:
                raise ValueError("unexpected relay launches")
            c["budget"] = budget
            c["home_reads_prefix"] = (
                d["tx"]["hits"] == base["detection"]["tx"]["hits"][:budget]
            )
            controls[name].append(c)
    return dict(records=records, truncated=controls)


if __name__ == "__main__":
    import sys

    result = run()
    if "--write" in sys.argv:
        DATA.write_text(json.dumps(result, allow_nan=False, indent=2) + "\n")
    else:
        assert result == json.loads(DATA.read_text())
    for name, d in result["records"].items():
        print(name, d.get("clocks", {}).get("pooled", {}).get("rms"))
