"""Five triggers, five return decisions, one full settlement."""

import json
from pathlib import Path
import numpy as np
from .. import candidate, observer, versions
from . import bands, echo, field, hand, law, radar

OFFSET = 96
SEED = 4804
SEND = (77, 81, 85, 89, 93)
DIRECTORY = law.ROOT / "series"


def template(which):
    pilot = json.loads(Path(radar.__file__).with_suffix(".json").read_text())[0][
        "mirrors"
    ][0]
    start = pilot["receive" if which == "rx" else "back"]
    return np.asarray(pilot[which][start:])


class Listen:
    def __init__(self, name, threshold):
        self.reference = template(name)
        self.threshold = threshold
        self.crossings = []
        self.samples = []

    def accept(self, x):
        n = len(self.samples) + 1
        predicted = sum(
            self.reference[n - c - 1]
            for c in self.crossings
            if n - c <= len(self.reference)
        )
        self.samples.append(float(x - predicted))
        if abs(self.samples[-1]) >= self.threshold:
            self.crossings.append(n)
            return True
        return False


class Series(law.Arc):
    def __init__(self, mute=False):
        super().__init__([(OFFSET + 1, None, law.PULSE)])
        self.listener = Listen("rx", radar.TRIGGER)
        self.mute = mute

    def open(self, log, edges):
        self.b, self.c = log["faces"][radar.B][:2]
        a, d = log["faces"][0][1:]
        for age in SEND:
            self.launches += (
                (OFFSET + age + 1, a, radar.OUT),
                (OFFSET + age + 1, d, -radar.OUT),
            )
        return super().open(log, edges)

    def commit_rate(self, rate):
        if self.listener.accept(rate[self.b] - rate[self.c]):
            hits = self.listener.crossings
            if len(hits) <= len(SEND) - int(self.mute):
                self.launches += (
                    (hits[-1] + 1, self.b, radar.BACK),
                    (hits[-1] + 1, self.c, -radar.BACK),
                )


def analyze(log, tape, receipts):
    surface = bands.chart(log["faces"])
    k, y, p, z, drive, launch = bands.project(log, tape, surface, bands.modes(surface))
    if launch[:OFFSET].any():
        raise ValueError("probe in quiet segment")
    quiet = field.panel(k, surface.radius, [np.stack([y, p, z, drive])[:, :OFFSET]])
    clock, a, d = log["faces"][0]
    b, c = log["faces"][radar.B][:2]
    h = tape["rate"]
    sites, ports = np.nonzero(h[:, :, 3])
    shots = [[int(i + 1), int(j), float(h[i, j, 3])] for i, j in zip(sites, ports)]
    tx = Listen("tx", radar.RETURN)
    rx = Listen("rx", radar.TRIGGER)
    for rate in h[:, :, 1]:
        tx.accept(rate[a] - rate[d])
        rx.accept(rate[b] - rate[c])
    times = np.flatnonzero(h[:, a, 3]).tolist()
    replies = np.flatnonzero(h[:, b, 3]).tolist()
    record = dict(
        receipts=receipts,
        passes=log["passes"],
        strict=log["strict_repairs"],
        quiet=quiet,
        shots=shots,
        emit=times,
        receive=rx.crossings,
        turn=replies,
        back=tx.crossings,
        tx=tx.samples,
        rx=rx.samples,
    )
    if len(tx.crossings) == len(times):
        q, mid = hand.quadratures(log, tape)
        row = dict(q=q[OFFSET:], p=mid[OFFSET:], clock=h[OFFSET:, clock, 2])
        pairs = np.array([times, tx.crossings]).T - OFFSET
        table = echo.read_clock(row, pairs)
        # Supplementary endpoint meter, explicitly independent of the missing next write.
        unit = np.sqrt(surface.area / surface.area.sum())
        close = (h[OFFSET:, :, 2] @ unit)[pairs - 1]
        pin = bands.SPEED / (2 * surface.radius)
        table["end_ratio"] = np.log(bands.H * pin / 2 - mid[OFFSET:][pairs - 1] / close)
        record["forecast"] = {
            key: [
                echo.forecast(data[[0, 2, i]])
                if np.isfinite(data[[0, 2, i]]).all()
                else None
                for i in [1, 3, 4]
            ]
            for key, data in table.items()
        }
    return record


def muted_changes(data):
    """Only store the detector readings changed by disabling the last reply."""
    with np.load(DIRECTORY / "pass.npz", allow_pickle=False) as base:
        return {
            key: [[int(i), float(a.flat[i])] for i in np.flatnonzero(a != base[key])]
            for key, a in data.items()
        }


def muted_record():
    """Replay the deposited counterfactual against the original log and hands."""
    from ...chime import sphere

    log = json.loads((DIRECTORY / "home.json").read_text())
    with np.load(DIRECTORY / "pass.npz", allow_pickle=False) as base:
        data = dict(base)
    patch = json.loads((DIRECTORY / "muted.json").read_text())
    if set(patch) != set(data):
        raise ValueError("incomplete muted record")
    for key, entries in patch.items():
        for i, value in entries:
            data[key].flat[i] = value
    with np.load(DIRECTORY / "versions.npz", allow_pickle=False) as active:
        flags = log["stop_flags"]
        replay = versions.Versions(log, flags[0], active["hand"])
    codes = sphere._codes(log).reshape(len(log["faces"]), log["passes"], 3)
    for t in range(log["passes"]):
        replay.repair(
            codes[:, t],
            *(data[key][t] for key in ("lo", "hi", "rate", "close")),
            flags[t + 1],
        )
    return log, data, replay.finish()


def acquire(mute=False, *, deposit=False, reference=None):
    log, data, book = candidate.simulate(3, SEED, meter=Series(mute))
    versions.audit(log, data, book)
    if reference is not None:
        for key in data:
            np.testing.assert_allclose(data[key], reference[key], atol=1e-12, rtol=0.)
    if not mute:
        DIRECTORY.mkdir(parents=True, exist_ok=True)
        (DIRECTORY / "home.json").write_text(
            json.dumps(log, sort_keys=True, separators=(",", ":")) + "\n"
        )
        np.savez_compressed(DIRECTORY / "pass.npz", **data)
        np.savez_compressed(DIRECTORY / "versions.npz", **book)
    elif deposit:
        (DIRECTORY / "muted.json").write_text(json.dumps(muted_changes(data)) + "\n")
    common, tape, _, home = observer.delivered(log, data, book, 0, corner_bundle=True)
    relay = observer.delivered(log, data, book, radar.B, corner_bundle=True)[3]
    if home["active_sha256"] != relay["active_sha256"]:
        raise ValueError("conflicting journals")
    return analyze(common, tape, dict(home=home, relay=relay))


if __name__ == "__main__":
    output = {}
    for key in ("active", "muted"):
        r = acquire(mute=key == "muted", deposit=True)
        output[key] = r
        print(key, *[r[n] for n in ["emit", "receive", "turn", "back"]], flush=True)
        for name, forecasts in r.get("forecast", {}).items():
            print(
                name,
                [
                    {
                        k: round(v, 5) if v is not None else None
                        for k, v in f["errors"].items()
                    }
                    if f is not None
                    else None
                    for f in forecasts
                ],
            )
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(output, indent=2, allow_nan=False) + "\n"
    )
