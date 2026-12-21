"""Calibrate on Spindle, steering disabled, and only the older pilot spheres."""

from hashlib import sha256
from pathlib import Path
import json
import sys

from ...unison_return_field.replay import delivered
from ...unison_tally.meters import require
from . import fit, reader, law
from .travel import follow


class Panel:
    def __init__(self, info, tape, name, *, axial=True):
        self.near = info["neighbors"]
        (
            self.data,
            self.marks,
            self.contact,
            self.meter,
            self.clock,
            self.meet,
            self.calibrated,
            self.counts,
        ) = reader.unpack(info, tape, name, axial=axial)

    def prior(self, event):
        t, b = event
        return b in self.calibrated and self.calibrated[b][0] < self.data[t, b, 0]

    def next(self, event):
        return follow(
            *event,
            self.meet[event][1],
            self.meet,
            self.near,
            self.marks,
            self.contact,
            self.meter
        )

    def starts(self):
        for (t, b), (x, y) in self.meet.items():
            eps = reader.error(self.contact[t - 1, b, x], self.clock[t - 1, b, x])
            if eps is None or eps > fit.MAX_ERROR:
                continue
            middle = self.next((t, b))
            if middle is not None:
                yield (t, b), middle, eps

    def measured(self, event):
        s, h = event
        z = self.meet[event][1]
        return reader.scalar(self.contact[s, h, z], self.clock[s, h, z])

    def address(self, event):
        s, h = event
        return [int(h), int(self.data[s, h, 0])]


def pilot(info, tape, name, arm, *, axial=True):
    if (name, arm) != ("spindle", "blind"):
        return [], {}
    p = Panel(info, tape, name, axial=axial)
    rows = []
    for a, b, eps in p.starts():
        rows.append(
            dict(
                path=[p.address(a), p.address(b)],
                key=fit.cell(p.meet[a], p.meet[b]),
                eps=eps,
                values=[w.values() for w in p.measured(b)],
                prior=bool(p.prior(a) and p.prior(b)),
            )
        )
    return rows, {}


def calibrate(root):
    root = Path(root) / "pilot"
    records = {}
    for hand, key, spec, rows, _ in delivered(
        root, law.LAW, law.settings("pilot"), pilot
    ):
        if hand == "spindle" and spec["arm"] == "blind":
            records[key] = rows
    require(len(records) == 2, "both pilot releases")
    pairs = [row for rows in records.values() for row in rows]

    def inputs(points):
        return [
            (p["key"], p["eps"], [fit.Band(*v) for v in p["values"]]) for p in points
        ]

    allowed, report = fit.learn(inputs(pairs))
    prior = [p for p in pairs if p["prior"]]
    report["prior"] = len(prior)
    if {r["key"] for r in prior} == set(fit.CELLS):
        report["prior_only"] = fit.learn(inputs(prior))[1]
    report["manifest"] = sha256(
        (root / "spindle" / "manifest.json").read_bytes()
    ).hexdigest()
    report["records"] = records
    return allowed, report


if __name__ == "__main__":
    _, report = calibrate(sys.argv[1])
    out = Path(sys.argv[2])
    out.write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print({k: v for k, v in report.items() if k != "records"})
