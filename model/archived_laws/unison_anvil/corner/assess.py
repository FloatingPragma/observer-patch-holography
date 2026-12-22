"""Evaluate the frozen two-bend calibration on the booked independent releases."""

from collections import Counter, defaultdict
from functools import partial
from hashlib import sha256
import json
from pathlib import Path
import sys

from ...unison_return_field.replay import delivered
from ...unison_tally.meters import require
from . import fit, release
from .forecast import landing, predict
from .calibrate import Panel, calibrate


def score(info, tape, name, arm, *, dots):
    require(arm in ("native", "blind"), "arm")
    p = Panel(info, tape, name)
    counts = Counter()
    events = []
    for a, b, eps in p.starts():
        c = p.next(b)
        for visits in ((a, b), (a, b, c)):
            if visits[-1] is None:
                continue
            bends = [p.meet[v] for v in visits]
            forecasts = predict(bends, dots, eps)
            row = dict(path=[p.address(v) for v in visits], bends=bends, eps=eps)
            key = "pairs" if len(visits) == 2 else "triples"
            if key == "triples":
                row["flight"] = landing(p, visits, forecasts, arm, counts)
            prior = all(p.prior(v) for v in visits)
            measured = p.measured(visits[-1])
            row.update(
                prior=prior,
                tap=[v.values() for v in measured],
                learned=[v.values() for v in forecasts[0]],
                label=[v.values() for v in forecasts[1]],
            )
            main, alt = (bool(fit.common(v, measured)) for v in forecasts)
            which = (
                ("both" if alt else "learned")
                if main
                else ("label" if alt else "neither")
            )
            counts[key] += 1
            counts[key + "_" + which] += 1
            if prior:
                counts[key + "_prior"] += 1
                counts[key + "_prior_" + which] += 1
            events.append(row)
    return dict(counts=dict(counts), echo=dict(p.counts), events=events), {}


def assess(old, fresh, book=release.BOOK):
    dots, training = calibrate(old)
    cases = {}
    totals = defaultdict(Counter)
    for level, seed in book:
        for source, src in release.SOURCES.items():
            root = release.folder(fresh, source, seed)
            spec = release.settings(level, seed)
            for name, key, item, row, _ in delivered(
                root, src.LAW, spec, partial(score, dots=dots)
            ):
                group = "/".join((source, name, item["arm"]))
                totals[group].update(row["counts"])
                row["manifest"] = sha256(
                    (root / name / "manifest.json").read_bytes()
                ).hexdigest()
                cases["/".join((source, name, key))] = row
                print(source, name, key, row["counts"], flush=True)
    require(len(cases) == 8 * len(book), "missing or duplicate releases")
    return dict(training=training, cases=cases, totals=dict(totals))


if __name__ == "__main__":
    old, fresh, out = map(Path, sys.argv[1:4])
    result = assess(old, fresh)
    out.write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(json.dumps(result["totals"], indent=2))
