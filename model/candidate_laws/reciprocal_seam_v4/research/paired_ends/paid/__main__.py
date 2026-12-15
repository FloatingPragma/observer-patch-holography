"""Replay both sources. Append --raw for the complete detector counts."""

import argparse
import json

import numpy as np

from . import detector as d, read, source

CONTROLS = dict(ordinary={}, slower=dict(speed=.75), reflected=dict(handed=-1),
                copied=dict(copied=True))


def replay():
    reports, records, sources = [], [], []
    for filled in (False, True):
        rng = np.random.default_rng([d.SEED, int(filled)] if filled else d.SEED)
        for n in d.guide.DEPTHS:
            if not filled:
                sources.append(dict(n=n, tags=source.balance(n),
                                    axial=source.push_work(n, 1, 1),
                                    diagonal=source.push_work(n, 3, 3)))
            for side in (1, -1):
                group = {}
                for name, control in CONTROLS.items():
                    raw = d.experiment(n, side, rng, filled=filled, **control)
                    records.append(dict(control=name, **raw))
                    try:
                        group[name] = read.infer(raw)
                    except read.Unresolved as exc:
                        if name != "copied":
                            raise
                        group[name] = str(exc)
                reports.append(dict(filled=filled, **group))
    return dict(measurements=reports, sources=sources,
                filled=source.matched(), shifted=source.matched(detuning=d.guide.FIELD)), records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    args = parser.parse_args()
    summary, data = replay()
    print(json.dumps(dict(summary=summary, records=data) if args.raw else summary,
                     default=lambda x: x.tolist(), indent=2))
