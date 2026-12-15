"""Generate all taps and replay the fits with the held measurements separated."""

import argparse
import json

import numpy as np

from ...read import Unresolved
from .. import ORIGIN, bench, reader, store
from . import SEED, read, source


def trial(array, rng, side):
    taps = {name: source.expose(array, rng, side, name)
            for name in ("common", "flip", "slip")}
    survey = bench.survey(array, rng)
    direct = store.measures(array, side, ORIGIN, False)
    return dict(taps=taps, colour=survey, debit=bench.sample(rng, 2*direct-1))


def analyse(records):
    panels = {}
    for bank, side in (("L", 1), ("R", -1)):
        data = records[bank]
        result = {}
        for name, rows in data["taps"].items():
            try:
                result[name] = read.reconstruct(side, rows)
            except Unresolved as exc:
                result[name] = dict(unresolved=str(exc))
            result[name]["rest"] = read.weigh(rows, data["colour"]["axes"])
        survey = reader.geometry(data["colour"])
        for entry in result.values():
            if "unresolved" not in entry:
                entry["colour_agrees"] = read.compatible(entry, survey)
        result["direct"] = store.debit(reader.mean(data["debit"], (2,)))
        panels[bank] = result
    panels["balance"] = read.compare(
        [panels[b]["common"]["rest"] for b in ("L", "R")],
        [panels[b]["direct"] for b in ("L", "R")])
    return panels


def run(array=bench.Array(), seed=SEED, raw=False):
    rng = np.random.default_rng(seed)
    records = {bank: trial(array, rng, side) for bank, side in (("L", 1), ("R", -1))}
    report = analyse(records)
    return dict(records=records, report=report) if raw else report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    print(json.dumps(run(raw=parser.parse_args().raw), allow_nan=False, indent=2))
