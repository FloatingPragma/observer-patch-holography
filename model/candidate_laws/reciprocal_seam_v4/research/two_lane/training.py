"""Construct independent work, clock and neutral-motion comparisons."""

from . import apparatus, counts, reader

TRAIN = (2, 4, 6)
RESERVED = (1, 3, 5, 7, 8)
DELAYS = (1, 3, 7)


def sample(filled, rng):
    out = {}
    for bank, case in enumerate(apparatus.CASES):
        calibration = counts.calibrate(rng)
        stops = [dict(work=apparatus.work(filled, case, rng, depth=z),
                      lag=apparatus.charged(filled, case, 0, 1, rng, depth=z))
                 for z in (0, 1)]
        kicks = [] if case == "pair" else [
            dict(wave=k, charged=apparatus.charged(filled, case, k, 1, rng),
                 neutral=apparatus.neutral(bank, k, 1, rng)) for k in TRAIN]
        out[case] = dict(calibration=calibration, stops=stops, kicks=kicks)
    return out


def read(records):
    out = {}
    for case in apparatus.CASES:
        item = records[case]
        scale = counts.scales(**item["calibration"])
        exposures = [dict(**reader.bill(scale, **s["work"]), lag=reader.clock(s["lag"], case))
                     for s in item["stops"]]
        gaps = [reader.gap(d["charged"], d["neutral"], case) for d in item["kicks"]]
        out[case] = dict(scale=scale, exposures=exposures, gaps=gaps)
    return out


def predict(report):
    return [dict(case=c, wave=k, count=t,
                 forecast=reader.forecast(report[c]["exposures"][0]["price"],
                                          report[c]["scale"]["gain"], k, t))
            for c in ("add", "remove") for k in RESERVED for t in DELAYS]
