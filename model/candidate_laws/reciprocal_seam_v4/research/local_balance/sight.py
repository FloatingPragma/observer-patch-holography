"""Check original site labels, with the same unaltered forecast on the control."""

from ..two_lane import counts
from . import portal, predict


def sample(app, rng):
    records = []
    for bank, line in portal.PORTS:
        for t in portal.DELAYS:
            p, blank, loaded = app.positions(bank, line, t)
            records.append(dict(
                bank=bank, line=line, delay=t, admitted=counts.draw(rng, p),
                joint=[counts.draw(rng, p*x) for x in loaded],
                blank=[counts.draw(rng, x) for x in blank]))
    return records


def check(records, calibration):
    report = []
    for r in records:
        bank, line = r["bank"], r["line"]
        first, gain = calibration[(bank, line)]
        pred, error = predict.sites(bank, line, r["delay"], first, gain)
        accepted = counts.bounds(r["admitted"])
        worst, misses = 0., 0
        for price, j, b in zip(pred, r["joint"], r["blank"], strict=True):
            measured = counts.difference(counts.ratio(counts.bounds(j), accepted), counts.bounds(b))
            limits = [4*x for x in measured]
            worst = max(worst, abs(sum(limits)/2-price))
            if not counts.overlap(limits, [price-error, price+error]):
                misses += 1
        report.append(dict(bank=bank, line=line, delay=r["delay"], admitted=accepted,
                           misses=misses, allowance=error, worst=float(worst)))
    return report
