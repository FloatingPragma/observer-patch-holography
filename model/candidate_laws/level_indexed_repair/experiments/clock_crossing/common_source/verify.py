from pathlib import Path
from runpy import run_path
from itertools import pairwise
from math import lcm


HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "audit.py"))
C = run_path(str(HERE / "clock.py"))
RECEIVERS = (9, 21, 3)
SOURCE = 6


def calibration(data):
    out = {}
    for c in RECEIVERS:
        row = data["graph"][c]
        probes = {t["source"]: A["local"](data, t, c) for t in data["trials"]
                  if t["source"] in [c, *row]}
        assert SOURCE not in probes
        j = C["calibrate"](c, SOURCE, row, probes)
        out[c] = C["forecast"](j, c, SOURCE, row, 38)
        if c == 3:
            alt = C["forecast"](j, c, 12, row, 38)
            assert alt["rate"] == out[c]["rate"]
            assert alt["current"] != out[c]["current"]
    return out


def period(word):
    # Shortest period consistent with a finite word, even if a final block is partial.
    prefix = [0]*len(word)
    for i in range(1, len(word)):
        k = prefix[i-1]
        while k and word[i] != word[k]:
            k = prefix[k-1]
        if word[i] == word[k]:
            k += 1
        prefix[i] = k
    return len(word)-prefix[-1]


def spacing(log, side):
    receipts = bytes(op-3 for op in log if op >= 3)
    cuts = [i for i, payer in enumerate(receipts) if payer == side]
    blocks = [receipts[i:j] for i, j in pairwise(cuts)]
    return period(list(map(len, blocks))), period(blocks)


def read(log, side, pred, n, separated):
    credits, flux = zip(*C["marks"](log, side))
    assert len(credits) == 3*n
    increments = {b-a for a, b in zip(credits, credits[n:])}
    error = C["spread"](credits, pred["rate"])
    periods = spacing(log, side)
    conserved = all(sum(v) == 0 for v in flux)
    if separated:
        assert increments == {n*pred["rate"]}
        assert periods == (n, n)
        assert error**2 <= pred["clock2"] and conserved
        radius = C["diameter"](flux, pred)
        assert radius <= pred["flow2"]
        for left, right in zip(flux, flux[n:]):
            assert all(y-x == n*s for x, y, s in zip(left, right, pred["current"], strict=True))
    else:
        assert len(increments) > 1 and min(periods) > n
        assert error**2 <= pred["clock2"]  # empirical control only
        radius = None
    print(side, periods, (min(increments), max(increments)), str(error),
          "scalar", error**2 <= pred["clock2"], "balanced", conserved,
          "joint", float(radius) if radius is not None else "-")
    return [h-credits[0] for h in credits]


def withhold(predictions, profiles):
    for c in RECEIVERS:
        others = [x for x in RECEIVERS if x != c]
        when, gap = next((i, h) for i, h in enumerate(profiles[c]) if h >= 4096)
        bands = [C["transfer"](gap, predictions[c], predictions[t]) for t in others]
        actual = [profiles[t][when] for t in others]
        print(c, gap, when, bands, actual)
        for i, (low, high) in enumerate(bands):
            assert low <= actual[i] <= high
            assert not low <= actual[1-i] <= high


def check():
    data = A["load"](63427)
    A["audit"](data)
    pred = calibration(data)
    n = lcm(*(p["rate"].denominator for p in pred.values()))
    assert n == 5276
    for c, gap, limit in zip(RECEIVERS, (9525, 8685, 9834), (13, 12, 13), strict=True):
        assert pred[c]["rate"]*n == gap and pred[c]["clock2"] < limit*limit
    for seed in (63428, 63429):
        d = A["load"](seed)
        A["audit"](d)
        assert data["names"] == d["names"] and data["graph"] == d["graph"]
        streams = {}
        for c in RECEIVERS:
            side = d["graph"][c].index(SOURCE)
            single, bulk = [A["local"](d, trial, c) for trial in d["trials"]]
            assert C["totals"](single) == C["totals"](bulk)
            streams[c] = read(single, side, pred[c], n, True)
            read(bulk, side, pred[c], n, False)
        withhold(pred, streams)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
