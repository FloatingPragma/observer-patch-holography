"""One observer can estimate its partner's rate from its own ticks through payment."""

import gzip
from hashlib import sha256
import json
from pathlib import Path

from scipy.stats import beta, binomtest, nbinom

from model.candidate_laws.duet.experiments.duet_transit import compare, walk

BASE = Path(__file__).parent
# Four groups by two roles and two backgrounds. Reserve four refund and
# two omitted-record predictions and two equality tests.
TAIL = 0.01 / (2 * 24)


def hops(bank, paid, finish=5):
    donor = bank
    for target, answers in paid:
        assert donor != finish and donor != target and answers[-1] == 3
        assert all(k in (0, 1, 2) for k in answers[:-1])
        low, high = 2, 1
        if donor > target:
            low, high = high, low
        yield (
            sum(bool(k & low) for k in answers),
            sum(bool(k & high) for k in answers),
        )
        donor = target
    assert donor == finish


def contacts(rows):
    groups = {k: [] for k in ("outward", "refund", "first", "last")}
    for start, _, _, trips in rows:
        for paid, back in trips:
            path = list(hops(start, paid))
            assert len(path) >= 5 and back[-1][0] == start
            groups["outward"].extend(path)
            groups["first"].append(path[0])
            groups["last"].append(path[-1])
            groups["refund"].append((start, back))
    return groups


def clock(payments, marks):
    """Stop at a fixed number of successes on the other clock's tick sequence."""
    if not 0 < payments <= marks:
        raise ValueError("A paid transfer requires a final tick")
    f = marks - payments
    lo = float(beta.ppf(TAIL, payments, f + 1))
    hi = float(beta.isf(TAIL, payments, f)) if f else 1.0
    return dict(other_ticks=marks, rate=payments / marks, interval=[lo, hi])


def predict(n, rates):
    a, b = rates
    return [int(nbinom.ppf(TAIL, n, b)), int(nbinom.isf(TAIL, n, a))]


def read(pairs):
    n = len(pairs)
    x, y = map(sum, zip(*pairs, strict=True))
    return dict(payments=n, empty=clock(n, x), holder=clock(n, y))


def panel(rows):
    groups = contacts(rows)
    held = groups.pop("refund")
    samples = {k: read(v) for k, v in groups.items()}
    training = samples["outward"]
    n = 5 * len(held)
    predicted = {
        k: [n + x for x in predict(n, training[k]["interval"])]
        for k in ("empty", "holder")
    }
    a, b = training["empty"]["interval"]
    c, d = training["holder"]["interval"]
    # A mark appears if at least one of the two ends registered a tick.
    m = training["payments"]
    x = training["empty"]["other_ticks"] - m
    y = training["holder"]["other_ticks"] - m
    equality = binomtest(x, x + y).pvalue if x + y else 1.0
    observed = m + x + y
    visible = [1 - (1 - a) * (1 - c), 1 - (1 - b) * (1 - d)]
    missed = predict(observed, visible)
    half = predict(observed, [z / 2 for z in visible])
    # Neither a refund answer nor the omitted count enters these predictions.
    samples["refund"] = read(
        [pair for start, back in held for pair in hops(5, back, finish=start)]
    )
    assert samples["refund"]["payments"] == n
    zeros = sum(
        answers.count(0)
        for _, _, _, trips in rows
        for paid, _ in trips
        for _, answers in paid
    )
    return dict(
        samples=samples,
        refund_prediction=predicted,
        equality_p=float(equality),
        one_tick_only=[x, y],
        joint_waits=zeros,
        missed=missed,
        half_visible=half,
        relative=[c / b, d / a],
    )


def report():
    raw = gzip.decompress((BASE / "returns.json.gz").read_bytes())
    _, rows = json.loads(raw)
    assert len(rows) == 12
    cases = [panel(rows[:6]), panel(rows[6:])]
    # Hold the face readouts and the spectral measurements until after fitting.
    rates = json.loads((BASE / "results.json").read_bytes())["calibration"]
    signals = json.loads((BASE / "inverse.json").read_bytes())["ratios"]
    overlap = []
    common = [(0.0, float("inf"))]
    for j, key in enumerate(("empty", "holder")):
        x, y = [p["samples"]["outward"][key]["interval"] for p in cases]
        ratio = [(y[0] / x[1], y[1] / x[0])]
        common = compare.intersect(common, ratio)
        for i, bounds in enumerate((x, y)):
            overlap.append(compare.intersect([bounds], [rates[i]["bands"][j]]))
    return dict(
        sha256=sha256(raw).hexdigest(),
        cases=cases,
        ratio=common,
        faces=overlap,
        signals=[compare.intersect(common, r) for r in signals if r is not None],
    )


def save():
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    r = report()
    walk.save_result(BASE / "ticks.json", r)
    for p in r["cases"]:
        print(p["samples"]["outward"], p["samples"]["refund"])
        print({k: v for k, v in p.items() if k != "samples"})
    print(r["ratio"], r["faces"], r["signals"])


if __name__ == "__main__":
    save()
