"""Three contact phases bound the free clock generator above the field quadratic."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "opening"
PIN = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"


def correction(p, q, r):
    """Mean correction on an attempt with half transfer probability, h=1/3."""
    a = (q - 2 * p) / 4
    b = 4 * q - 5 * p - r
    return a + b / 20, a + b / 15


def run():
    phase = (SOURCE / "phases.json").read_bytes()
    cost = (SOURCE / "readings.json").read_bytes()
    sample = (SOURCE / "sample.json").read_bytes()
    record, opening = map(json.loads, [phase, cost])
    assert record["manifest_sha256"] == opening["manifest_sha256"] == PIN
    assert sha256(cost).hexdigest() == record["price_sha256"]
    assert sha256(sample).hexdigest() == opening["sample_sha256"]
    jobs = []
    for case, raw in zip(record["cases"], opening["cases"], strict=True):
        assert case["faces"] == raw["faces"]
        values = set()
        trials = []
        for a, b in zip(case["trials"], raw["trials"], strict=True):
            assert a["colours"] == b["colours"]
            work = []
            for triplet in a["by_gain_endpoint"]:
                p, q, r = map(F, triplet)
                values.add(correction(p, q, r))
                work.append(-3 * p / 2)
            assert list(map(str, work)) == b["mean_change"]
            trials.append(dict(colours=a["colours"], prices=work))
        ((lo, hi),) = values
        assert 0 < lo < hi
        for trial in trials:
            q0, q1 = trial.pop("prices")
            trial["quadratic"] = [str(q0), str(q1)]
            trial["clock"] = [str(q0 + lo), str(q1 + hi)]
            assert q0 == q1 == 0 or q1 + hi < 0 or q0 + lo > 0
        jobs.append(
            dict(faces=case["faces"], correction=[str(lo), str(hi)], trials=trials)
        )
    assert jobs[0]["faces"] == [38077, 38078]
    assert jobs[1]["faces"] == [77348, 77458]
    assert F(jobs[0]["correction"][1]) < lo
    assert (lo, hi) == (F(13, 2430), F(163, 29160))
    err = F(1, 100000)
    assert 13 < 2448 * (lo - 5 * err / 4)
    assert 2448 * (hi + 17 * err / 12) < 14
    # Check every integer level of the dipole and every boundary equation.
    rows = json.loads(sample)[1]
    keys = {row[0]: row[1] for row in rows}
    census = raw["census"]
    levels = {int(k): 204 * F(v) for k, v in census["levels"].items()}
    outside = 204 * F(census["outside_level"])
    assert all(n.denominator == 1 for n in [outside, *levels.values()])
    assert set(levels) <= set(keys.values())
    u, v = raw["partners"]
    for _, key, adj, _, mask, _ in rows:
        div = 0
        for j, k in zip(adj, mask, strict=True):
            if k != 3:
                if j not in keys:
                    assert levels.get(key, outside) == outside
                div += levels.get(key, outside) - levels.get(keys.get(j), outside)
        assert div == 204 * (int(key == u) - int(key == v))
    assert levels[u] == 0
    triples = combinations(sorted(set(levels) - {u, v}), 3)
    prices = {t: (306 + sum(levels[i] for i in t)) / 2448 for t in triples}
    assert len(prices) == 816
    falling = sum(w + hi < 0 for w in prices.values())
    rising = sum(w + lo > 0 for w in prices.values())
    flips = {t: str(w) for t, w in prices.items() if w < 0 < w + lo}
    assert (falling, rising, len(flips)) == (13, 803, 15)
    low, _, high = jobs[1]["trials"]
    slopes = []
    for key in ("clock", "quadratic"):
        for j in (0, 1):
            slopes.append(F(high[key][j]) - F(low[key][j]))
    assert set(slopes) == {F(35, 816)}
    return dict(
        cross_price_slope=str(slopes[0]),
        manifest_sha256=PIN,
        phase_sha256=sha256(phase).hexdigest(),
        cases=jobs,
        clock_decrease=falling,
        clock_increase=rising,
        sign_reversals=[dict(colours=t, quadratic=w) for t, w in flips.items()],
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep checks enabled")
    print(json.dumps(run(), indent=2))
