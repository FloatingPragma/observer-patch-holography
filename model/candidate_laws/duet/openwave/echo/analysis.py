"""Frozen Duet echo forecasts and unthinned load-to-face comparisons."""

from collections import Counter, defaultdict
from hashlib import sha256
import json
from math import comb, exp, fsum, log, log1p, sqrt
from statistics import mean, stdev
import sys

from . import archive, reader

RECEIPT = archive.HERE / "timing.json"


def forecast(last):
    """Marginal CDF on 0's retained ticks, including both endpoint approvals."""
    tick, advance = 0.6 * 11 / 80, 0.6**2 * 13 / 600
    mass = [1.0] + [0.0] * last
    for touches in (True, *([False] * 8), True):
        # Remove trials with neither an advance nor a tick.
        p = advance / (advance + tick - touches * advance)
        for k in range(last, -1, -1):
            mass[k] *= p
        for k in range(1, last + 1):
            mass[k] += (1 - p) * mass[k - 1]
        if touches:
            mass = [0.0] + mass[:-1]
    for k in range(1, last + 1):
        mass[k] += mass[k - 1]
    return mass


def distance(times):
    hist = Counter(times)
    count = 0
    worst = 0.0
    for t, p in enumerate(forecast(max(times))):
        count += hist[t]
        worst = max(worst, abs(count / len(times) - p))
    return worst


def relative_rate(records):
    """Invert four one-sided tests across the two route classes (1% family)."""
    faces, loads = Counter(), Counter()
    for r in records:
        faces.update(r["face"])
        loads.update(r["load"])
    f = [(26 / 75 / reader.rate(q), n) for q, n in faces.items()]
    b = [(exp((q - 2 * (3 + sqrt(5))) / 32), n) for q, n in loads.items()]

    def edge(stake):
        load = fsum(n * log1p(stake * x) for x, n in b)

        def evidence(theta):
            return load + fsum(n * log1p(-stake * theta * y) for y, n in f)

        left, right = 0.0, 2.0
        for _ in range(50):
            mid = (left + right) / 2
            if (evidence(mid) - log(400)) * stake > 0:
                left = mid
            else:
                right = mid
        return (left + right) / 2

    return dict(
        face_marks=faces.total(),
        approvals=loads.total(),
        estimate=fsum(x * n for x, n in b) / fsum(y * n for y, n in f),
        lower=edge(0.04),
        upper=edge(-0.04),
    )


def earlier(sample, score):
    return sum(pair[1][score] < pair[6][score] for pair in sample)


def describe(sample):
    return dict(mean=mean(sample), se=stdev(sample) / sqrt(len(sample)))


def clocks(records, which):
    ticks, asked = map(sum, zip(*(r[which] for r in records)))
    return dict(ticks=ticks, asked=asked, fraction=ticks / asked)


def summarize(groups):
    checks, rates = {}, {True: [], False: []}
    bias = 0
    slow, fast, gap = [], [], []
    for (writer, pressure), sample in sorted(groups.items()):
        n = len(sample)
        assert n == 128
        raw, cal = (earlier(sample, name) for name in ("ticks", "calibrated"))
        bias += raw if pressure == 6 else n - raw
        paths = {}
        for arm in (1, 6):
            rows = [pair[arm] for pair in sample]
            rates[arm == writer].extend(rows)
            held = [r["calibrated"] for r in rows]
            paths[arm] = dict(
                raw=describe([r["ticks"] for r in rows]),
                kept=describe(held),
                cdf_error=distance(held),
                zero=clocks(rows, "clock0"),
                adjacent=clocks(rows, "partner"),
            )
            (slow if arm == pressure else fast).extend(rows)
        gap.extend(pair[pressure]["ticks"] - pair[7 - pressure]["ticks"] for pair in sample)
        checks[f"{writer}-{pressure}"] = dict(
            through_1=raw, kept_through_1=cal, bearing_error=abs(cal / n - 0.5), paths=paths
        )
    launches = len(gap)
    return dict(
        cells=checks,
        family_bound=sqrt(log(2400) / (2 * n)),
        unthinned=dict(written=relative_rate(rates[True]), other=relative_rate(rates[False])),
        pressure=dict(
            other_first=bias,
            total=launches,
            one_sided=sum(comb(launches, i) for i in range(bias, launches + 1)) / 2**launches,
            tick_difference=describe(gap),
            high=clocks(slow, "partner"),
            low=clocks(fast, "partner"),
        ),
    )


def result():
    groups = defaultdict(list)
    events = booked = 0
    for run in archive.journal():
        w, c, _ = run["key"]
        stamps, faces = reader.books(run)
        pair = reader.read(stamps, faces)
        assert [x for x in pair if pair[x]["written"]] == [w]
        groups[w, c].append(pair)
        events += len(run["packets"])
        booked += run["start"]
    assert len(groups) == 4
    return dict(
        manifest_sha256=sha256(archive.PIN.read_bytes()).hexdigest(),
        booked=booked,
        free=events - booked,
        **summarize(groups),
    )


def verify():
    from ...receipts import same

    receipt = json.loads(json.dumps(result()))
    assert same(receipt, json.loads(RECEIPT.read_bytes()))
    return receipt


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the custody checks")
    if "--write" in sys.argv and not RECEIPT.exists():
        RECEIPT.write_text(json.dumps(result(), indent=2, sort_keys=True) + "\n", encoding="utf-8")
    else:
        verify()
