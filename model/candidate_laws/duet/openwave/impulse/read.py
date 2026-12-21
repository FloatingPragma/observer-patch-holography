"""Restore the last prices from the recorded questions and compare signs at 1."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from math import log
from pathlib import Path

import numpy as np
from scipy.stats import hypergeom

from model.candidate_laws.duet.receipts import same
from . import flights

PIN = "f2f58974db7b45d3f1e82534eac086897335f08526041f7f01fc0923abc3768b"
RECEIPT = Path(__file__).with_name("sample.json")


def books():
    raw = gzip.decompress(flights.PATH.read_bytes())
    assert sha256(raw).hexdigest() == PIN
    data = json.loads(raw)
    assert [(q, p, len(runs)) for q, p, runs in data] == [
        (q, p, n) for q, arm in flights.PANELS.items() for p, n in arm.items()
    ]
    return data


def decode(q, s, t, word):
    table = flights.settings()
    stock = [6] * 20
    for h in flights.STAR:
        stock[h] = q
    ticks = questions = 0
    depleted = q < 9
    for i, value in enumerate(word):
        k, mask = divmod(value, 32)
        op, homes = table[k]
        if 0 in homes:
            assert homes[0] == 0
            ticks += mask & 1
            questions += 1
        if mask + 1 != 1 << len(homes):
            continue
        if k >= 120:
            donor, receiver = homes[:: 1 - 2 * op.choice]
            if stock[donor] > 6:
                stock[donor] -= 1
                stock[receiver] += 1
                if donor in flights.STAR and stock[donor] < 9:
                    depleted = True
        if k < 60 and homes[0] == 0:
            dest = homes[1]
            old = {1: -s, 4: 0, 6: t}[dest]
            bill = (old - t) ** 2 - old**2
            allowed = stock[0] >= 6 + bill and stock[dest] >= 6 + bill
            if allowed and (2 * op.choice - 1) == -t:
                assert i == len(word) - 1
                return dest, stock[0], bill, ticks, questions, depleted
    raise AssertionError("no move")


def group(q, prod, runs):
    totals = Counter()
    table = Counter()
    for i, (word, y) in enumerate(runs):
        t = 1 - 2 * (i % 2)
        dest, price, c, ticks, n, low = decode(q, prod * t, t, word)
        assert c == flights.cost(prod, dest)
        totals.update(
            offers=len(word),
            ticks=ticks,
            questions=n,
            below_nine=int(low),
            **{f"to_{dest}": 1},
        )
        table[t, price, dest, y] += 1
    return dict(
        q2=q,
        st=prod,
        n=len(runs),
        totals=dict(totals),
        t_price2_destination_yes_no=[
            [t, b, j, table[t, b, j, 1], table[t, b, j, 0]]
            for t, b, j in sorted(set(key[:3] for key in table))
        ],
    )


def score(groups):
    data = {}
    summary = {}
    for arm in groups:
        prod = arm["st"]
        y = n = 0
        forecast = blank = ll = 0.0
        for t, b, d, yes, no in arm["t_price2_destination_yes_no"]:
            if d != 1:
                continue
            r = flights.ready(b - 1 - 2 * prod)
            ref = flights.ready(b - 1)
            y += yes
            n += yes + no
            forecast += (yes + no) * r
            blank += (yes + no) * ref
            if prod:
                ll += yes * log(r / ref) + no * log((1 - r) / (1 - ref))
                data.setdefault((t, b), {})[prod] = (yes, no)
        summary[str(prod)] = dict(
            n=n, yes=y, predicted=forecast, unwritten=blank, log_gain=ll
        )
    # Conditional independence given the two totals per sign and number
    # of ready answers within each prespecified (probe, pre-price) stratum.
    dist = np.array([1.0])
    observed = 0
    matched = 0
    for row in data.values():
        y, n = row.get(1, (0, 0))
        u, v = row.get(-1, (0, 0))
        if min(y + n, u + v) == 0:
            continue
        matched += y + n + u + v
        observed += y
        prob = hypergeom.pmf(np.arange(y + n + 1), y + n + u + v, y + u, y + n)
        dist = np.convolve(dist, prob)
    assert abs(dist.sum() - 1) < 1e-10
    return dict(
        to_one=summary,
        matched=matched,
        ready_plus=observed,
        tail=float(dist[observed:].sum()),
        log_gain=summary["1"]["log_gain"] + summary["-1"]["log_gain"],
    )


def run():
    if not __debug__:
        raise RuntimeError("Use assertions")
    groups = [group(*a) for a in books()]
    return dict(pin=PIN, arms=groups, high=score([r for r in groups if r["q2"] == 18]))


if __name__ == "__main__":
    report = run()
    if not RECEIPT.exists():
        RECEIPT.write_text(json.dumps(report, indent=1) + "\n")
    assert same(report, json.loads(RECEIPT.read_text()))
    print(report["high"])
    for arm in report["arms"]:
        print(arm["q2"], arm["st"], arm["totals"])
