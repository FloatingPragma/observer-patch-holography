"""Check every home receipt and score predictions before revealing the next capture."""

from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import json
from math import exp, log, sqrt
from pathlib import Path

import numpy as np

from . import predict

BASE = Path(__file__).parent
LOCATIONS = {"A": (0, 1), "B": (12, 13)}


def approved(answers, strict=False):
    for pair in answers[:-1]:
        assert len(pair) == 2 and "wait" in pair and set(pair) <= {"wait", "ready"}
    assert answers[-1][:2] == ["ready", "ready"]
    if strict:
        assert len(answers[-1]) == 6 and answers[-1][-2:] == [4, 4]
        assert set(answers[-1][2:4]) <= {0, 1, 3}
    else:
        assert len(answers[-1]) == 2


def source(opening):
    assert len(opening) == 10
    cash = [0] * 20
    cash[5] = 1
    incident = [0] * 20
    written = None
    adj, _ = predict.contacts()
    for k, (kind, a, b, prior, answers, after) in enumerate(opening):
        i, j = sorted((a, b))
        assert j in adj[i]
        approved(answers, k == 0)
        if k == 0:
            assert (
                kind == "strict"
                and prior == [0, 2, 6, 6, 0]
                and after == [1, 1, 7, 7, 1]
            )
            written = (i, j)
            cash[i] = cash[j] = incident[i] = incident[j] = 1
        else:
            assert prior == [1, 1, cash[i] + 6, cash[j] + 6, int((i, j) == written)]
            if cash[a]:
                assert kind == "transferred"
                cash[a] -= 1
                cash[b] += 1
            else:
                assert kind == "empty_reserve"
            assert after == [1, 1, cash[i] + 6, cash[j] + 6, int((i, j) == written)]
    paid = tuple(h for h, n in enumerate(cash) if n and h != 5)
    assert sum(cash) == 3 and cash[5] == 1 and paid in LOCATIONS.values()
    return cash, incident, written, paid


def spend(row, ledger, written, h, bit):
    adj, _ = predict.contacts()
    kind, a, b, prior, answers, after = row
    assert a == h and bit in (0, 1) and b == adj[h, 2 * bit]
    assert kind == "transferred" and ledger[a] >= 1
    i, j = sorted((a, b))

    def expected():
        return [1, 1, ledger[i] + 6, ledger[j] + 6, int((i, j) == written)]

    assert prior == expected()
    approved(answers)
    ledger[a] -= 1
    ledger[b] += 1
    assert after == expected() and sum(ledger) == 3 and min(ledger) >= 0
    return b, int(adj[h, 2 - 2 * bit])


def evaluate(rows):
    totals = Counter()
    gains = defaultdict(Counter)
    details = defaultdict(Counter)
    seen = set()
    by_arm = defaultdict(Counter)
    approval = Counter()
    destinations = defaultdict(lambda: [0] * 20)
    for name, key, opening, waves in rows:
        assert (name, key) not in seen and len(waves) == 3
        seen.add((name, key))
        cash, incident, edge, paid = source(opening)
        assert edge == LOCATIONS[name[0]] and paid == LOCATIONS[name[1]]
        totals["openings"] += 1
        totals["preparation_waits"] += sum(len(o[4]) - 1 for o in opening)
        last = None
        for stage, (notice, bit, payment) in enumerate(waves):
            sender, start, split = notice[:3]
            assert (
                sender == (5, *paid)[stage] and start == cash[sender] + 6 and start > 6
            )
            assert split in ((0,) if stage == 0 else (4, 8))
            cash[sender] -= 1
            assert sum(cash) + sum(incident) + 1 == 5 and min(cash) >= 0
            choices = predict.choices(sender, split, cash, incident, last)
            h, slot, prior = notice[3:]
            assert 0 <= slot < 5 and 0 <= h < 20 and cash[h] + 6 == prior
            details[split]["flights"] += 1
            details[split]["remote"] += int(h != sender)
            details[split]["floor"] += int(prior == 6)
            details[split]["new_remote"] += int(prior == 6 and sender != h)
            details[split]["idle"] += int(slot >= 3)
            destinations[stage][h] += 1
            assert all(p[h] > 0 for p in choices.values())
            for label, p in choices.items():
                if label != "live":
                    delta = log(choices["live"][h] / p[h])
                    gains[stage][label] += delta
                    if not stage:
                        by_arm[name][label] += delta
            cash[h] += 1
            assert sum(cash) + sum(incident) == 5
            paid_to, other = spend(payment, cash, edge, h, bit)
            attempts = payment[4]
            details[split]["outgoing_waits"] += len(attempts) - 1
            # The post-credit donor and receiver prices enter the first try.
            donor, partner = cash[h] + 7, cash[paid_to] + 5
            r = exp((2 * (3 + sqrt(5)) - donor - partner) / 32)
            approved_first = len(attempts) == 1
            approval["predicted"] += r
            approval["variance"] += r * (1 - r)
            approval["observed"] += int(approved_first)
            approval["count"] += 1
            if prior > 6:
                without = r * exp(1 / 32)
                approval["funded_without"] += 1
                approval["funded_log_gain"] += log(
                    r / without if approved_first else (1 - r) / (1 - without)
                )
            else:
                approval["unfunded_without"] += 1
                approval["new_first"] += int(approved_first)
            last = (sender, h, paid_to, other)
    return dict(
        totals=totals,
        channels=dict(details),
        first_by_arm=dict(by_arm),
        gains=dict(gains),
        approval=approval,
        captures=dict(destinations),
    )


def report():
    raw = gzip.decompress((BASE / "journals.json.gz").read_bytes())
    rows = json.loads(raw)
    assert len(rows) == 8192 and all(
        r[0] in ("AA", "AB", "BA", "BB") and 0 <= r[1] < 2048 for r in rows
    )
    return dict(sha256=sha256(raw).hexdigest(), **evaluate(rows))


def compare(a, b):
    if isinstance(b, dict):
        assert a.keys() == b.keys()
        for k in a:
            compare(a[k], b[k])
    elif isinstance(b, list):
        assert isinstance(a, list)
        for item, expected in zip(a, b, strict=True):
            compare(item, expected)
    elif isinstance(b, float):
        np.testing.assert_allclose(a, b, rtol=1e-8, atol=1e-8)
    else:
        assert a == b


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable custody checks")
    result = json.loads(json.dumps(report(), allow_nan=False))
    path = BASE / "results.json"
    if path.exists():
        compare(result, json.loads(path.read_bytes()))
    else:
        with path.open("x", encoding="utf-8", newline="\n") as f:
            json.dump(result, f, indent=2, allow_nan=False)
            f.write("\n")
    print(json.dumps(result, indent=2))
