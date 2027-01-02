"""The stopped control. Only two settings at W and eleven truncated books."""

from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LATE = HERE.parents[1] / "openwave/anchor_test/full_opening/release/late"
P = run_path(str(LATE / "predict.py"))
KEEP = (0, 1, 11, 13, 14, 15, 21, 22, 28, 31, 35)
DIGEST = "502a00b92ed0380c13ddc1f05ea15f0b5430a8c2acd40f21e72e128c89367040"


def controls():
    raw = decompress((HERE / "stops.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    trials = {}
    for f, t, a, b, pages in json.loads(raw):
        key = f, t, a, b
        assert key not in trials
        trials[key] = dict(zip(KEEP, map(bytes.fromhex, pages), strict=True))
    assert set(trials) == set(product((False, True), (39, 40), (0, 1), (0, 1)))
    return trials


def classify(w, ordinal):
    i = [k for k, x in enumerate(w) if x >= 251][ordinal - 1]
    assert i + 1 < len(w)
    # This visible result can be determined once the next entry is read.
    return int((i == 0 or w[i - 1] < 251) and w[i + 1] < 251)


def predict(pages):
    """Withhold both grant amounts and the donor books. No final W answer."""
    doors = P["DOORS"]
    profile = {}
    for u in KEEP[2:]:
        w = pages[u]
        sent = [op - 248 for op in w if op < 251]
        assert sent and all((y - x) % 3 == 1 for x, y in zip(sent, sent[1:]))
        excess = len(w) - 2 * len(sent) + (3 if u == 35 else 0)
        profile[u] = (excess, (sent[-1] + 1) % 3)
    assert {u: profile[u] for u in (13, 14, 21, 22, 35)} == {
        13: (1, 2),
        14: (0, 2),
        21: (1, 2),
        22: (0, 2),
        35: (1, 0),
    }
    assert profile[11][0] >= 1 and profile[11][1] == 0
    r = profile[28][1]
    assert r in (0, 1) and profile[28][0] == 0
    assert profile[15] == (2 + r, 2) and profile[31] == (2 - r, r)

    # Vary the omitted incoming payments adversarially. Only their number matters.
    # The cap on outgoing payments is three. Unseen payers each contribute 0 or 1.
    def pays(u, v, amount, next_slot):
        return int(v in [doors[u][(next_slot + i) % 3] for i in range(min(3, amount))])

    for u in (35, 22, 28, 13, 15, 14):
        assert (
            set(P["ORDER"][u])
            == {
                35: {22, 28},
                22: {13, 21, 35},
                28: {15, 31, 35},
                13: {2, 14, 22},
                15: {10, 12, 28},
                14: {11, 13, 29},
            }[u]
        )
    incoming = {}
    for u in (22, 28, 14):
        incoming[u] = sum(
            pays(v, u, *profile[v]) for v in P["ORDER"][u] if v in profile
        )
    assert incoming == {22: 2, 28: 1, 14: 2}
    first = sum(pays(u, 35, incoming[u], profile[u][1]) for u in (22, 28))
    if first:
        assert first == 1
        return 1
    # Outside contacts are 29 to 14, 2 to 13, 10 and 12 to 15.
    # At the next turn 21 and 31 can also make arbitrary contributions.
    for v, w, x, y, z in product(range(2), range(2), range(3), range(2), range(2)):
        a13 = pays(22, 13, incoming[22], 2) + pays(14, 13, incoming[14] + v, 2) + w
        a15 = pays(28, 15, incoming[28], 0) + x
        a22 = pays(13, 22, a13, 0) + y
        a28 = pays(15, 28, a15, 1) + z
        assert pays(22, 35, a22, 1) == pays(28, 35, a28, 1) == 1
    return 0


def audit():
    forecasts = {}
    for key, pages in controls().items():
        f, t, a, b = key
        w = pages[35]
        assert len(w) == 178 and sum(op >= 251 for op in w) == 88
        assert w[-2] < 251 <= w[-1]
        assert classify(w, 1) == 1
        x = classify(w, 45)
        end = next(
            i + 1
            for i in range(len(w))
            if w[i] < 251 and sum(k >= 251 for k in w[:i]) >= 45
        )
        report = P["forecast"](f, pages)
        assert P["path"](f, pages, end, report) == 186
        y = predict({u: pages[u] for u in KEEP[2:]})
        assert x == int(t == 39) and y == a == 1 - report
        forecasts[key] = (x, y)
    for f, b in product((False, True), (0, 1)):
        for rule, expect in (
            ("fresh", Fraction(1, 4)),
            ("opposite", 0),
            ("repeat", Fraction(1, 2)),
        ):
            rows = [
                forecasts[f, t, a, b]
                for t, a in product((39, 40), (0, 1))
                if rule == "fresh" or (a == (t == 39)) == (rule == "repeat")
            ]
            p, r, joint = (
                Fraction(sum(z), len(rows))
                for z in zip(*((x, y, x * y) for x, y in rows), strict=True)
            )
            assert p == r == Fraction(1, 2) and joint == expect
    print(
        "Stopped at 88. Predicted P(X), P(Y) = 1/2. Joint fresh, opposite, repeat = 1/4, 0, 1/2"
    )
    return forecasts


if __name__ == "__main__":
    audit()
