"""Read each site separately before testing the prediction and entropy identities."""

from collections import Counter
import json
from math import erf, fsum, log, pi, prod, sqrt

import numpy as np
from scipy.stats import binomtest

from ..seat_rim import read as prior
from . import run

check = prior.check
W = (0, 40, 10, 12, 28, 30)


def unpack(word):
    return tuple(int(word) // j % 3 for j in (27, 9, 3, 1))


def appointments(data, t, h):
    return data["neighbors"][h, np.argsort(run.earlier.PERM[data["slots"][t, h]])]


def mark(last_word, next_middle):
    return int(unpack(last_word)[2] == 1 and next_middle == 105)


def lower(word):
    a, b, x, y = unpack(word)
    return dict(
        word=int(word),
        a=a,
        b=b,
        gain=x - a,
        move=(x - a) ** 2,
        equal=int(a == b),
        product=(2 * a - 1) * (2 * b - 1),
    )


def trial(key, setting, data):
    # Freeze predictions before opening the other end of the contact.
    words = data["word"][2]
    local = words[242, 2]
    middle = int(appointments(data, 3, 242)[1])
    remote = mark(local, middle)
    frozen = mark(local, 105)
    event = lower(words[105, 2])
    a, b, x, y = unpack(event["word"])
    check((b, a, y, x) == unpack(words[107, 2]), "inconsistent pair")
    # Earlier slots and unaffected partners can be checked after delivery.
    for h, peers in (
        (105, [110, 242, 107]),
        (107, [106, 104, 105]),
        (242, [254, 243, 105]),
        (104, [260, 240, 107]),
    ):
        check(appointments(data, 2, h).tolist() == peers, "different contact")
    check(appointments(data, 0, 242).tolist() == [243, 105, 254], "ballot")
    totals = [sum(unpack(words[h, 1])[:2]) for h in (105, 107)]
    eligible = totals == [1, 1]
    end = words[:, 2] // 3 % 3
    others = end[[243, 254]].tolist()
    protected = eligible and others == [1, 1]
    if eligible:
        check(a == 1 - unpack(local)[2] and event["word"] in W, "wrong vacancy")
        check((end == 2).any(), "no continuation")
    if protected:
        if a == 0 and x == 0:
            check(data["close"][168] != -0.5, "tied middle")
        check(remote == int(x - a == 1), "remote mismatch")
    if setting[0] != "fresh":
        check(
            protected and words[107, 0] == 40 and words[105, 0] == 40,
            "missing protected pair",
        )
    lo, hi = data["lo"], data["hi"]
    flags = (lo[0, run.EDGES] > hi[0, run.EDGES]).astype(int).tolist()
    if eligible:
        check((a, b) == (flags[1], 1 - flags[2]), "feeder mismatch")
    obs = dict(
        key=key,
        setting=setting,
        writes=len(data["word"]),
        eligible=eligible,
        protected=protected,
        totals=totals,
        others=others,
        middle=middle,
        remote=remote,
        frozen=frozen,
        received=int(x - a == 1),
        first=flags[0],
        winner=flags[3],
        close=float(data["close"][310]),
        next_open=float((lo[1, 310] + hi[1, 310]) / 2),
        margin=abs(float(data["close"][168] + 0.5)),
        **event,
    )
    if setting[0] == "cell":
        _, _, m, g, _, gate, *directions = setting
        q, _ = run.earlier.setting(m, g)
        contrast = abs(lo[0, 314] - hi[0, 314]) / sqrt(12)
        check(
            int(erf(contrast / sqrt(2)) < q) == gate and flags == directions, "interval"
        )
        obs["weight"] = prod(b - a for a, b in run.bounds(setting)) / 8
    return obs


def describe(rows):
    admissible = [r for r in rows if r["eligible"]]
    protected = [r for r in admissible if r["protected"]]
    yes = sum(r["equal"] for r in admissible)
    count = Counter((r["word"], r["winner"]) for r in admissible)

    def errors(group):
        return sum(r["remote"] != r["received"] for r in group)

    ci = (
        binomtest(yes, len(admissible)).proportion_ci()
        if admissible and rows[0]["setting"][0] == "fresh"
        else (None, None)
    )
    return dict(
        n=len(rows),
        writes=sum(t["writes"] for t in rows),
        eligible=len(admissible),
        protected=len(protected),
        equal=yes,
        interval95=list(ci),
        detected=sum(t["remote"] for t in protected),
        misses=errors(protected),
        eligible_errors=errors(admissible),
        all_errors=errors(rows),
        frozen_errors=sum(r["frozen"] != r["received"] for r in protected),
        words=[[w, count[w, 0], count[w, 1]] for w in W],
    )


def avg(rows, k, *, same=False):
    weights = [1 if same else r["weight"] for r in rows]
    return fsum(w * k(r) for w, r in zip(weights, rows, strict=True)) / fsum(weights)


def agree(value, expected):
    check(abs(value - expected) < 1.0e-11, f"{value} != {expected}")


def arm(rows, m, g):
    stats = prior.stat(m, g)
    expected = (2 * g - 1) * stats["b"]
    agree(fsum(t["weight"] for t in rows), 0.5)
    bit = avg(rows, lambda t: t["product"])
    agree(bit, expected)
    control = avg(rows, lambda t: (2 * t["a"] - 1) * (2 * t["first"] - 1))
    agree(control, 0)
    reports = []
    for h in (-1, 1):
        gated = [t for t in rows if t["setting"][4:6] == (h, 1)]
        prob = [
            avg(gated, lambda t: int(t["first"] == i and t["b"] == j))
            for i in (0, 1)
            for j in (0, 1)
        ]
        for i, p in enumerate(prob):
            agree(p, (1 + h * (2 * g - 1) * (2 * (i % 2) - 1) * stats["d"]) / 4)
        reports.append(prob)
    return dict(
        params=stats,
        observed=bit,
        prediction=expected,
        control=control,
        profiles=reports,
        uniform=avg(rows, lambda t: t["product"], same=True),
    )


def survey(rows, m, baseline):
    ref, test = [arm([r for r in rows if r["setting"][3] == g], m, g) for g in range(2)]
    agree(ref["params"]["volume"], test["params"]["volume"])
    db = test["params"]["b"] - ref["params"]["b"]
    da = test["params"]["area"] - ref["params"]["area"]
    f = avg(rows, lambda t: t["equal"])
    agree(f, 0.5 + db / 4)
    move = avg(rows, lambda t: t["move"])
    mark_p = avg(rows, lambda t: t["remote"])
    probabilities = [avg(rows, lambda t: int(t["word"] == w)) for w in W]
    for i, p in enumerate(probabilities):
        agree(p, f / 2 if i < 2 else (1 - f) / 4)
    k = f * log(2)
    ds = -fsum(p * log(p) for p in probabilities) - 2.5 * log(2)
    dk = k - 0.5 * log(2)
    agree(dk, da * log(2) / (64 * pi))
    agree(dk, -2 * log(2) * (move - 0.25))
    agree(dk, -4 * log(2) * (mark_p - 0.125))
    delta = {}
    for col in ("close", "next_open"):
        change = avg(rows, lambda t: t[col] ** 2) - baseline[col]
        agree(change, move - 0.25)
        delta[col] = change
    return dict(
        reference=ref,
        test=test,
        probabilities=probabilities,
        f=f,
        delta_entropy=ds,
        delta_K=dk,
        price=dk / da,
        delta_area=da,
        delta_meter_squared=delta,
        move=move,
        mark=mark_p,
        deficit=-ds - dk,
    )


def report(view=run.VIEW):
    rows = [trial(*p) for p in prior.packets(view, run)]
    masks, fresh, cells = (
        [r for r in rows if r["setting"][0] == s] for s in ("mask", "fresh", "cell")
    )
    check(len(set((r["word"], r["winner"]) for r in masks)) == 8, "incomplete")
    matched = masks + cells
    baseline = {}
    spread = {}
    bias = {}
    for k in ("close", "next_open"):
        spread[k] = float(np.ptp([r[k] - r["gain"] for r in matched]))
        agree(spread[k], 0)
        spread[k + "_raw"] = float(np.ptp([r[k] for r in matched]))
        agree(spread[k + "_raw"], 2)
        baseline[k] = avg(masks, lambda t: t[k] ** 2, same=True)
        biased = [t for t in masks if t["winner"]]
        bias[k] = avg(biased, lambda t: t[k] ** 2, same=True) - baseline[k]
    return dict(
        total=len(rows),
        writes=sum(r["writes"] for r in rows),
        masks=describe(masks),
        fresh=describe(fresh),
        cells=describe(cells),
        matched_spreads=spread,
        baseline=baseline,
        biased_winner_change=bias,
        surveys=[
            survey([t for t in cells if t["setting"][2] == m], m, baseline)
            for m in (0, 1)
        ],
        trials=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
